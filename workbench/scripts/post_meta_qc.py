#!/usr/bin/env python3
"""
Post-meta-analysis quality control of METAL output, following PAU2 (Zhou et al. 2023, Nat Med).

Both METAL schemes are read:
  SAMPLESIZE (Weight, Zscore), e.g. AoU + PAU2. Adds BETA_std / SE_std, the Z -> beta conversion of
             Zhu et al. (2016) with the Z^2 term, as used for the PAU2 Effect/SE.
  STDERR     (Effect, StdErr), e.g. AoU across ancestries. Effect/StdErr (log-OR) are kept. Adds
             Zscore = Effect / StdErr and Weight = the summed N_eff of the studies present at the variant:
             either --neff-col TotalN (METAL CUSTOMVARIABLE summing each input's per-variant N_eff) or
             --study-neff NAME:N_eff in PROCESS order.

Removed:
  HetPVal < 5e-8 (heterogeneity; see het_retest.py for the re-test on standardised effects)
Flagged, not removed:
  FLAG_LOW_NEFF  Weight (N_eff) < 15% of the total N_eff (--neff-filter removes these instead)
  FLAG_HIGH_I2   HetISq > 50
N_STUDIES (studies present in Direction) is reported.

Kept rows go to <out>.tsv.gz, removed rows to <out>.removed.tsv.gz; the log checks kept + removed = input.
Missing values are written as NA, so <out>.tsv.gz can be read by METAL again.

Positions and rsIDs: adds CHR / POS (hg19), CHR_hg38 / POS_hg38 and RSID. Sources, in this order (a marker
keeps the first position found):
  --id-build       hg38 or hg19: MarkerName is chr:pos:ref:alt in this build
  --rsid-map       for hg38 IDs: map of ID, RSID, POS_hg19 (no header)
  --pos-file       files with a header SNP, CHR, POS (hg19) and optionally CHR_hg38, POS_hg38, RSID, e.g. the
                   AoU + PAU2 variant map (build_variant_map.py) or the PAU2 position table (pau2_positions.py).
                   The first file listed wins; disagreements go to <out>.pos_conflicts.tsv.
  --chain-to-hg19  liftover of markers with hg38 but no hg19 position
  --chain          liftover of markers with hg19 but no hg38 position (both need the `liftover` package)

Optional filters (off by default): --min-maf, --max-freq-diff.

Outputs: <out>.tsv.gz (kept), <out>.gws.tsv (kept, P < 5e-8), <out>.removed.tsv.gz, <out>.log and
<out>.pos_conflicts.tsv. Input must come from METAL with ANALYZE HETEROGENEITY (and AVERAGEFREQ / MINMAXFREQ ON).
Memory: about 0.5 GB per million variants.

Example:
  python post_meta_qc.py --in AUD_AoU_PAU2_eur1.tbl --out AUD_AoU_PAU2_eur_QCed --pos-file variant_map_aou_pau2.tsv.gz
  python post_meta_qc.py --in AUD_AoU_cross_ancestry1.tbl --out AUD_AoU_cross_ancestry_QCed --neff-col TotalN \
      --pos-file variant_map_aou_pau2.tsv.gz
"""
import argparse
import gzip
import re
import sys

import numpy as np
import pandas as pd

GWS = 5e-8
CHUNK = 2_000_000  # rows per step when reading maps and writing outputs
ID_RE = r"^(?:chr)?([0-9]{1,2}|X|Y|MT?):([0-9]+):[^:]+:[^:]+$"  # chr:pos:ref:alt
PRIMARY = re.compile(r"^(?:chr)?([0-9]{1,2}|X|Y|MT?)$")
SRC_ID, SRC_MAP, SRC_LIFT = 1, 2, 99  # sources of the hg19 position; --pos-file k is 2 + k


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--in", dest="inp", required=True, help="METAL output (.tbl or .tbl.gz)")
    p.add_argument("--out", required=True, help="output prefix")
    p.add_argument("--het-p", type=float, default=5e-8, help="drop if HetPVal < this (default 5e-8)")
    p.add_argument("--neff-frac", type=float, default=0.15, help="FLAG_LOW_NEFF if Weight < frac * total N_eff (default 0.15)")
    p.add_argument("--neff-filter", action="store_true", help="remove low-N_eff variants instead of flagging them (PAU2)")
    p.add_argument("--total-neff", type=float, default=None, help="total N_eff (default: max Weight in file)")
    p.add_argument("--study-neff", nargs="+", default=None, metavar="NAME:N_EFF",
                   help="STDERR input: N_eff of each study in the Direction (PROCESS) order, e.g. EUR:60579 AFR:29876")
    p.add_argument("--neff-col", default=None,
                   help="STDERR input: column with each variant's summed N_eff (e.g. TotalN from METAL CUSTOMVARIABLE); "
                        "used as Weight instead of --study-neff")
    p.add_argument("--min-maf", type=float, default=None, help="optional MAF filter on Freq1")
    p.add_argument("--max-freq-diff", type=float, default=None, help="optional: drop if MaxFreq - MinFreq > this")
    p.add_argument("--i2-flag", type=float, default=50.0, help="flag (not drop) variants with HetISq above this")
    p.add_argument("--id-build", choices=["hg19", "hg38"], default=None,
                   help="MarkerName is chr:pos:ref:alt in this build; its position is read from the ID")
    p.add_argument("--rsid-map", default=None, help="map of ID, RSID, POS_hg19 (no header) for hg38 IDs")
    p.add_argument("--pos-file", nargs="+", default=None,
                   help="position files (SNP, CHR, POS hg19; optional CHR_hg38, POS_hg38) covering all markers of the run")
    p.add_argument("--snp-col", default="SNP", help="SNP column name in --pos-file (default SNP; SNP_ID/MarkerName also found)")
    p.add_argument("--chr-col", default="CHR", help="CHR column name in --pos-file (default CHR; Chrosome/Chromosome also found)")
    p.add_argument("--pos-col", default="POS", help="POS column name in --pos-file (default POS; Position/BP also found)")
    p.add_argument("--chain-to-hg19", default=None, help="optional hg38ToHg19.over.chain.gz: liftover for markers with hg38 but no hg19")
    p.add_argument("--chain", default=None, help="optional hg19ToHg38.over.chain.gz: liftover for markers with hg19 but no hg38")
    return p.parse_args()


def pick_col(columns, first, others, path):
    for c in [first] + others:
        if c in columns:
            return c
    sys.exit(f"ERROR: none of {[first] + others} in {path}. Use the METAL input files (not raw REGENIE files).")


class Chroms:
    """Chromosome names as small integer codes (-1 = none), so 20 M positions take little memory."""

    def __init__(self):
        self.names, self.code = [], {}

    def encode(self, s):
        s = pd.Series(s, dtype=object).str.replace(r"^chr", "", regex=True)
        for x in s.dropna().unique():
            if x not in self.code:
                self.code[x] = len(self.names)
                self.names.append(x)
        return s.map(self.code).fillna(-1).to_numpy(np.int16)

    def column(self, codes):
        return pd.Categorical.from_codes(codes, categories=self.names)


class Positions:
    """hg19 / hg38 positions and rs numbers per row of the METAL table (0 or -1 = none yet)."""

    def __init__(self, n):
        self.chr, self.pos = np.full(n, -1, np.int16), np.zeros(n, np.int32)
        self.chr38, self.pos38 = np.full(n, -1, np.int16), np.zeros(n, np.int32)
        self.src = np.zeros(n, np.int8)  # where the hg19 position came from (SRC_*)
        self.rsid = np.zeros(n, np.int64)
        self.nrs = np.zeros(n, np.uint8)  # rsIDs seen per marker in --rsid-map


def rsids_from_names(names, P):
    for i in range(0, len(names), CHUNK):
        s = names.iloc[i:i + CHUNK]
        num = pd.to_numeric(s.str.slice(2).where(s.str.match(r"rs\d+$", na=False)), errors="coerce")
        P.rsid[i:i + CHUNK] = num.fillna(0).to_numpy(np.int64)


def positions_from_ids(names, P, chroms, build):
    for i in range(0, len(names), CHUNK):
        x = names.iloc[i:i + CHUNK].str.extract(ID_RE)
        c = chroms.encode(x[0])
        p = pd.to_numeric(x[1]).fillna(0).to_numpy(np.int32)
        if build == "hg38":
            P.chr38[i:i + CHUNK], P.pos38[i:i + CHUNK] = c, p
        else:
            P.chr[i:i + CHUNK], P.pos[i:i + CHUNK] = c, p
            P.src[i:i + CHUNK] = np.where(p > 0, SRC_ID, 0)
    return int(((P.pos38 if build == "hg38" else P.pos) > 0).sum())


def read_rsid_map(path, ids, P):
    """RSID (lowest rs number per ID) and hg19 position from an ID-rsID map, for hg38 IDs."""
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        first = fh.readline().split()
    header = 0 if first and first[0] in ("ID", "SNP", "MarkerName") else None
    for ch in pd.read_csv(path, sep=r"\s+", header=header, names=["ID", "RSID", "POS_hg19"], usecols=[0, 1, 2],
                          dtype=str, chunksize=CHUNK):
        j = ids.get_indexer(ch["ID"])
        sel = j >= 0
        if not sel.any():
            continue
        ch, j = ch[sel], j[sel]
        rs = ch["RSID"]
        num = pd.to_numeric(rs.str.slice(2).where(rs.str.match(r"rs\d+$", na=False)), errors="coerce")
        t = pd.DataFrame({"j": j, "r": num.to_numpy()}).dropna()
        if len(t):
            g = t.groupby("j")["r"].agg(["min", "nunique"])
            jj, r = g.index.to_numpy(), g["min"].to_numpy(np.int64)
            upd = (P.rsid[jj] == 0) | (r < P.rsid[jj])
            P.rsid[jj[upd]] = r[upd]
            P.nrs[jj] = np.minimum(P.nrs[jj].astype(int) + g["nunique"].to_numpy(), 255)
        p19 = pd.to_numeric(ch["POS_hg19"], errors="coerce").to_numpy()
        new = np.isfinite(p19) & (p19 > 0) & (P.chr38[j] >= 0) & (P.src[j] == 0)
        P.chr[j[new]], P.pos[j[new]], P.src[j[new]] = P.chr38[j[new]], p19[new], SRC_MAP


def read_pos_file(path, k, a, ids, P, chroms, conflicts):
    """Fill hg19 (and hg38) and, if the file has an RSID column, rsIDs from one --pos-file; markers that
    already have a position (or rsID) keep it.

    Read in chunks, so big maps (all AoU variants) fit in memory. Returns the markers it supplied.
    """
    cols = pd.read_csv(path, sep=r"\s+", nrows=0).columns
    s = pick_col(cols, a.snp_col, ["SNP", "SNP_ID", "MarkerName"], path)
    c = pick_col(cols, a.chr_col, ["CHR", "Chrosome", "Chromosome"], path)
    p = pick_col(cols, a.pos_col, ["POS", "Position", "BP"], path)
    h38 = [x for x in ("CHR_hg38", "POS_hg38") if x in cols]
    rs_col = ["RSID"] if "RSID" in cols else []  # e.g. the variant map (workbench/scripts/build_variant_map.py)
    seen = np.zeros(len(P.src), bool)  # duplicates within this file: the first row wins
    n_rs = int((P.rsid > 0).sum())
    for ch in pd.read_csv(path, sep=r"\s+", usecols=[s, c, p] + h38 + rs_col, dtype=str, chunksize=CHUNK):
        j = ids.get_indexer(ch[s])
        if rs_col:  # rsIDs for markers that have none yet
            rs = ch["RSID"].where(j >= 0)
            num = pd.to_numeric(rs.str.slice(2).where(rs.str.match(r"rs\d+$", na=False)), errors="coerce").to_numpy()
            put = np.isfinite(num)
            put[put] = P.rsid[j[put]] == 0
            P.rsid[j[put]] = num[put].astype(np.int64)
        if len(h38) == 2:  # hg38 for markers that have none yet, also from rows without hg19 (e.g. b38: keys)
            c38 = chroms.encode(ch["CHR_hg38"])
            p38 = pd.to_numeric(ch["POS_hg38"], errors="coerce").to_numpy()
            fill = (j >= 0) & np.isfinite(p38) & (p38 > 0) & (c38 >= 0)
            fill[fill] = P.pos38[j[fill]] == 0
            P.chr38[j[fill]], P.pos38[j[fill]] = c38[fill], p38[fill]
        pos = pd.to_numeric(ch[p], errors="coerce").to_numpy()
        cc = chroms.encode(ch[c])
        ok = (j >= 0) & np.isfinite(pos) & (pos > 0) & (cc >= 0)  # no hg19 position: let a later file supply it
        ok[ok] = ~seen[j[ok]] & ~pd.Series(j[ok]).duplicated().to_numpy()
        if not ok.any():
            continue
        ch, j, pos, cc = ch[ok], j[ok], pos[ok].astype(np.int32), cc[ok]
        seen[j] = True
        had = P.src[j] > 0
        diff = had & ((P.chr[j] != cc) | (P.pos[j] != pos))
        if diff.any():
            names = np.array(chroms.names, dtype=object)
            conflicts.append(pd.DataFrame({"MarkerName": ch[s].to_numpy()[diff], "CHR": names[cc[diff]], "POS": pos[diff],
                                           "CHR_first": names[P.chr[j[diff]]], "POS_first": P.pos[j[diff]], "file": path}))
        new = j[~had]
        P.chr[new], P.pos[new], P.src[new] = cc[~had], pos[~had], 2 + k
    return int((P.src == 2 + k).sum()), len(h38) == 2, int((P.rsid > 0).sum()) - n_rs if rs_col else None


def lift(path, chroms, c_in, p_in, todo):
    """Liftover of the markers `todo` with a chain file; returns chromosome codes and positions (-1 / 0 = failed)."""
    from liftover import ChainFile
    conv = ChainFile(path, one_based=True)
    c_out, p_out = np.full(len(todo), -1, np.int16), np.zeros(len(todo), np.int32)
    for code in np.unique(c_in[todo]):
        if code < 0:
            continue
        k = np.flatnonzero(c_in[todo] == code)
        chain = conv[chroms.names[code]]
        hits = [chain[int(x)] for x in p_in[todo[k]]]
        got = np.array([bool(h) and PRIMARY.match(h[0][0]) is not None for h in hits])  # alt contigs count as failed
        hits = [h for h, g in zip(hits, got) if g]
        if got.any():
            c_out[k[got]] = chroms.encode([h[0][0] for h in hits])
            p_out[k[got]] = [h[0][1] for h in hits]
    return c_out, p_out


def add_positions(m, ids, a, gws, say):
    """RSID and, if asked for, hg19 / hg38 positions for every marker, from all sources (see the top)."""
    P, chroms = Positions(len(m)), Chroms()
    names = m["MarkerName"]
    rsids_from_names(names, P)
    n_rs_names = int((P.rsid > 0).sum())
    with_pos = bool(a.id_build or a.rsid_map or a.pos_file)
    if not with_pos:
        say(f"rsIDs (from MarkerName): {n_rs_names:,} of {len(m):,}")
        return P, chroms, False
    conflicts = []
    if a.id_build:
        say(f"  positions ({a.id_build}) from the IDs (chr:pos:ref:alt): {positions_from_ids(names, P, chroms, a.id_build):,} markers")
    if a.rsid_map:
        read_rsid_map(a.rsid_map, ids, P)
        say(f"  rsIDs from {a.rsid_map}: {int((P.nrs > 0).sum()):,} markers "
            f"({int((P.nrs > 1).sum()):,} with more than one rsID; lowest kept)")
        say(f"  positions (hg19) from {a.rsid_map}: {int((P.src == SRC_MAP).sum()):,} markers (chromosome from the ID)")
    for k, path in enumerate(a.pos_file or [], start=1):
        n_new, has38, n_rs = read_pos_file(path, k, a, ids, P, chroms, conflicts)
        say(f"  positions from {path}: {n_new:,} markers" + (" (with hg38)" if has38 else " (hg19 only)")
            + (f"; rsIDs for {n_rs:,} markers" if n_rs is not None else ""))
    if a.chain_to_hg19:
        todo = np.flatnonzero((P.src == 0) & (P.pos38 > 0))
        c, p = lift(a.chain_to_hg19, chroms, P.chr38, P.pos38, todo)
        done = todo[p > 0]
        P.chr[done], P.pos[done], P.src[done] = c[p > 0], p[p > 0], SRC_LIFT
        say(f"hg19 positions by liftover (markers with hg38 but no hg19): {len(done):,} of {len(todo):,} lifted")
    missing = P.src == 0
    n_conf = sum(len(x) for x in conflicts)
    say(f"Positions (hg19) added: {(~missing).sum():,} of {len(m):,}; without position: {missing.sum():,} "
        f"({(missing & gws).sum():,} GWS); position differs between files: {n_conf:,} (first file kept)")
    if missing.any():
        say("  WARNING: some markers have no position. "
            + ("Was every METAL input of this run given to --pos-file?" if not a.id_build else
               "They are in no hg19 source" + ("" if a.chain_to_hg19 else "; --chain-to-hg19 lifts them") + "."))
    if n_conf:
        pd.concat(conflicts).to_csv(f"{a.out}.pos_conflicts.tsv", sep="\t", index=False)
    src38 = " and ".join((["IDs"] if a.id_build == "hg38" else []) + (["files"] if a.pos_file else [])) or "files"
    say(f"hg38 positions from the {src38}: {int((P.pos38 > 0).sum()):,}")
    if a.chain:
        todo = np.flatnonzero((P.pos38 == 0) & ~missing)
        c, p = lift(a.chain, chroms, P.chr, P.pos, todo)
        done = todo[p > 0]
        P.chr38[done], P.pos38[done] = c[p > 0], p[p > 0]
        say(f"hg38 positions by liftover (markers without one in the files): {len(done):,} of {len(todo):,} lifted")
    no38 = P.pos38 == 0
    say(f"hg38 positions in total: {(~no38).sum():,} of {len(m):,}; without hg38: {no38.sum():,} ({(no38 & gws).sum():,} GWS)")
    has_rs = P.rsid > 0
    say(f"rsIDs: {has_rs.sum():,} of {len(m):,} (from MarkerName: {n_rs_names:,}); without rsID: {(~has_rs).sum():,} "
        f"({(~has_rs & gws).sum():,} GWS)")
    return P, chroms, True


def study_weights(m, studies, say):
    """STDERR input: Weight = summed N_eff of the studies present in Direction, Zscore = Effect / StdErr."""
    d = m["Direction"].cat
    k = len(studies)
    lens = {len(x) for x in d.categories}
    if lens != {k}:
        sys.exit(f"ERROR: Direction has {sorted(lens)} characters but --study-neff lists {k} studies")
    pres = np.array([[ch != "?" for ch in x] for x in d.categories], dtype=float)
    neff = np.array([n for _, n in studies])
    codes = d.codes.to_numpy()
    m["Weight"] = np.where(codes >= 0, (pres @ neff)[codes], np.nan)
    m["Zscore"] = m["Effect"] / m["StdErr"]
    say("Scheme: STDERR. Effect/StdErr (log-OR) kept; Zscore = Effect/StdErr; Weight = summed N_eff of the studies in Direction")
    est = None
    if "TotalN" in m:  # N per study by least squares over the Direction patterns: checks the order
        ok = codes >= 0
        cnt = np.bincount(codes[ok], minlength=len(pres))
        tot = np.bincount(codes[ok], weights=m["TotalN"].to_numpy(float)[ok], minlength=len(pres))
        use = cnt > 0
        w = np.sqrt(cnt[use])
        sol, _, rank, _ = np.linalg.lstsq(pres[use] * w[:, None], tot[use] / cnt[use] * w, rcond=None)
        est = sol if rank == k else None
    say("Studies in Direction order (N_eff from --study-neff; N estimated from TotalN, compare with the GWAS N):")
    for i, (name, n) in enumerate(studies):
        say(f"  {i + 1}  {name:6s} N_eff {n:>10,.0f}   N from TotalN " + (f"{est[i]:>10,.0f}" if est is not None else "not estimable"))


def write_outputs(m, f, keep, P, chroms, with_pos, a):
    """Kept and removed rows, written in chunks so the table is never copied whole."""
    fcols = list(f.columns)
    gws_parts, n_kept, n_removed = [], 0, 0
    with gzip.open(f"{a.out}.tsv.gz", "wt", compresslevel=6) as fk, gzip.open(f"{a.out}.removed.tsv.gz", "wt", compresslevel=6) as fr:
        for i in range(0, max(len(m), 1), CHUNK):
            sl = slice(i, i + CHUNK)
            out = m.iloc[sl].copy()
            if with_pos:
                out["CHR"] = chroms.column(P.chr[sl])
                out["POS"] = pd.arrays.IntegerArray(P.pos[sl], P.pos[sl] == 0)
                out["CHR_hg38"] = chroms.column(P.chr38[sl])
                out["POS_hg38"] = pd.arrays.IntegerArray(P.pos38[sl], P.pos38[sl] == 0)
            r = pd.Series(P.rsid[sl], index=out.index)
            out["RSID"] = ("rs" + r.astype(str)).where(r > 0)
            for c in fcols:
                out[c] = f[c].to_numpy()[sl]
            k = keep[sl]
            out["PASS_QC"] = k
            kept = out[k].drop(columns=fcols + ["PASS_QC"])
            kept.to_csv(fk, sep="\t", index=False, na_rep="NA", header=i == 0)
            out[~k].to_csv(fr, sep="\t", index=False, na_rep="NA", header=i == 0)
            gws_parts.append(kept[kept["P-value"] < GWS])
            n_kept, n_removed = n_kept + len(kept), n_removed + int((~k).sum())
    g = pd.concat(gws_parts).sort_values("P-value")
    g.to_csv(f"{a.out}.gws.tsv", sep="\t", index=False, na_rep="NA")
    return n_kept, n_removed, g


def main():
    a = parse_args()
    log = []

    def say(msg):
        print(msg)
        log.append(msg)

    cols = set(pd.read_csv(a.inp, sep="\t", nrows=0).columns)
    if {"Weight", "Zscore"} <= cols:
        scheme = "SAMPLESIZE"
    elif {"Effect", "StdErr"} <= cols:
        scheme = "STDERR"
    else:
        sys.exit("ERROR: neither Weight/Zscore (SCHEME SAMPLESIZE) nor Effect/StdErr (SCHEME STDERR) in the METAL output.")
    miss = {"MarkerName", "Allele1", "Allele2", "P-value", "Direction", "HetPVal"} - cols
    if miss:
        sys.exit(f"ERROR: missing columns {sorted(miss)}. Run METAL with ANALYZE HETEROGENEITY.")
    studies = []
    if scheme == "STDERR" and a.neff_col:
        if a.neff_col not in cols:
            sys.exit(f"ERROR: --neff-col {a.neff_col} is not a column of {a.inp}")
    elif scheme == "STDERR":
        if not a.study_neff:
            sys.exit("ERROR: STDERR output has no N_eff. Give --neff-col (e.g. TotalN, the summed per-variant N_eff) or "
                     "--study-neff NAME:N_eff for each study, in the Direction (PROCESS) order.")
        try:
            studies = [(x.split(":")[0], float(x.split(":")[1])) for x in a.study_neff]
        except (IndexError, ValueError):
            sys.exit(f"ERROR: --study-neff takes NAME:N_eff, e.g. EUR:60579 (got {' '.join(a.study_neff)})")
    if a.rsid_map and a.id_build != "hg38":
        sys.exit("ERROR: --rsid-map matches AoU IDs in hg38; add --id-build hg38")

    m = pd.read_csv(a.inp, sep="\t", dtype={"MarkerName": str, "Allele1": "category", "Allele2": "category",
                                             "Direction": "category"})
    ids = pd.Index(m["MarkerName"])  # its hash table is reused to match the position files
    if not ids.is_unique:
        sys.exit("ERROR: MarkerName is not unique; this is not a METAL output table.")
    for c in ("Allele1", "Allele2"):
        up = m[c].cat.categories.str.upper()
        m[c] = m[c].cat.rename_categories(up) if up.is_unique else m[c].astype(str).str.upper().astype("category")
    n0 = len(m)
    say(f"Input: {a.inp}")
    say(f"Variants in: {n0:,}   GWS in: {(m['P-value'] < GWS).sum():,}")
    if scheme == "STDERR" and a.neff_col:
        m["Weight"] = pd.to_numeric(m[a.neff_col], errors="coerce")
        m["Zscore"] = m["Effect"] / m["StdErr"]
        say(f"Scheme: STDERR. Effect/StdErr (log-OR) kept; Zscore = Effect/StdErr; Weight = {a.neff_col} (summed per-variant N_eff)")
    elif scheme == "STDERR":
        study_weights(m, studies, say)
    d = m["Direction"].cat
    n_cat = np.array([sum(ch != "?" for ch in x) for x in d.categories] + [0])  # last: Direction missing
    m["N_STUDIES"] = n_cat[d.codes.to_numpy()]

    if m["N_STUDIES"].max() < 2:
        print("WARNING: no variant is present in more than one study.\n"
              "         METAL probably processed only one input file, or the files share no SNP IDs.\n"
              "         Check the METAL log ('## Processed ... markers' per file) and the Direction column.")
    total = a.total_neff if a.total_neff else m["Weight"].max()
    neff_cut = a.neff_frac * total
    say(f"Total N_eff: {total:,.1f}; low N_eff = Weight < {a.neff_frac:.0%} = {neff_cut:,.1f} "
        f"({'removed, --neff-filter' if a.neff_filter else 'flagged, not removed'})")

    # --- filters (each recorded separately, then combined) ---------------------------
    f = pd.DataFrame(index=m.index)
    f["fail_het"] = m["HetPVal"] < a.het_p
    if a.neff_filter:
        f["fail_neff"] = m["Weight"] < neff_cut
    if a.min_maf is not None:
        if "Freq1" not in m:
            sys.exit("ERROR: --min-maf needs Freq1 (AVERAGEFREQ ON)")
        maf = np.minimum(m["Freq1"], 1 - m["Freq1"])
        f["fail_maf"] = maf < a.min_maf
    if a.max_freq_diff is not None:
        if not {"MinFreq", "MaxFreq"} <= set(m.columns):
            sys.exit("ERROR: --max-freq-diff needs MinFreq/MaxFreq (MINMAXFREQ ON)")
        f["fail_freqdiff"] = (m["MaxFreq"] - m["MinFreq"]) > a.max_freq_diff

    gws = (m["P-value"] < GWS).to_numpy()
    for c in f.columns:
        say(f"  {c:15s} removes {f[c].sum():>12,} variants ({(f[c] & gws).sum():,} GWS)")
    keep = ~f.any(axis=1).to_numpy()
    say(f"Variants out: {keep.sum():,} ({n0 - keep.sum():,} removed)   GWS out: {(keep & gws).sum():,}")

    # --- additions -----------------------------------------------------------------
    m["FLAG_LOW_NEFF"] = m["Weight"] < neff_cut
    if not a.neff_filter:
        low = keep & m["FLAG_LOW_NEFF"].to_numpy()
        say(f"  low N_eff (kept, FLAG_LOW_NEFF): {low.sum():>12,} variants ({(low & gws).sum():,} GWS)")
    if "HetISq" in m:
        m["FLAG_HIGH_I2"] = m["HetISq"] > a.i2_flag
    if scheme == "SAMPLESIZE" and "Freq1" in m:
        p = m["Freq1"].clip(1e-4, 1 - 1e-4)
        d = np.sqrt(2 * p * (1 - p) * (m["Weight"] + m["Zscore"] ** 2))
        m["BETA_std"] = m["Zscore"] / d
        m["SE_std"] = 1 / d
        del p, d
    P, chroms, with_pos = add_positions(m, ids, a, gws, say)

    # --- outputs -------------------------------------------------------------------
    n_kept_rows, n_removed_rows, g = write_outputs(m, f, keep, P, chroms, with_pos, a)
    if "FLAG_HIGH_I2" in g:
        say(f"GWS passing QC with HetISq > {a.i2_flag:g}: {g['FLAG_HIGH_I2'].sum():,} "
            "(check for allele-frequency differences before treating as real heterogeneity)")

    # --- completeness check: kept + removed = input, counted in the files written ----
    def data_lines(path):
        with gzip.open(path, "rt") as fh:
            return sum(1 for _ in fh) - 1

    n_kept, n_removed = data_lines(f"{a.out}.tsv.gz"), data_lines(f"{a.out}.removed.tsv.gz")
    ok = n_kept == n_kept_rows and n_removed == n_removed_rows and n_kept + n_removed == n0
    say(f"Check: kept {n_kept:,} + removed {n_removed:,} = {n_kept + n_removed:,} lines written; input {n0:,} "
        f"-> {'OK, every input variant is in one of the two files' if ok else 'MISMATCH, do not delete the input'}")
    with open(f"{a.out}.log", "w") as fh:
        fh.write("\n".join(log) + "\n")
    print(f"Wrote {a.out}.tsv.gz, {a.out}.gws.tsv, {a.out}.removed.tsv.gz, {a.out}.log")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
