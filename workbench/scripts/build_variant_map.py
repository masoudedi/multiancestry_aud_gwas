#!/usr/bin/env python3
"""
One variant map for AoU (all within-ancestry and trans GWAS) and PAU2: hg19 and hg38 positions,
dbSNP 156 rsIDs, every AoU and PAU2 ID, and one key per variant for METAL.

Key (column SNP), hg19:
  * alleles trimmed of shared bases (suffix first, then prefix, moving pos), as in VCF normalisation;
  * SNVs: "chr:pos:A:B" with the alleles sorted (REF is fixed by the genome, so the order carries no
    information, and REGENIE ALLELE0/1 and PAU2 Allele1/2 give the same key);
  * indels: "chr:pos:REF:ALT" with REF first. Sorting would merge different variants: an insertion
    T>TA and a deletion TA>T at the same position, common at multi-allelic sites in repeats.
  AoU variants are lifted hg38 -> hg19 (minus-strand lift: the last base of REF is lifted and the
  alleles are reverse-complemented); those that don't lift get "b38:chr:pos:REF:ALT".
  PAU2 alleles have no REF/ALT order, so a PAU2 indel is oriented (column PAU2_ORIENT) by, in turn:
    id     its own chr:pos_REF_ALT ID
    aou    AoU has exactly one of the two orientations at that position (hg19)
    dbsnp  dbSNP 156 has exactly one of them at the hg38 position
    rsid   dbSNP has both, and PAU2's rsID is the rsID of one of them
    amb    none of these: key "amb:chr:pos:A:B" (sorted); never paired with AoU
  PAU2 SNVs: PAU2_ORIENT = snv.

rsID: dbSNP 156 (split VCF, GRCh38), matched on hg38 position and alleles (same rules as the key). If
several rsIDs match, the lowest number (the oldest, as in PAU2, HapMap3 and 1000G) is kept and N_RSID
counts them. PAU2 SNVs are also tried with complemented alleles (strand flip between builds). Variants
without a dbSNP match keep PAU2's own rsID if it has one (RSID_SOURCE = PAU2).

Output columns (tab-separated, gzip), one row per variant (SNP unique):
  SNP  CHR POS (hg19)  CHR_hg38 POS_hg38  REF ALT (hg38, VCF orientation; NA if unknown)
  RSID N_RSID RSID_SOURCE
  AOU_ID (all AoU IDs of the variant, comma-separated; usually one) N_AOU_ID
  PAU2_ID (all PAU2 IDs, comma-separated) N_PAU2_ID  IN_AOU IN_PAU2  LIFT (plus/minus/failed/pau2)  PAU2_ORIENT
post_meta_qc.py --pos-file reads SNP, CHR, POS, CHR_hg38, POS_hg38 and RSID from it.

Run once per chromosome (parallel, small memory); build_variant_map.sh does the whole job.
Usage (one chromosome):
  python build_variant_map.py --chrom 22 --aou-ids work/aou/chr22.ids --pau2 work/pau2/chr22.tsv \
      --dbsnp GRCh38.dbSNP156_split.vcf.gz --chain hg38ToHg19.over.chain.gz --out work/map/chr22.tsv.gz
  PAU2 rows without hg38 (work/pau2/none.tsv): --chrom none --pau2 work/pau2/none.tsv (no AoU, no dbSNP).
Needs: pandas, liftover, bcftools.
"""
import argparse
import collections
import os
import re
import subprocess
import sys
import tempfile

import pandas as pd

COMP = str.maketrans("ACGTN", "TGCAN")
ALLELE = re.compile(r"^[ACGTN]+$")
PAU2_REF_ALT_ID = re.compile(r"^(?:chr)?[0-9XYM]+:\d+_([ACGTN]+)_([ACGTN]+)$", re.I)


def trim(pos, a, b):
    """Drop bases shared by both alleles: suffix first, then prefix (pos moves right). Order kept."""
    while len(a) > 1 and len(b) > 1 and a[-1] == b[-1]:
        a, b = a[:-1], b[:-1]
    while len(a) > 1 and len(b) > 1 and a[0] == b[0]:
        a, b, pos = a[1:], b[1:], pos + 1
    return pos, a, b


def make_key(chrom, pos, ref, alt):
    """(trimmed pos, allele 1, allele 2, key): SNV alleles sorted, indel alleles as REF, ALT."""
    pos, ref, alt = trim(int(pos), ref.upper(), alt.upper())
    if len(ref) == 1 and len(alt) == 1:
        ref, alt = sorted((ref, alt))
    return pos, ref, alt, f"{chrom}:{pos}:{ref}:{alt}"


def revcomp(a):
    return a.translate(COMP)[::-1]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--chrom", required=True, help="chromosome without 'chr' (e.g. 22, X), or 'none' for PAU2 rows without hg38")
    p.add_argument("--aou-ids", default=None, help="AoU IDs (chr:pos:ref:alt, hg38), one per line")
    p.add_argument("--pau2", default=None, help="PAU2 position table rows for this hg38 chromosome (SNP CHR POS A1 A2 CHR_hg38 POS_hg38 ...)")
    p.add_argument("--dbsnp", default=None, help="dbSNP 156 GRCh38 VCF (bgzip + index)")
    p.add_argument("--dbsnp-contig", default=None, help="contig name in the dbSNP VCF (default: --chrom; e.g. 'chr22' if it uses chr)")
    p.add_argument("--chain", default=None, help="hg38ToHg19.over.chain.gz (needed with --aou-ids)")
    p.add_argument("--bcftools", default="bcftools")
    p.add_argument("--out", required=True)
    return p.parse_args()


def read_aou(path, conv, say):
    """AoU IDs -> hg38 key (for rsIDs), hg19 key (lifted), trimmed hg38 REF/ALT."""
    rows, n_minus, n_fail, n_bad = [], 0, 0, 0
    with open(path) as fh:
        for line in fh:
            vid = line.strip()
            parts = vid.split(":")
            if len(parts) != 4 or not parts[1].isdigit() or not ALLELE.match(parts[2].upper()) or not ALLELE.match(parts[3].upper()):
                n_bad += 1
                continue
            c, pos, ref, alt = parts[0].removeprefix("chr"), int(parts[1]), parts[2].upper(), parts[3].upper()
            p38, _, _, k38 = make_key(c, pos, ref, alt)
            _, r38, a38 = trim(pos, ref, alt)
            hit = conv[c][pos]
            lift = "plus"
            if hit and hit[0][2] == "-":  # minus strand: lift the last base of REF; alleles reverse-complemented
                end = conv[c][pos + len(ref) - 1]
                hit = [(end[0][0], end[0][1], "-")] if end and end[0][2] == "-" else []
                ref, alt, lift = revcomp(ref), revcomp(alt), "minus"
            if hit:
                c19 = hit[0][0].removeprefix("chr")
                p19, _, _, k19 = make_key(c19, hit[0][1], ref, alt)
                n_minus += lift == "minus"
            else:
                c19, p19, k19, lift = None, None, "b38:" + k38, "failed"
                n_fail += 1
            rows.append((k19, c19, p19, c, p38, r38, a38, k38, vid, lift))
    d = pd.DataFrame(rows, columns=["SNP", "CHR", "POS", "CHR_hg38", "POS_hg38", "REF", "ALT", "K38", "AOU_ID", "LIFT"])
    say(f"AoU IDs: {len(d):,} (malformed or symbolic alleles {n_bad:,}); lifted to hg19 {len(d) - n_fail:,} "
        f"(minus strand {n_minus:,}); not lifted {n_fail:,} (key b38:...)")
    return d


def read_pau2_raw(path):
    p = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                    usecols=["SNP", "CHR", "POS", "A1", "A2", "CHR_hg38", "POS_hg38"])
    ok = p["POS"].str.fullmatch(r"\d+") & p["A1"].str.upper().str.fullmatch(ALLELE.pattern) & p["A2"].str.upper().str.fullmatch(ALLELE.pattern)
    return p[ok]


def dbsnp_lookup(a, contig, targets, say):
    """dbSNP records at the target hg38 positions -> {hg38 key: (lowest rs number, number of rsIDs, its REF, ALT)}."""
    with tempfile.TemporaryDirectory() as tmp:
        t = os.path.join(tmp, "targets.tsv")
        pd.DataFrame({"c": contig, "p": sorted(targets)}).to_csv(t, sep="\t", header=False, index=False)
        q = os.path.join(tmp, "dbsnp.tsv")
        view = subprocess.Popen([a.bcftools, "view", "-r", contig, "-T", t, "-Ou", a.dbsnp], stdout=subprocess.PIPE)
        with open(q, "w") as fh:
            r = subprocess.run([a.bcftools, "query", "-f", "%POS\t%ID\t%REF\t%ALT\n"], stdin=view.stdout, stdout=fh)
        view.wait()
        if r.returncode != 0 or view.returncode != 0:
            sys.exit(f"ERROR: bcftools failed for contig {contig}")
        d = pd.read_csv(q, sep="\t", header=None, names=["pos", "id", "ref", "alt"], dtype=str,
                        keep_default_na=False, na_filter=False)  # alleles as plain text: no "NA" -> NaN
    if d.empty and targets:
        sys.exit(f"ERROR: no dbSNP records on contig '{contig}'. Check the contig names (bcftools index -s; "
                 f"DBSNP_PREFIX=chr in build_variant_map.sh if they are chr1..chr22).")
    best, n_skip = {}, 0
    for pos, ids, ref, alt in d.itertuples(index=False):
        nums = [int(x[2:]) for x in ids.split(";") if re.fullmatch(r"rs\d+", x)]
        if not nums or not pos.isdigit() or not ALLELE.match(ref.upper()):
            n_skip += 1
            continue
        for al in alt.split(","):
            if not ALLELE.match(al.upper()):
                continue
            k = make_key(a.chrom, pos, ref, al)[3]
            lo, n, r0, a0 = best.get(k, (None, 0, None, None))
            if lo is None or min(nums) < lo:
                _, r0, a0 = trim(int(pos), ref.upper(), al.upper())
                lo = min(nums)
            best[k] = (lo, n + len(nums), r0, a0)
    say(f"dbSNP records at the target positions: {len(d):,} (skipped, no rsID or invalid alleles: {n_skip:,}); "
        f"distinct allele-matched keys: {len(best):,}")
    return best


def orient_pau2(p, aou_keys, best, say):
    """Key, hg38 key and orientation source for each PAU2 row (see the top)."""
    rows, src = [], collections.Counter()
    for sid, c, pos, a1, a2, c38, p38 in p.itertuples(index=False):
        p19, x, y = trim(int(pos), a1.upper(), a2.upper())
        pos38 = int(p38) + (p19 - int(pos)) if p38.isdigit() else None  # same trimming offset on hg38
        if len(x) == 1 and len(y) == 1:
            k19 = make_key(c, p19, x, y)[3]
            k38 = [make_key(c38, pos38, x, y)[3], make_key(c38, pos38, x.translate(COMP), y.translate(COMP))[3]] if pos38 else []
            how = "snv"
        else:
            o = [(x, y), (y, x)]
            k19s = [f"{c}:{p19}:{r}:{t}" for r, t in o]
            k38s = [f"{c38}:{pos38}:{r}:{t}" for r, t in o] if pos38 else [None, None]
            in_db = [k in best for k in k38s]
            m = PAU2_REF_ALT_ID.match(sid)
            pick, how = None, "amb"
            if m:
                _, r, t = trim(p19, m.group(1).upper(), m.group(2).upper())
                if (r, t) in o:
                    pick, how = o.index((r, t)), "id"
            if pick is None and (k19s[0] in aou_keys) != (k19s[1] in aou_keys):
                pick, how = (0 if k19s[0] in aou_keys else 1), "aou"
            if pick is None and in_db[0] != in_db[1]:
                pick, how = (0 if in_db[0] else 1), "dbsnp"
            if pick is None and all(in_db) and re.fullmatch(r"rs\d+", sid):
                hits = [i for i in (0, 1) if best[k38s[i]][0] == int(sid[2:])]
                if len(hits) == 1:
                    pick, how = hits[0], "rsid"
            if pick is None:
                s1, s2 = sorted((x, y))
                k19, k38 = f"amb:{c}:{p19}:{s1}:{s2}", []
            else:
                k19, k38 = k19s[pick], [k38s[pick]] if pos38 else []
        src[how] += 1
        rows.append((k19, c, p19, c38 if pos38 else None, pos38, k38, sid, how))
    d = pd.DataFrame(rows, columns=["SNP", "CHR", "POS", "CHR_hg38", "POS_hg38", "K38S", "PAU2_ID", "PAU2_ORIENT"])
    say(f"PAU2 rows: {len(d):,}; orientation: {dict(src)}")
    return d


def main():
    a = parse_args()
    log = []

    def say(msg):
        print(f"[chr{a.chrom}] {msg}", flush=True)
        log.append(msg)

    aou = pd.DataFrame()
    if a.aou_ids:
        from liftover import ChainFile
        aou = read_aou(a.aou_ids, ChainFile(a.chain, one_based=True), say)
    praw = read_pau2_raw(a.pau2) if a.pau2 and os.path.exists(a.pau2) else pd.DataFrame()

    best = {}
    if a.dbsnp and a.chrom != "none" and (len(aou) or len(praw)):
        targets = set()
        for vid in (aou["AOU_ID"] if len(aou) else []):
            pos = int(vid.split(":")[1])
            targets.update((pos, pos - 1))
        for p38 in (praw["POS_hg38"] if len(praw) else []):
            if p38.isdigit():
                targets.update((int(p38), int(p38) - 1))
        best = dbsnp_lookup(a, a.dbsnp_contig or a.chrom, targets, say)

    none4 = (None, 0, None, None)
    parts = []
    if len(aou):
        r = [best.get(k, none4) for k in aou["K38"]]
        aou["RSNUM"], aou["N_RSID"] = [x[0] for x in r], [x[1] for x in r]
        g = aou.groupby("SNP", sort=False)
        n_multi = int((g.size() > 1).sum())
        aou = g.agg(CHR=("CHR", "first"), POS=("POS", "first"), CHR_hg38=("CHR_hg38", "first"), POS_hg38=("POS_hg38", "first"),
                    REF=("REF", "first"), ALT=("ALT", "first"), RSNUM=("RSNUM", "first"), N_RSID=("N_RSID", "first"),
                    AOU_ID=("AOU_ID", ",".join), N_AOU_ID=("AOU_ID", "size"), LIFT=("LIFT", "first")).reset_index()
        say(f"AoU: {len(aou):,} variants, {aou['RSNUM'].notna().sum():,} with a dbSNP rsID; "
            f"variants with more than one AoU ID (same variant written differently): {n_multi:,}")
        parts.append(aou)
    if len(praw):
        pau = orient_pau2(praw, set(aou["SNP"]) if len(aou) else set(), best, say)
        r = [next((best[k] for k in ks if k in best), none4) for ks in pau["K38S"]]
        pau["RSNUM"], pau["N_RSID"] = [x[0] for x in r], [x[1] for x in r]
        pau["REF"], pau["ALT"] = [x[2] for x in r], [x[3] for x in r]
        g = pau.groupby("SNP", sort=False)
        pau = g.agg(CHR=("CHR", "first"), POS=("POS", "first"), CHR_hg38=("CHR_hg38", "first"), POS_hg38=("POS_hg38", "first"),
                    REF=("REF", "first"), ALT=("ALT", "first"), RSNUM=("RSNUM", "first"), N_RSID=("N_RSID", "first"),
                    PAU2_ID=("PAU2_ID", ",".join), N_PAU2_ID=("PAU2_ID", "size"), PAU2_ORIENT=("PAU2_ORIENT", "first")).reset_index()
        say(f"PAU2: {len(pau):,} variants, {pau['RSNUM'].notna().sum():,} with a dbSNP rsID")
        parts.append(pau)

    cols = ["CHR", "POS", "CHR_hg38", "POS_hg38", "REF", "ALT", "RSNUM", "N_RSID"]
    if len(parts) == 2:
        m = parts[0].merge(parts[1], on="SNP", how="outer", suffixes=("", "_p"))
        for c in cols:  # AoU's own hg38 and lifted hg19 (and its REF/ALT, rsID); PAU2 values where AoU has none
            m[c] = m[c].where(m[c].notna(), m[f"{c}_p"])
        m = m.drop(columns=[f"{c}_p" for c in cols])
    else:
        m = parts[0]
    for c, empty in (("AOU_ID", pd.NA), ("PAU2_ID", pd.NA), ("LIFT", pd.NA), ("PAU2_ORIENT", pd.NA), ("N_AOU_ID", 0), ("N_PAU2_ID", 0)):
        if c not in m:
            m[c] = empty
    m["IN_AOU"], m["IN_PAU2"] = m["AOU_ID"].notna(), m["PAU2_ID"].notna()
    for c in ("N_AOU_ID", "N_PAU2_ID"):
        m[c] = pd.to_numeric(m[c]).fillna(0).astype(int)
    m["LIFT"] = m["LIFT"].fillna("pau2")
    m["RSID"] = ["rs%d" % x if pd.notna(x) else pd.NA for x in m["RSNUM"]]
    m["RSID_SOURCE"] = m["RSID"].notna().map({True: "dbSNP156", False: pd.NA})
    first_pau2 = m["PAU2_ID"].astype(str).str.split(",").str[0]
    fb = m["RSID"].isna() & first_pau2.str.fullmatch(r"rs\d+")
    m.loc[fb, "RSID"], m.loc[fb, "RSID_SOURCE"] = first_pau2[fb], "PAU2"
    for c in ("POS", "POS_hg38"):
        m[c] = pd.to_numeric(m[c]).astype("Int64")
    m["N_RSID"] = pd.to_numeric(m["N_RSID"]).fillna(0).astype(int)
    m = m.sort_values(["POS_hg38", "POS"], na_position="last")
    out_cols = ["SNP", "CHR", "POS", "CHR_hg38", "POS_hg38", "REF", "ALT", "RSID", "N_RSID", "RSID_SOURCE",
                "AOU_ID", "N_AOU_ID", "PAU2_ID", "N_PAU2_ID", "IN_AOU", "IN_PAU2", "LIFT", "PAU2_ORIENT"]
    m[out_cols].to_csv(a.out + ".tmp", sep="\t", index=False, na_rep="NA", compression="gzip")
    os.replace(a.out + ".tmp", a.out)  # complete maps only: the wrapper skips chromosomes whose map exists
    say(f"Map: {len(m):,} variants; in both AoU and PAU2 {(m['IN_AOU'] & m['IN_PAU2']).sum():,}; AoU only "
        f"{(m['IN_AOU'] & ~m['IN_PAU2']).sum():,}; PAU2 only {(~m['IN_AOU'] & m['IN_PAU2']).sum():,}; "
        f"with rsID {m['RSID'].notna().sum():,} (dbSNP {(m['RSID_SOURCE'] == 'dbSNP156').sum():,}, PAU2 fallback "
        f"{(m['RSID_SOURCE'] == 'PAU2').sum():,}); several rsIDs {(m['N_RSID'] > 1).sum():,}; "
        f"AoU IDs in the map {m['N_AOU_ID'].sum():,}")
    with open(a.out.removesuffix(".gz").removesuffix(".tsv") + ".log", "w") as fh:
        fh.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
