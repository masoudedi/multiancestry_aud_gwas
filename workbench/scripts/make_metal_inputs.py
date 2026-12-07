#!/usr/bin/env python3
"""
METAL inputs keyed on the variant map (build_variant_map.py), for AoU and PAU2, and the METAL script.

All inputs use the same MarkerName, the map's KEY (hg19; SNVs chr:pos:A:B sorted, indels chr:pos:REF:ALT),
so AoU and PAU2 pair on position and alleles, not on rsIDs. Output columns (tab-separated):
  SNP A1 A2 EAF Beta SE P N     (A1 = effect allele, EAF = its frequency, N = effective sample size)

aou    annotated REGENIE results (annotate_regenie.py: KEY, N_EFF appended), one or more files per analysis,
       e.g. all chromosomes of one ancestry. A1 = ALLELE1, A2 = ALLELE0, EAF = A1FREQ, Beta/SE, P = 10^-LOG10P,
       N = N_EFF (this variant's own 4/(1/N_CASES + 1/N_CONTROLS)). Rows without KEY, N_EFF or LOG10P are dropped.
       Alleles are put on the hg19 strand of the key when the variant lifted to hg19 on the minus strand (otherwise
       METAL sees PAU2 and AoU alleles as mismatched). Two AoU IDs with the same key: the one with the larger N is kept.
       --min-mac-cc N drops variants with fewer than N minor-allele copies in cases or in controls (PGC-MDD uses 20;
       needs A1FREQ_CASES/A1FREQ_CONTROLS from --af-cc). Off by default.
pau2   a PAU2 summary-statistics file (SNP_ID Chrosome Position Allele1 Allele2 ... EAF SampleSize Effect SE PValue),
       KEY from the map's PAU2_ID; the row's hg19 position and alleles must match the key (otherwise dropped: PAU2
       reuses some IDs for other variants across files). A1 = Allele1, N = SampleSize (already N_eff).
script one METAL script: SCHEME SAMPLESIZE (N_eff weights), AVERAGEFREQ/MINMAXFREQ, ANALYZE HETEROGENEITY,
       PAU2 processed first (Direction = PAU2, AoU).
plan   all METAL scripts of the project, one file per meta-analysis, and run_metas.sh (METAL in dependency
       order, then post_meta_qc.py on every output, then het_retest.py test + apply on the SAMPLESIZE ones:
       final files <name>_QCed_hetstd.*). For each phenotype (AUD, AUD_inout):
         <pheno>_AoU_PAU2_<anc>             anc = eur, afr, eas: SAMPLESIZE; PROCESS PAU2 AUD, then AoU
         <pheno>_AoU_cross_ancestry         AoU eur, afr, amr, eas, sas: STDERR (log-OR); TotalN = summed N_eff
         <pheno>_AoU_PAU2_cross_ancestry    the three per-ancestry meta outputs (raw .tbl) + AoU amr + AoU sas:
                                            SAMPLESIZE; Direction = EUR, AFR, EAS, AMR, SAS. AoU AFR/EUR/EAS are
                                            inside the per-ancestry metas, so they are not added again.
         <pheno>_AoU_PAU2_cross_ancestry_noAMR_SAS
                                            sensitivity: the same without AoU AMR and SAS (Direction = EUR, AFR,
                                            EAS), to see what the two groups add.
       Inputs expected in --metal-dir (made with the aou / pau2 commands):
         aou_<pheno>_<anc>.metal_input   (anc = eur, afr, amr, eas, sas)
         pau2_AUD_<anc>.metal_input      (anc = eur, afr, eas; PAU2 AUD is used for both phenotypes)
A1/A2 are always written trimmed (shared bases removed), i.e. exactly the key's alleles, for AoU and PAU2 alike:
METAL compares allele text, so C/G in one file and AAAAC/AAAAG in the other would be a "Bad alleles" drop.
Each run writes <out>.log with the counts.

Usage:
  M=variant_map
  python make_metal_inputs.py aou  --in annotated/*_eur_*AUD_annotated.regenie.gz --out metal/aou_AUD_eur.metal_input
  python make_metal_inputs.py pau2 --in $V9/PAU2/AUD_EUR_Aug2023.txt.gz --map $M/variant_map_aou_pau2.tsv.gz \
      --out metal/pau2_AUD_eur.metal_input
  python make_metal_inputs.py script --pau2 metal/pau2_AUD_eur.metal_input --aou metal/aou_AUD_eur.metal_input \
      --out metal/AUD_AoU_PAU2_eur_meta > metal/AUD_AoU_PAU2_eur.metal
  metal < metal/AUD_AoU_PAU2_eur.metal > metal/AUD_AoU_PAU2_eur.metal.log
  All metas at once:
  python make_metal_inputs.py plan --metal-dir metal --map $M/variant_map_aou_pau2.tsv.gz && bash metal/run_metas.sh
Then post_meta_qc.py --in metal/AUD_AoU_PAU2_eur_meta1.tbl --pos-file $M/variant_map_aou_pau2.tsv.gz (positions + RSID).
"""
import argparse
import gzip
import os
import sys

import numpy as np
import pandas as pd

CHUNK = 500_000
COMP = str.maketrans("ACGTN", "TGCAN")
OUT_COLS = ["SNP", "A1", "A2", "EAF", "Beta", "SE", "P", "N"]


def trim(pos, a, b):
    """Same normalisation as build_variant_map.py: shared suffix, then prefix (pos moves right)."""
    while len(a) > 1 and len(b) > 1 and a[-1] == b[-1]:
        a, b = a[:-1], b[:-1]
    while len(a) > 1 and len(b) > 1 and a[0] == b[0]:
        a, b, pos = a[1:], b[1:], pos + 1
    return pos, a, b


def key_parts(key):
    """KEY -> (chr, pos, allele set); 'amb:' / 'b38:' prefixes removed."""
    k = key.split(":", 1)[1] if key.startswith(("amb:", "b38:")) else key
    c, p, x, y = k.split(":")
    return c, int(p), {x, y}


def open_out(path):
    return gzip.open(path, "wt", compresslevel=6) if path.endswith(".gz") else open(path, "w")


def say_to(log):
    def say(msg):
        print(msg, flush=True)
        log.append(msg)
    return say


def aou(a):
    log = []
    say = say_to(log)
    n = dict(rows=0, no_key=0, no_stat=0, mac=0, flipped=0, allele_mismatch=0, dup=0, written=0)
    seen = set()
    with open_out(a.out) as fh:
        fh.write("\t".join(OUT_COLS) + "\n")
        buf, buf_chr = [], None

        def flush():
            if not buf:
                return
            d = pd.concat(buf).sort_values("N", ascending=False)
            dup = d.duplicated("SNP") | d["SNP"].isin(seen)
            n["dup"] += int(dup.sum())
            d = d[~dup]
            seen.update(d["SNP"])
            d = d.sort_index()
            d[OUT_COLS].to_csv(fh, sep="\t", index=False, header=False, float_format="%.6g")
            n["written"] += len(d)
            buf.clear()

        for f in a.inp:
            say(f"reading {f}")
            for ch in pd.read_csv(f, sep=r"\s+", dtype=str, keep_default_na=False, chunksize=CHUNK):
                ch = ch[ch["CHROM"] != "CHROM"]
                n["rows"] += len(ch)
                miss = [c for c in ("KEY", "N_EFF") if c not in ch]
                if miss:
                    sys.exit(f"ERROR: {f} has no {miss}; run annotate_regenie.py first (N_EFF needs REGENIE --af-cc)")
                ok_key = ch["KEY"] != "NA"
                ok_stat = (ch["LOG10P"] != "NA") & (ch["N_EFF"] != "NA") & (ch["BETA"] != "NA") & (ch["SE"] != "NA")
                n["no_key"] += int((~ok_key).sum())
                n["no_stat"] += int((ok_key & ~ok_stat).sum())
                ch = ch[ok_key & ok_stat]
                if a.min_mac_cc:
                    num = lambda c: pd.to_numeric(ch[c], errors="coerce")
                    fca, fco = num("A1FREQ_CASES"), num("A1FREQ_CONTROLS")
                    mac_ca = 2 * num("N_CASES") * np.minimum(fca, 1 - fca)
                    mac_co = 2 * num("N_CONTROLS") * np.minimum(fco, 1 - fco)
                    keep = (mac_ca >= a.min_mac_cc) & (mac_co >= a.min_mac_cc)
                    n["mac"] += int((~keep).sum())
                    ch = ch[keep]
                # alleles on the strand of the key (hg19): flip when the variant lifted on the minus strand
                a1, a2 = ch["ALLELE1"].str.upper().tolist(), ch["ALLELE0"].str.upper().tolist()
                pos = ch["GENPOS"].astype(int).tolist()
                out1, out2, bad = [], [], []
                for k, x, y, p in zip(ch["KEY"], a1, a2, pos):
                    _, _, ks = key_parts(k)
                    _, tx, ty = trim(p, x, y)
                    if {tx, ty} == ks or k.startswith("b38:"):
                        out1.append(tx); out2.append(ty); bad.append(False)
                    else:
                        rx, ry = x.translate(COMP)[::-1], y.translate(COMP)[::-1]
                        _, tx, ty = trim(0, rx, ry)
                        ok = {tx, ty} == ks
                        out1.append(tx); out2.append(ty); bad.append(not ok)
                        n["flipped"] += ok
                bad = np.array(bad)
                n["allele_mismatch"] += int(bad.sum())
                d = pd.DataFrame({"SNP": ch["KEY"].values, "A1": out1, "A2": out2,
                                  "EAF": pd.to_numeric(ch["A1FREQ"]).values, "Beta": pd.to_numeric(ch["BETA"]).values,
                                  "SE": pd.to_numeric(ch["SE"]).values,
                                  "P": np.clip(10 ** -pd.to_numeric(ch["LOG10P"]).values, 1e-300, 1),
                                  "N": pd.to_numeric(ch["N_EFF"]).values, "CHROM": ch["CHROM"].values},
                                 index=ch.index)[~bad]
                for c, g in d.groupby("CHROM", sort=False):  # duplicates are resolved per chromosome
                    if c != buf_chr:
                        flush()
                        buf_chr = c
                    buf.append(g)
        flush()
    say(f"rows {n['rows']:,}; no KEY (not in the map) {n['no_key']:,}; no LOG10P/N_EFF/BETA/SE {n['no_stat']:,}; "
        f"MAC < {a.min_mac_cc} in cases or controls {n['mac']:,}; alleles flipped to the hg19 strand {n['flipped']:,}; "
        f"alleles not matching the key (dropped) {n['allele_mismatch']:,}; duplicate keys dropped {n['dup']:,}; "
        f"written {n['written']:,}")
    with open(a.out.removesuffix(".gz") + ".log", "w") as fh:
        fh.write("\n".join(log) + "\n")


def pau2(a):
    log = []
    say = say_to(log)
    say(f"reading the map {a.map}")
    m = pd.read_csv(a.map, sep="\t", dtype=str, keep_default_na=False, usecols=["SNP", "PAU2_ID"])
    m = m[m["PAU2_ID"] != "NA"]
    lookup = m.assign(PAU2_ID=m["PAU2_ID"].str.split(",")).explode("PAU2_ID").drop_duplicates("PAU2_ID").set_index("PAU2_ID")["SNP"]
    del m
    n = dict(rows=0, no_key=0, mismatch=0, no_stat=0, dup=0, written=0)
    seen = set()
    with open_out(a.out) as fh:
        fh.write("\t".join(OUT_COLS) + "\n")
        for ch in pd.read_csv(a.inp, sep=r"\s+", dtype=str, keep_default_na=False, chunksize=CHUNK):
            n["rows"] += len(ch)
            key = ch["SNP_ID"].map(lookup)
            n["no_key"] += int(key.isna().sum())
            ch, key = ch[key.notna()], key[key.notna()]
            ok, t1, t2 = [], [], []
            for k, c, p, x, y in zip(key, ch["Chrosome"], ch["Position"], ch["Allele1"], ch["Allele2"]):
                kc, kp, ks = key_parts(k)
                tp, tx, ty = trim(int(p), x.upper(), y.upper())
                ok.append(c == kc and tp == kp and {tx, ty} == ks)
                t1.append(tx); t2.append(ty)
            ok = np.array(ok, bool)
            n["mismatch"] += int((~ok).sum())
            ch, key = ch[ok], key[ok]
            t1, t2 = np.array(t1, dtype=object)[ok], np.array(t2, dtype=object)[ok]
            stat = (ch["PValue"] != "NA") & (ch["Effect"] != "NA") & (ch["SE"] != "NA") & (ch["SampleSize"] != "NA")
            n["no_stat"] += int((~stat).sum())
            ch, key, t1, t2 = ch[stat], key[stat], t1[stat.values], t2[stat.values]
            d = pd.DataFrame({"SNP": key.values, "A1": t1, "A2": t2,
                              "EAF": ch["EAF"].values, "Beta": ch["Effect"].values, "SE": ch["SE"].values,
                              "P": ch["PValue"].values, "N": ch["SampleSize"].values})
            dup = d["SNP"].duplicated() | d["SNP"].isin(seen)
            n["dup"] += int(dup.sum())
            d = d[~dup]
            seen.update(d["SNP"])
            d.to_csv(fh, sep="\t", index=False, header=False)
            n["written"] += len(d)
    say(f"{a.inp}: rows {n['rows']:,}; ID not in the map {n['no_key']:,}; position/alleles not matching the key "
        f"{n['mismatch']:,}; missing statistics {n['no_stat']:,}; duplicate keys dropped {n['dup']:,}; written {n['written']:,}")
    with open(a.out.removesuffix(".gz") + ".log", "w") as fh:
        fh.write("\n".join(log) + "\n")


def script(a):
    print(f"""# METAL: AoU + PAU2, sample-size (N_eff) weighted Z-score meta-analysis. Written by make_metal_inputs.py.
# PAU2 is processed first, so Direction = PAU2, AoU.
MARKERLABEL   SNP
ALLELELABELS  A1 A2
EFFECTLABEL   Beta
STDERRLABEL   SE
PVALUELABEL   P
WEIGHTLABEL   N
FREQLABEL     EAF
SCHEME        SAMPLESIZE
GENOMICCONTROL OFF
AVERAGEFREQ   ON
MINMAXFREQ    ON

PROCESS       {a.pau2}
PROCESS       {a.aou}

OUTFILE       {a.out} .tbl
ANALYZE       HETEROGENEITY
QUIT""")


PHENOS = ["AUD", "AUD_inout"]
PAU2_ANC = ["eur", "afr", "eas"]
AOU_ANC = ["eur", "afr", "amr", "eas", "sas"]
INPUT_LABELS = """MARKERLABEL   SNP
ALLELELABELS  A1 A2
EFFECTLABEL   Beta
STDERRLABEL   SE
PVALUELABEL   P
WEIGHTLABEL   N
FREQLABEL     EAF"""
TBL_LABELS = """MARKERLABEL   MarkerName
ALLELELABELS  Allele1 Allele2
EFFECTLABEL   Zscore
PVALUELABEL   P-value
WEIGHTLABEL   Weight
FREQLABEL     Freq1"""


def metal_file(path, header, body, out):
    with open(path, "w") as fh:
        fh.write(f"""# {header}
# Written by make_metal_inputs.py plan.
GENOMICCONTROL OFF
AVERAGEFREQ   ON
MINMAXFREQ    ON
{body}
OUTFILE       {out} .tbl
ANALYZE       HETEROGENEITY
QUIT
""")


def plan(a):
    d = os.path.abspath(a.metal_dir)
    os.makedirs(d, exist_ok=True)
    inp = lambda name: os.path.join(d, name)
    run = ["#!/usr/bin/env bash", "# Runs every meta-analysis, then post_meta_qc.py on each output and het_retest.py on the SAMPLESIZE "
           "ones. Written by make_metal_inputs.py plan.",
           "set -euo pipefail", f'METAL=${{METAL:-{a.metal}}}', f'QC=${{QC:-{a.post_meta_qc}}}', f'HET=${{HET:-{a.het_retest}}}',
           f'MAP={a.map}', f"cd {d}", ""]
    het = lambda name: (f'python3 "$HET" test --metal-script {name}.metal --qc {name}_QCed && '
                        f'python3 "$HET" apply --qc {name}_QCed --out {name}_QCed_hetstd')
    need, qc = set(), []
    for ph in PHENOS:
        tbl = {}
        for anc in PAU2_ANC:  # 1. AoU + PAU2 per ancestry
            name = f"{ph}_AoU_PAU2_{anc}"
            p_in, a_in = inp(f"pau2_AUD_{anc}.metal_input"), inp(f"aou_{ph}_{anc}.metal_input")
            need.update([p_in, a_in])
            metal_file(inp(name + ".metal"), f"{ph}, {anc.upper()}: AoU + PAU2 AUD, sample-size (N_eff) weighted; Direction = PAU2, AoU",
                       f"SCHEME        SAMPLESIZE\n{INPUT_LABELS}\nPROCESS       {p_in}\nPROCESS       {a_in}", inp(name))
            run.append(f'"$METAL" < {name}.metal > {name}.metal.log')
            tbl[anc] = inp(name + "1.tbl")
            qc += [f'python3 "$QC" --in {name}1.tbl --out {name}_QCed --pos-file "$MAP"', het(name)]
        name = f"{ph}_AoU_cross_ancestry"  # 2. AoU only, all ancestries, log-OR
        ins = [inp(f"aou_{ph}_{anc}.metal_input") for anc in AOU_ANC]
        need.update(ins)
        body = "SCHEME        STDERR\n" + INPUT_LABELS + "\nCUSTOMVARIABLE TotalN\nLABEL         TotalN AS N\n" + "\n".join(f"PROCESS       {x}" for x in ins)
        metal_file(inp(name + ".metal"), f"{ph}: AoU across ancestries, inverse-variance (log-OR); TotalN = summed N_eff; "
                   f"Direction = {', '.join(x.upper() for x in AOU_ANC)}", body, inp(name))
        run.append(f'"$METAL" < {name}.metal > {name}.metal.log')
        qc.append(f'python3 "$QC" --in {name}1.tbl --out {name}_QCed --neff-col TotalN --pos-file "$MAP"')
        name = f"{ph}_AoU_PAU2_cross_ancestry"  # 3. AoU + PAU2 across ancestries
        body = ("SCHEME        SAMPLESIZE\n" + TBL_LABELS + "\n" + "\n".join(f"PROCESS       {tbl[x]}" for x in PAU2_ANC)
                + "\n" + INPUT_LABELS + "\n" + "\n".join(f"PROCESS       {inp(f'aou_{ph}_{x}.metal_input')}" for x in ("amr", "sas")))
        metal_file(inp(name + ".metal"), f"{ph}: AoU + PAU2 across ancestries, sample-size (N_eff) weighted; per-ancestry metas (raw) + "
                   f"AoU AMR, SAS; Direction = EUR, AFR, EAS, AMR, SAS", body, inp(name))
        run.append(f'"$METAL" < {name}.metal > {name}.metal.log')
        qc += [f'python3 "$QC" --in {name}1.tbl --out {name}_QCed --pos-file "$MAP"', het(name)]
        name = f"{ph}_AoU_PAU2_cross_ancestry_noAMR_SAS"  # 4. sensitivity: without AoU AMR and SAS
        body = "SCHEME        SAMPLESIZE\n" + TBL_LABELS + "\n" + "\n".join(f"PROCESS       {tbl[x]}" for x in PAU2_ANC)
        metal_file(inp(name + ".metal"), f"{ph}: AoU + PAU2 across ancestries WITHOUT AoU AMR and SAS (sensitivity); "
                   f"per-ancestry metas (raw); Direction = EUR, AFR, EAS", body, inp(name))
        run.append(f'"$METAL" < {name}.metal > {name}.metal.log')
        qc += [f'python3 "$QC" --in {name}1.tbl --out {name}_QCed --pos-file "$MAP"', het(name)]
    run[9:9] = ["# inputs (made with make_metal_inputs.py aou / pau2)",
                f"for f in {' '.join(os.path.basename(x) for x in sorted(need))}; do",
                '  [ -s "$f" ] || { echo "missing input: $f" >&2; exit 1; }', "done", ""]
    run += ["", "# post-meta QC: positions, RSID, flags; heterogeneity re-test on standardised beta (SAMPLESIZE)"] + qc + ["", 'echo "All metas and QC done."']
    with open(inp("run_metas.sh"), "w") as fh:
        fh.write("\n".join(run) + "\n")
    print(f"Wrote {len(PHENOS) * (len(PAU2_ANC) + 3)} METAL scripts and run_metas.sh to {d}")
    print("Inputs needed:\n  " + "\n  ".join(os.path.basename(x) for x in sorted(need)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("aou")
    s.add_argument("--in", dest="inp", nargs="+", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--min-mac-cc", type=float, default=0)
    s = sub.add_parser("pau2")
    s.add_argument("--in", dest="inp", required=True)
    s.add_argument("--map", required=True, help="variant_map_aou_pau2.tsv.gz")
    s.add_argument("--out", required=True)
    s = sub.add_parser("script")
    s.add_argument("--pau2", required=True)
    s.add_argument("--aou", required=True)
    s.add_argument("--out", required=True, help="METAL OUTFILE prefix (METAL adds 1.tbl)")
    s = sub.add_parser("plan")
    s.add_argument("--metal-dir", required=True, help="folder with the METAL inputs; scripts and outputs go here")
    s.add_argument("--map", required=True, help="variant_map_aou_pau2.tsv.gz (post_meta_qc --pos-file)")
    s.add_argument("--metal", default="~/generic-metal/metal", help="METAL binary (default ~/generic-metal/metal)")
    s.add_argument("--post-meta-qc", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "post_meta_qc.py"))
    s.add_argument("--het-retest", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "het_retest.py"))
    a = p.parse_args()
    {"aou": aou, "pau2": pau2, "script": script, "plan": plan}[a.cmd](a)


if __name__ == "__main__":
    main()
