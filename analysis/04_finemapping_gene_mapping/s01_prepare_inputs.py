#!/usr/bin/env python3
"""
S1. One GWAS or meta-analysis file -> one standard table + the input file of every tool of the pipeline.

Input formats (found from the header; .gz or plain):
  meta     post_meta_qc.py output, METAL SAMPLESIZE: MarkerName Allele1 Allele2 Freq1 Weight Zscore P-value
           BETA_std SE_std CHR POS, optional CHR_hg38 POS_hg38 RSID N_STUDIES. STDERR runs (log-OR) have
           Effect StdErr instead of BETA_std SE_std. Fine-mapping uses the whole meta-analysis: give both
           <out>.tsv.gz and <out>.removed.tsv.gz (same columns + QC flags; together = the METAL .tbl).
  pau2     PAU2 public files: SNP_ID Chrosome Position(hg19) Allele1 Allele2 EAF SampleSize Effect SE PValue.
           Effect/SE are the Z -> beta conversion (Zhu 2016), the scale of BETA_std. --pos-file adds hg38
           (PAU2_AUD_positions_hg19_hg38.tsv.gz from pau2_positions.py).
  regenie  annotate_regenie.py output (AoU alone): CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N BETA SE LOG10P
           KEY RSID CHR_hg19 POS_hg19 [N_EFF]. log-OR; N = N_EFF when present.

Outputs, <out-dir>/<name>.<suffix>:
  std.tsv.gz         every kept variant: SNP CHR POS POS_hg38 A1 A2 FREQ MAF Z P N BETA SE [N_STUDIES]
                     POS = hg19 (PolyFun, MAGMA, the BESD files and FUSION are hg19); POS_hg38 for the loci,
                     which come in hg38. A1 = effect allele, FREQ = A1 frequency. SNP = rsID, else
                     chr:pos:A1:A2 (hg19).
  ma                 SMR, GCTA-COJO: SNP A1 A2 freq b se p n (b/se = BETA/SE; one row per rsID)
  magma.tsv          MAGMA --pval: SNP P N (same rows)
  fusion.sumstats    FUSION: SNP A1 A2 Z (same rows)
  polyfun_in.tsv.gz  input of PolyFun's munge_polyfun_sumstats.py: SNP CHR BP A1 A2 Z N MAF (every variant;
                     PolyFun matches on CHR, BP and alleles)
  s01.log            counts and the positive-control check (config/positive_controls.tsv)

Rows removed (counted in the log): no hg19 position, not chr 1-22, missing Z/N/alleles, SE <= 0, and duplicate
variants (same position and alleles; the one with the largest N, then smallest P, is kept). No MAF or N filter
here: each step applies its own. P = 0 (underflow) is set to 1e-300 for MAGMA. For the rsID-keyed files, an rsID on
several rows (multi-allelic sites) keeps the largest N, then smallest P.

Example:
  python s01_prepare_inputs.py --sumstats AUD_AoU_PAU2_eur_QCed_hetstd.tsv.gz AUD_AoU_PAU2_eur_QCed_hetstd.removed.tsv.gz \
      --name AoU_PAU2_AUD_EUR --anc EUR --out-dir $FM_WORK/AoU_PAU2_AUD_EUR/s01
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CONTROLS = os.path.join(HERE, "config", "positive_controls.tsv")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sumstats", required=True, nargs="+",
                   help="one file, or several of the same format that are concatenated (e.g. the post_meta_qc "
                        "<out>.tsv.gz and <out>.removed.tsv.gz = the whole meta-analysis)")
    p.add_argument("--name", required=True, help="name of this run, used for every file (e.g. AoU_PAU2_AUD_EUR)")
    p.add_argument("--anc", required=True, help="EUR, AFR, EAS, AMR, SAS or trans (positive controls, log)")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--format", choices=["auto", "meta", "pau2", "regenie"], default="auto")
    p.add_argument("--pos-file", default=None, help="SNP CHR POS CHR_hg38 POS_hg38 table, for files without hg38")
    p.add_argument("--controls", default=CONTROLS)
    return p.parse_args()


class Log:
    def __init__(self, path):
        self.f = open(path, "w")

    def __call__(self, msg=""):
        print(msg)
        self.f.write(msg + "\n")
        self.f.flush()


def detect_format(cols):
    if {"Zscore", "Weight", "MarkerName"} <= cols:
        return "meta"
    if {"SNP_ID", "Chrosome", "Position"} <= cols:
        return "pau2"
    if {"ALLELE1", "ALLELE0", "LOG10P"} <= cols:
        return "regenie"
    sys.exit(f"ERROR: unknown format; columns: {sorted(cols)}")


def read_meta(path, cols):
    be = ("BETA_std", "SE_std") if "BETA_std" in cols else ("Effect", "StdErr")
    want = ["MarkerName", "Allele1", "Allele2", "Freq1", "Weight", "Zscore", "P-value", be[0], be[1], "CHR", "POS"]
    want += [c for c in ("CHR_hg38", "POS_hg38", "RSID", "N_STUDIES") if c in cols]
    d = pd.read_csv(path, sep="\t", usecols=want, dtype={"CHR": str, "CHR_hg38": str}, na_values=["NA", "."])
    out = pd.DataFrame({
        "ID": d["MarkerName"], "RSID": d["RSID"] if "RSID" in d else d["MarkerName"],
        "CHR": d["CHR"], "POS": d["POS"], "A1": d["Allele1"], "A2": d["Allele2"], "FREQ": d["Freq1"],
        "Z": d["Zscore"], "P": d["P-value"], "N": d["Weight"], "BETA": d[be[0]], "SE": d[be[1]]})
    if "POS_hg38" in d:
        out["CHR_hg38"], out["POS_hg38"] = d["CHR_hg38"], d["POS_hg38"]
    if "N_STUDIES" in d:
        out["N_STUDIES"] = d["N_STUDIES"]
    return out, f"{be[0]}/{be[1]}"


def read_pau2(path, pos_file, log):
    d = pd.read_csv(path, sep=r"\s+", usecols=["SNP_ID", "Chrosome", "Position", "Allele1", "Allele2", "EAF",
                                               "SampleSize", "Effect", "SE", "PValue"], dtype={"Chrosome": str})
    out = pd.DataFrame({
        "ID": d["SNP_ID"], "RSID": d["SNP_ID"], "CHR": d["Chrosome"], "POS": d["Position"],
        "A1": d["Allele1"], "A2": d["Allele2"], "FREQ": d["EAF"], "Z": d["Effect"] / d["SE"], "P": d["PValue"],
        "N": d["SampleSize"], "BETA": d["Effect"], "SE": d["SE"]})
    if pos_file:
        pos = pd.read_csv(pos_file, sep="\t", usecols=["SNP", "CHR", "POS", "CHR_hg38", "POS_hg38"],
                          dtype={"CHR": str, "CHR_hg38": str})
        pos = pos.drop_duplicates(["SNP", "CHR", "POS"])
        out = out.merge(pos.rename(columns={"SNP": "ID"}), on=["ID", "CHR", "POS"], how="left")
        log(f"hg38 positions from {os.path.basename(pos_file)}: {out['POS_hg38'].notna().sum():,} of {len(out):,}")
    return out, "Effect/SE (Z -> beta, Zhu 2016)"


def read_regenie(path, cols):
    want = ["CHROM", "GENPOS", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE", "LOG10P", "KEY", "RSID",
            "CHR_hg19", "POS_hg19"] + (["N_EFF"] if "N_EFF" in cols else [])
    d = pd.read_csv(path, sep=r"\s+", usecols=want, dtype={"CHROM": str, "CHR_hg19": str}, na_values=["NA"])
    out = pd.DataFrame({
        "ID": d["KEY"], "RSID": d["RSID"], "CHR": d["CHR_hg19"], "POS": d["POS_hg19"], "A1": d["ALLELE1"],
        "A2": d["ALLELE0"], "FREQ": d["A1FREQ"], "Z": d["BETA"] / d["SE"], "P": 10.0 ** -d["LOG10P"],
        "N": d["N_EFF"] if "N_EFF" in d else d["N"], "BETA": d["BETA"], "SE": d["SE"],
        "CHR_hg38": d["CHROM"], "POS_hg38": d["GENPOS"]})
    return out, "BETA/SE (log-OR)"


def clean(d, log):
    n0 = len(d)
    log(f"Rows read: {n0:,}")
    d["CHR"] = d["CHR"].astype(str).str.replace("chr", "", regex=False)
    auto = d["CHR"].isin([str(c) for c in range(1, 23)])
    log(f"  not chr 1-22 or no hg19 chromosome: {(~auto).sum():,} removed")
    d = d[auto].copy()
    for c in ("A1", "A2"):
        d[c] = d[c].astype(str).str.upper()
    bad = d[["POS", "Z", "N", "BETA", "SE"]].isna().any(axis=1) | (d["SE"] <= 0) | d["A1"].isin(["NAN", ""]) \
        | d["A2"].isin(["NAN", ""])
    log(f"  missing hg19 position, Z, N, beta/SE or alleles, or SE <= 0: {bad.sum():,} removed")
    d = d[~bad].copy()
    d["CHR"] = d["CHR"].astype(int)
    d["POS"] = d["POS"].astype(np.int64)
    if "POS_hg38" in d:
        same = d["CHR_hg38"].astype(str).str.replace("chr", "", regex=False) == d["CHR"].astype(str)
        d["POS_hg38"] = d["POS_hg38"].where(same).astype("Int64")  # hg38 on another chromosome: not used
        d = d.drop(columns="CHR_hg38")
    else:
        d["POS_hg38"] = pd.array([pd.NA] * len(d), dtype="Int64")
    zero = d["P"] <= 0
    if zero.any():
        log(f"  P = 0 (underflow) set to 1e-300: {zero.sum():,}")
        d.loc[zero, "P"] = 1e-300
    lo, hi = np.minimum(d["A1"], d["A2"]), np.maximum(d["A1"], d["A2"])
    d["_key"] = d["CHR"].astype(str) + ":" + d["POS"].astype(str) + ":" + lo + ":" + hi
    d = d.sort_values(["N", "P"], ascending=[False, True])
    dup = d["_key"].duplicated()
    log(f"  duplicate variants (same hg19 position and alleles): {dup.sum():,} removed")
    d = d[~dup]
    rs = d["RSID"].astype(str)
    d["SNP"] = rs.where(rs.str.match(r"^rs\d+$"), d["CHR"].astype(str) + ":" + d["POS"].astype(str) + ":"
                        + d["A1"] + ":" + d["A2"])
    d["MAF"] = np.minimum(d["FREQ"], 1 - d["FREQ"])
    d = d.sort_values(["CHR", "POS"]).drop(columns=["_key", "ID", "RSID"])
    log(f"Rows kept: {len(d):,} ({d['SNP'].str.startswith('rs').sum():,} with an rsID); "
        f"no frequency: {d['FREQ'].isna().sum():,}")
    return d


def check_controls(d, anc, path, log):
    if not os.path.exists(path):
        return
    ctl = pd.read_csv(path, sep="\t", dtype=str)
    log("\nPositive controls (risk-lowering allele: Z aligned to it should be < 0):")
    log(f"  {'rsid':<11} {'gene':<8} {'in':<4} {'A1':<3} {'A2':<3} {'FREQ':>7} {'Z':>8} {'P':>10} {'N':>9}  check")
    for _, c in ctl.iterrows():
        hit = d[d["SNP"] == c["rsid"]]
        expected = anc in c["ancestries"].split(",")
        if hit.empty:
            log(f"  {c['rsid']:<11} {c['gene']:<8} {'yes' if expected else 'no':<4} absent from the file")
            continue
        r = hit.iloc[0]
        check = ""
        a = c["risk_lowering_allele"]
        if a in (r["A1"], r["A2"]):
            zal = r["Z"] if r["A1"] == a else -r["Z"]
            check = f"Z({a}) = {zal:.2f}: " + ("OK" if zal < 0 else "WRONG SIGN")
        elif a != ".":
            check = f"allele {a} not in the file"
        log(f"  {c['rsid']:<11} {c['gene']:<8} {'yes' if expected else 'no':<4} {r['A1']:<3} {r['A2']:<3} "
            f"{r['FREQ']:>7.4f} {r['Z']:>8.2f} {r['P']:>10.3g} {r['N']:>9.0f}  {check}")


def write(d, out, log, has_nstudies):
    cols = ["SNP", "CHR", "POS", "POS_hg38", "A1", "A2", "FREQ", "MAF", "Z", "P", "N", "BETA", "SE"]
    cols += ["N_STUDIES"] if has_nstudies else []
    d[cols].to_csv(out + ".std.tsv.gz", sep="\t", index=False, na_rep="NA", float_format="%.6g")
    d[["SNP", "CHR", "POS", "A1", "A2", "Z", "N", "MAF"]].rename(columns={"POS": "BP"}).to_csv(
        out + ".polyfun_in.tsv.gz", sep="\t", index=False, na_rep="NA", float_format="%.6g")
    rs = d[d["SNP"].str.startswith("rs")].sort_values(["N", "P"], ascending=[False, True])
    dup = rs["SNP"].duplicated()
    log(f"\nrsID-keyed files: {(~dup).sum():,} rows; rsIDs on several rows (largest N, then smallest P kept): "
        f"{dup.sum():,} rows dropped")
    rs = rs[~dup].sort_values(["CHR", "POS"])
    rs[["SNP", "A1", "A2", "FREQ", "BETA", "SE", "P", "N"]].rename(
        columns={"FREQ": "freq", "BETA": "b", "SE": "se", "P": "p", "N": "n"}).to_csv(
        out + ".ma", sep="\t", index=False, na_rep="NA", float_format="%.6g")
    rs[["SNP", "P", "N"]].to_csv(out + ".magma.tsv", sep="\t", index=False, float_format="%.6g")
    rs[["SNP", "A1", "A2", "Z"]].to_csv(out + ".fusion.sumstats", sep="\t", index=False, float_format="%.6g")
    for s in ("std.tsv.gz", "polyfun_in.tsv.gz", "ma", "magma.tsv", "fusion.sumstats"):
        log(f"  wrote {out}.{s}")


def main():
    a = parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    out = os.path.join(a.out_dir, a.name)
    log = Log(out + ".s01.log")
    cols = set(pd.read_csv(a.sumstats[0], sep=r"\s+", nrows=0).columns)
    fmt = detect_format(cols) if a.format == "auto" else a.format
    log(f"S1 prepare inputs: {' + '.join(a.sumstats)}\nname {a.name}, ancestry {a.anc}, format {fmt}")
    parts = []
    for f in a.sumstats:
        if fmt == "meta":
            d, scale = read_meta(f, set(pd.read_csv(f, sep="\t", nrows=0).columns))
        elif fmt == "pau2":
            d, scale = read_pau2(f, a.pos_file, log)
        else:
            d, scale = read_regenie(f, set(pd.read_csv(f, sep=r"\s+", nrows=0).columns))
        if len(a.sumstats) > 1:
            log(f"  {os.path.basename(f)}: {len(d):,} rows")
        parts.append(d)
    d = pd.concat(parts, ignore_index=True) if len(parts) > 1 else parts[0]
    del parts
    log(f"effect sizes (BETA/SE, and b/se in .ma): {scale}")
    d = clean(d, log)
    log(f"hg38 positions: {d['POS_hg38'].notna().sum():,} of {len(d):,}")
    zcheck = (d["BETA"] / d["SE"] - d["Z"]).abs()
    log(f"|BETA/SE - Z|: median {zcheck.median():.2g}, max {zcheck.max():.2g} (should be ~0)")
    log(f"N: min {d['N'].min():,.0f}, median {d['N'].median():,.0f}, max {d['N'].max():,.0f}; "
        f"P < 5e-8: {(d['P'] < 5e-8).sum():,}")
    check_controls(d, a.anc, a.controls, log)
    write(d, out, log, "N_STUDIES" in d)


if __name__ == "__main__":
    main()
