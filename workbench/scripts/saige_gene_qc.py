#!/usr/bin/env python3
"""
Calibration checks for SAIGE-GENE+ gene-based output, and its agreement with the REGENIE gene-based run of the same
ancestry and phenotype. Companion of gene_based_qc.py (REGENIE); both must be in the same directory.

Input: a merged all-chromosome SAIGE-GENE+ file, e.g.
  saige_gene_AUD_bt_2026-09-08_10-28_eur_Ancestry_3SD_2026-10-28_annov2_all.txt.gz
(Region Group max_MAF Pvalue Pvalue_Burden Pvalue_SKAT BETA_Burden SE_Burden MAC MAC_case MAC_control Number_rare
Number_ultra_rare; Pvalue = SKAT-O; one 'Cauchy' row per gene combines all masks and MAF cut-offs).

Optional --regenie: the merged REGENIE file for the same ancestry and phenotype. It gives gene positions
for the Manhattan plot and is compared row by row (gene x mask x bin x test). The two programs differ by design:
SAIGE-GENE+ weights variants by Beta(MAF; 1, 25) in all tests (REGENIE burden is an unweighted carrier mask) and
collapses variants with MAC <= 10; REGENIE joint tests exist only for the 0.01 bin. Compare P values and the burden
sign, not burden effect sizes.

Outputs (<outdir>/<file stem>_*):
  _lambda.tsv        lambda at the 0.5 / 0.1 / 0.01 / 0.001 quantiles of P, per test x mask x max MAF
  _top.tsv           rows with P < 1e-4 (allele counts 1-20 written as "<=20", so the file follows the AoU policy)
  _controls.tsv      best P per test and mask at ADH1B, ADH1C, ALDH2 (counts masked as above)
  _qq_<test>.png     QQ plot per test (Burden, SKAT, SKATO), one panel per mask
  _manhattan.png     only with --regenie (SAIGE output has no positions)
  _vs_regenie.tsv    per test x mask x bin: pairs, Pearson and Spearman r of -log10 P, burden sign agreement
  _vs_regenie_top.tsv rows with P < 1e-4 in either program, both P values side by side
  _vs_regenie.png    -log10 P, SAIGE-GENE+ vs REGENIE, burden and SKAT-O

Thresholds: burden P < 6.7e-7, SKAT-O / SKAT / Cauchy P < 2.5e-7; >= 5 case alleles.

Usage:
  python saige_gene_qc.py --in <merged saige>.txt.gz --regenie <merged regenie>.regenie.gz --outdir saige_qc
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # companion scripts, also under python -I
from gene_based_qc import (BURDEN_P, CONTROLS, JOINT_P, QUANTILES, add_carriers, lam, manhattan, qq_plots,
                           read_regenie)

SAIGE_TESTS = {"Pvalue_Burden": "ADD", "Pvalue_SKAT": "ADD-SKAT", "Pvalue": "ADD-SKATO"}


def canon_mask(m):
    """One name per mask across REGENIE (Lof, Splice_AI, All), SAIGE (lof, splice_ai, lof:splice_ai:revel)
    and Meta-SAIGE (spliceai, lof_spliceai_revel)."""
    m = str(m).lower().replace("spliceai", "splice_ai")
    if m in ("all", "lof:splice_ai:revel", "lof;splice_ai;revel", "lof_splice_ai_revel"):
        return "all"
    return m


def canon_bin(b):
    try:
        return f"{float(b):g}"
    except (TypeError, ValueError):
        return str(b)


def mask_counts(df, cols, high=20):
    """AoU dissemination policy: no counts of 1-20 in anything that leaves the workspace (written "<=20")."""
    out = df.copy()
    for c in cols:
        if c in out:
            v = pd.to_numeric(out[c], errors="coerce").round()
            out[c] = v.astype("Int64").astype(str).where(~v.between(1, high), f"<={high}")
            out.loc[v.isna(), c] = "NA"
    return out


def read_saige(path):
    """SAIGE-GENE+ region output -> long table with the column names gene_based_qc.py uses
    (gene, mask, bin, TEST, P, BETA, SE, mac, case_ac, ctrl_ac). Cauchy rows: mask 'cauchy', bin 'all'."""
    d = pd.read_csv(path, sep=r"\s+", na_values=["NA", "nan"], low_memory=False)
    d = d[d["Region"] != "Region"]                        # headers repeated by a careless merge
    d["gene"] = d["Region"].astype(str).str.split(".").str[0]
    d["mask"] = d["Group"].map(canon_mask)
    d["bin"] = d["max_MAF"].map(canon_bin)
    d.loc[d["mask"] == "cauchy", "bin"] = "all"
    for c in ["MAC", "MAC_case", "MAC_control", "BETA_Burden", "SE_Burden", "Number_rare", "Number_ultra_rare"]:
        if c in d:
            d[c] = pd.to_numeric(d[c], errors="coerce")
    rows = []
    for col, test in SAIGE_TESTS.items():
        t = d[["gene", "mask", "bin"]].copy()
        t["TEST"] = test
        t["P"] = pd.to_numeric(d[col], errors="coerce")
        t["BETA"] = d["BETA_Burden"] if test == "ADD" else np.nan
        t["SE"] = d["SE_Burden"] if test == "ADD" else np.nan
        t["mac"] = d.get("MAC")
        t["case_ac"] = d.get("MAC_case")
        t["ctrl_ac"] = d.get("MAC_control")
        t["n_rare"] = d.get("Number_rare")
        t["n_ultra_rare"] = d.get("Number_ultra_rare")
        rows.append(t)
    return pd.concat(rows, ignore_index=True)


def regenie_long(path):
    r = read_regenie(path)
    r = r[r["LOG10P"].notna()].copy()
    r["P"] = 10.0 ** (-r["LOG10P"])
    r = add_carriers(r)
    r["mask"] = r["mask"].map(canon_mask)
    r["bin"] = r["bin"].map(canon_bin)
    return r


def compare(s, r, stem):
    """Row-by-row agreement of SAIGE-GENE+ and REGENIE (same gene x mask x bin x test)."""
    key = ["gene", "mask", "bin", "TEST"]
    m = s[key + ["P", "BETA", "case_ac", "ctrl_ac"]].merge(
        r[key + ["P", "BETA", "case_ac", "ctrl_ac"]], on=key, suffixes=("_saige", "_regenie"))
    m = m[(m["P_saige"] > 0) & (m["P_regenie"] > 0)].copy()
    m["lp_saige"], m["lp_regenie"] = -np.log10(m["P_saige"]), -np.log10(m["P_regenie"])
    rows = []
    for (t, mk, b), g in m.groupby(["TEST", "mask", "bin"]):
        if len(g) < 20:
            continue
        both = g[(g["P_saige"] < 0.01) & (g["P_regenie"] < 0.01)]
        rows.append(dict(test=t, mask=mk, bin=b, n=len(g),
                         pearson_r=pearsonr(g["lp_saige"], g["lp_regenie"])[0],
                         spearman_r=spearmanr(g["lp_saige"], g["lp_regenie"])[0],
                         n_both_p01=len(both),
                         sign_agree_both_p01=(np.sign(both["BETA_saige"]) == np.sign(both["BETA_regenie"])).mean()
                         if t == "ADD" and len(both) else np.nan,
                         n_p1e4_saige=int((g["P_saige"] < 1e-4).sum()),
                         n_p1e4_regenie=int((g["P_regenie"] < 1e-4).sum()),
                         n_p1e4_both=int(((g["P_saige"] < 1e-4) & (g["P_regenie"] < 1e-4)).sum())))
    summ = pd.DataFrame(rows)
    summ.to_csv(f"{stem}_vs_regenie.tsv", sep="\t", index=False, float_format="%.3f")
    top = m[(m["P_saige"] < 1e-4) | (m["P_regenie"] < 1e-4)].sort_values("P_saige")
    mask_counts(top, ["case_ac_saige", "ctrl_ac_saige", "case_ac_regenie", "ctrl_ac_regenie"]) \
        .drop(columns=["lp_saige", "lp_regenie"]).to_csv(f"{stem}_vs_regenie_top.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    for ax, t in zip(axes, ["ADD", "ADD-SKATO"]):
        g = m[m["TEST"] == t]
        if g.empty:
            ax.set_title(f"{t}: no shared rows")
            continue
        ax.scatter(g["lp_regenie"], g["lp_saige"], s=2, alpha=0.4, linewidths=0, rasterized=True)
        lim = max(g["lp_regenie"].max(), g["lp_saige"].max()) * 1.05
        ax.plot([0, lim], [0, lim], color="0.4", lw=0.8)
        ax.axhline(-np.log10(BURDEN_P if t == "ADD" else JOINT_P), color="#A64B14", ls="--", lw=0.8)
        ax.axvline(-np.log10(BURDEN_P if t == "ADD" else JOINT_P), color="#A64B14", ls="--", lw=0.8)
        ax.set_xlabel("REGENIE −log10 P")
        ax.set_ylabel("SAIGE-GENE+ −log10 P")
        r_all = pearsonr(g["lp_saige"], g["lp_regenie"])[0] if len(g) > 2 else np.nan
        ax.set_title(f"{'Burden' if t == 'ADD' else 'SKAT-O'}: {len(g):,} gene-mask rows, r = {r_all:.2f}")
    fig.suptitle(os.path.basename(stem))
    fig.tight_layout()
    fig.savefig(f"{stem}_vs_regenie.png", dpi=150)
    plt.close(fig)
    return summ


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inputs", nargs="+", required=True, help="merged SAIGE-GENE+ file(s)")
    ap.add_argument("--regenie", nargs="+", help="merged REGENIE file(s), same order as --in")
    ap.add_argument("--outdir", default="saige_gene_qc")
    ap.add_argument("--gene-map", help="TSV with gene_id and symbol")
    ap.add_argument("--min-case-carriers", type=float, default=5)
    a = ap.parse_args()
    if a.regenie and len(a.regenie) != len(a.inputs):
        ap.error("--regenie needs one file per --in file")
    os.makedirs(a.outdir, exist_ok=True)
    sym = dict(CONTROLS)
    if a.gene_map:
        gm = pd.read_csv(a.gene_map, sep="\t", dtype=str)
        sym.update(dict(zip(gm["gene_id"].str.split(".").str[0], gm["symbol"])))

    for i, path in enumerate(a.inputs):
        stem = os.path.join(a.outdir, os.path.basename(path).replace(".gz", "").replace(".txt", ""))
        d = read_saige(path)
        print(f"\n== {os.path.basename(path)}")
        genes = d.loc[d["mask"] != "cauchy", "gene"].nunique()
        na = d["P"].isna()
        print(f"genes {genes:,}; gene-mask-bin rows {int((d['TEST'] == 'ADD').sum()):,}; "
              f"P missing {int(na.sum()):,} ({d.loc[na, 'TEST'].value_counts().to_dict()})")
        d = d[~na].copy()
        n0 = int((d["P"] == 0).sum())
        if n0:
            print(f"WARNING: {n0} rows with P = 0 (underflow); set to 1e-300 for plotting")
            d.loc[d["P"] == 0, "P"] = 1e-300
        d["symbol"] = d["gene"].map(sym).fillna("")

        masks = d[d["mask"] != "cauchy"]
        rows = [dict(test=t, mask=m, bin=b, n=len(g), **{f"lambda_{q}": lam(g["P"].values, q) for q in QUANTILES})
                for (t, m, b), g in masks.groupby(["TEST", "mask", "bin"])]
        rows += [dict(test=t, mask="cauchy", bin="all", n=len(g), **{f"lambda_{q}": lam(g["P"].values, q)
                 for q in QUANTILES}) for t, g in d[d["mask"] == "cauchy"].groupby("TEST")]
        lt = pd.DataFrame(rows)
        lt.to_csv(f"{stem}_lambda.tsv", sep="\t", index=False, float_format="%.3f")
        print("lambda (median) per mask x bin x test:")
        print(lt.pivot_table(index=["mask", "bin"], columns="test", values="lambda_0.5").round(2).to_string())
        syn = lt[lt["mask"] == "synonymous"]
        print("synonymous (negative control), lambda at 0.5 / 0.01:",
              "; ".join(f"{r.test} {r.bin}: {r['lambda_0.5']:.2f} / {r['lambda_0.01']:.2f}" for _, r in syn.iterrows()))

        d["significant"] = d["P"] < np.where(d["TEST"] == "ADD", BURDEN_P, JOINT_P)
        d["low_carriers"] = d["case_ac"] < a.min_case_carriers
        sig = d[d["significant"] & (d["mask"] != "cauchy")]
        print(f"significant rows: {len(sig)} (burden {int((sig['TEST'] == 'ADD').sum())}, "
              f"SKAT/SKAT-O {int((sig['TEST'] != 'ADD').sum())}); with >= {a.min_case_carriers:g} case alleles: "
              f"{int((~sig['low_carriers']).sum())}; significant synonymous rows: {int((sig['mask'] == 'synonymous').sum())}")
        cauchy_sig = d[d["significant"] & (d["mask"] == "cauchy") & (d["TEST"] == "ADD-SKATO")]
        print(f"genes with Cauchy (SKAT-O over masks) P < {JOINT_P:g}: {len(cauchy_sig)}")

        count_cols = ["mac", "case_ac", "ctrl_ac"]
        keep = ["gene", "symbol", "mask", "bin", "TEST", "P", "BETA", "SE", "mac", "case_ac", "ctrl_ac", "n_rare",
                "n_ultra_rare", "significant", "low_carriers"]
        top = d[d["P"] < 1e-4].sort_values("P")[keep]
        mask_counts(top, count_cols).to_csv(f"{stem}_top.tsv", sep="\t", index=False)
        print(f"rows with P < 1e-4: {len(top)}; best 10:")
        print(mask_counts(top, count_cols)[["symbol", "gene", "mask", "bin", "TEST", "P", "case_ac", "ctrl_ac"]]
              .head(10).to_string(index=False))
        ctl = d[d["gene"].isin(CONTROLS)].sort_values("P").groupby(["gene", "TEST", "mask"], as_index=False).first()
        mask_counts(ctl[[c for c in keep if c in ctl]], count_cols).to_csv(f"{stem}_controls.tsv", sep="\t", index=False)

        qq_plots(masks, stem)
        if a.regenie:
            r = regenie_long(a.regenie[i])
            pos = r.groupby("gene")[["CHROM", "GENPOS"]].first()
            dm = masks.join(pos, on="gene", how="inner")
            if len(dm):
                manhattan(dm, stem, sym)
            summ = compare(d[d["mask"] != "cauchy"], r, stem)
            print("SAIGE-GENE+ vs REGENIE (Pearson r of -log10 P), per test x mask x bin:")
            if len(summ):
                print(summ.pivot_table(index=["mask", "bin"], columns="test", values="pearson_r").round(2).to_string())
                b = summ[summ["test"] == "ADD"]
                print(f"burden sign agreement where both P < 0.01: "
                      f"{np.nansum(b['sign_agree_both_p01'] * b['n_both_p01']) / max(b['n_both_p01'].sum(), 1):.2f} "
                      f"over {int(b['n_both_p01'].sum())} rows")
        print(f"written: {stem}_*")


if __name__ == "__main__":
    main()
