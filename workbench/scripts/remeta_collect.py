#!/usr/bin/env python3
"""
Merge, check and compare REMETA gene-based meta-analysis output (`remeta gene`, HTP format), one phenotype per call.
Needs gene_based_qc.py and saige_gene_qc.py in the same directory.

REMETA writes one file per chromosome (<prefix>.gene.remeta.gz): Name = <gene>.<mask>.<bin> (bin = 0.0001 / 0.001 /
0.01 / singleton), Model = REMETA-BURDEN-META (every bin), REMETA-SKAT-META, REMETA-SKATO-ACAT-META, REMETA-ACATV-META
(top bin only, as in REGENIE), Effect = odds ratio, Cases/Controls_{Ref,Het,Alt} = estimated mask genotype counts,
Info = BETA;SE;Direction;LOG10P;NVAR;MAX_MAC;...  Tests are renamed to REGENIE's (ADD, ADD-SKAT, ADD-SKATO, ADD-ACATV)
so the same QC, thresholds and comparisons apply.

Checks: chromosomes present, rows and genes, missing P, lambda per test x mask x bin (synonymous = null), significant
rows (burden 6.7e-7, joint 2.5e-7, >= 5 case alleles), gene-level Cauchy over functional masks, and agreement with
  --compare LABEL=FILE   a merged REGENIE gene-based file, e.g. the run of all participants pooled.

Outputs (<out>_*): _all.tsv.gz (merged; raw counts, keep on the workspace), _cauchy.tsv.gz, _lambda.tsv, _top.tsv
(P < 1e-4; counts 1-20 as "<=20"), _qq_<test>.png, _manhattan.png (with --positions), _vs_<LABEL>.tsv/.png.

Usage:
  python remeta_collect.py --in 'remeta/remeta_AUD_*_chr*.gene.remeta.gz' --out gene_meta/remeta_AUD \
      --positions <any merged regenie file> --compare REGENIE_trans=<trans>.regenie.gz
"""
import argparse
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # companion scripts, also under python -I
from gene_based_meta import cauchy  # noqa: E402
from gene_based_qc import BURDEN_P, CONTROLS, JOINT_P, QUANTILES, lam, manhattan, qq_plots  # noqa: E402
from saige_gene_qc import canon_bin, canon_mask, mask_counts, regenie_long  # noqa: E402

MODELS = {"REMETA-BURDEN-META": "ADD", "REMETA-SKAT-META": "ADD-SKAT", "REMETA-SKATO-ACAT-META": "ADD-SKATO",
          "REMETA-ACATV-META": "ADD-ACATV"}


def info_field(info, key):
    out = info.str.extract(rf"(?:^|;){key}=([^;]*)")[0]
    return pd.to_numeric(out, errors="coerce") if key != "Direction" else out


def read_remeta(paths):
    parts = []
    for p in paths:
        d = pd.read_csv(p, sep="\t", na_values=["NA"], low_memory=False)
        parts.append(d[d["Model"].isin(MODELS)])
    d = pd.concat(parts, ignore_index=True)
    # Name = gene.mask.bin, the bin itself may contain a dot (0.0001): split gene first, then mask, then the rest
    sp = d["Name"].str.split(".", n=2, expand=True)
    d["gene"], d["mask"], d["bin"] = sp[0], sp[1].map(canon_mask), sp[2].map(canon_bin)
    d["TEST"] = d["Model"].map(MODELS)
    lp = info_field(d["Info"], "LOG10P")
    d["P"] = np.where(lp.notna(), 10.0 ** (-lp), pd.to_numeric(d["Pval"], errors="coerce"))
    d["BETA"] = info_field(d["Info"], "BETA")
    d["SE"] = info_field(d["Info"], "SE")
    d["direction"] = info_field(d["Info"], "Direction")
    d["n_var"] = info_field(d["Info"], "NVAR")
    for c in ["Cases_Het", "Cases_Alt", "Controls_Het", "Controls_Alt"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["case_ac"] = d["Cases_Het"] + 2 * d["Cases_Alt"]
    d["ctrl_ac"] = d["Controls_Het"] + 2 * d["Controls_Alt"]
    # joint-test rows carry no counts: take them from the burden row of the same gene x mask x bin
    car = d[d["TEST"] == "ADD"][["gene", "mask", "bin", "case_ac", "ctrl_ac"]].drop_duplicates(["gene", "mask", "bin"])
    d = d.drop(columns=["case_ac", "ctrl_ac"]).merge(car, on=["gene", "mask", "bin"], how="left")
    d["CHROM"] = d["Chr"].astype(str).str.replace("chr", "")
    d["GENPOS"] = pd.to_numeric(d["Pos"], errors="coerce")
    keep = ["CHROM", "GENPOS", "gene", "mask", "bin", "TEST", "P", "BETA", "SE", "direction", "n_var", "case_ac",
            "ctrl_ac", "Cohort"]
    return d[keep]


def compare(d, label, path, stem):
    o = regenie_long(path)[["gene", "mask", "bin", "TEST", "P", "BETA"]]
    x = d.merge(o, on=["gene", "mask", "bin", "TEST"], suffixes=("", "_other"))
    x = x[(x["P"] > 0) & (x["P_other"] > 0)]
    x["lp"], x["lp_other"] = -np.log10(x["P"]), -np.log10(x["P_other"])
    rows = []
    for (t, mk, b), g in x.groupby(["TEST", "mask", "bin"]):
        if len(g) > 20:
            both = g[(g["P"] < 0.01) & (g["P_other"] < 0.01)]
            rows.append(dict(test=t, mask=mk, bin=b, n=len(g), pearson_r=pearsonr(g["lp"], g["lp_other"])[0],
                             spearman_r=spearmanr(g["lp"], g["lp_other"])[0],
                             median_abs_diff_log10p=np.median(np.abs(g["lp"] - g["lp_other"])),
                             sign_agree_both_p01=(np.sign(both["BETA"]) == np.sign(both["BETA_other"])).mean()
                             if t == "ADD" and len(both) else np.nan,
                             n_p1e4=int((g["P"] < 1e-4).sum()), n_p1e4_other=int((g["P_other"] < 1e-4).sum())))
    out = pd.DataFrame(rows)
    out.to_csv(f"{stem}_vs_{label}.tsv", sep="\t", index=False, float_format="%.3f")
    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    for ax, t in zip(axes, ["ADD", "ADD-SKATO"]):
        g = x[(x["TEST"] == t) & (x["mask"] != "synonymous")]
        if g.empty:
            ax.set_title(f"{t}: no shared rows")
            continue
        ax.scatter(g["lp_other"], g["lp"], s=2, alpha=0.4, linewidths=0, rasterized=True)
        lim = max(g["lp"].max(), g["lp_other"].max(), 1) * 1.05
        ax.plot([0, lim], [0, lim], color="0.4", lw=0.8)
        ax.set_xlabel(f"{label} −log10 P")
        ax.set_ylabel("REMETA −log10 P")
        ax.set_title(f"{'Burden' if t == 'ADD' else 'SKAT-O'}: {len(g):,} rows, r = {pearsonr(g['lp'], g['lp_other'])[0]:.2f}")
    fig.tight_layout()
    fig.savefig(f"{stem}_vs_{label}.png", dpi=150)
    plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inputs", nargs="+", required=True, help="per-chromosome files or glob patterns")
    ap.add_argument("--out", required=True)
    ap.add_argument("--positions", help="merged REGENIE file for gene positions (default: REMETA's own Pos)")
    ap.add_argument("--compare", nargs="*", default=[], help="LABEL=FILE (merged REGENIE gene-based file)")
    ap.add_argument("--gene-map", help="TSV with gene_id and symbol")
    ap.add_argument("--min-case-carriers", type=float, default=5)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    sym = dict(CONTROLS)
    if a.gene_map:
        gm = pd.read_csv(a.gene_map, sep="\t", dtype=str)
        sym.update(dict(zip(gm["gene_id"].str.split(".").str[0], gm["symbol"])))

    paths = sorted({p for pat in a.inputs for p in (glob.glob(pat) or [pat])})
    d = read_remeta(paths)
    chroms = sorted(d["CHROM"].unique(), key=lambda c: int(c) if c.isdigit() else 99)
    print(f"{len(paths)} files; chromosomes: {', '.join(chroms)}; cohorts: {', '.join(sorted(d['Cohort'].unique()))}")
    missing = [str(c) for c in range(1, 23) if str(c) not in chroms]
    if missing:
        print(f"WARNING: no output for chromosome(s) {', '.join(missing)}")
    dup = d.duplicated(["gene", "mask", "bin", "TEST"]).sum()
    if dup:
        print(f"WARNING: {dup} duplicated gene x mask x bin x test rows (chromosome run twice?); keeping the first")
        d = d.drop_duplicates(["gene", "mask", "bin", "TEST"])
    print(f"rows {len(d):,}; genes {d['gene'].nunique():,}; P missing {int(d['P'].isna().sum()):,} "
          f"({d.loc[d['P'].isna(), 'TEST'].value_counts().to_dict()})")
    d = d[d["P"].notna()].copy()
    d["P"] = d["P"].clip(lower=1e-300)
    d["symbol"] = d["gene"].map(sym).fillna("")
    d.to_csv(f"{a.out}_all.tsv.gz", sep="\t", index=False, float_format="%.6g")

    func = d[(d["mask"] != "synonymous")]
    cg = func.groupby("gene")["P"].apply(lambda p: cauchy(p.values, np.ones(len(p)))).rename("P").reset_index()
    best = func.sort_values("P").drop_duplicates("gene").set_index("gene")[["mask", "bin", "TEST", "P"]]
    cg = cg.join(best.add_suffix("_best"), on="gene")
    cg["symbol"] = cg["gene"].map(sym).fillna("")
    cg.to_csv(f"{a.out}_cauchy.tsv.gz", sep="\t", index=False, float_format="%.6g")

    lt = pd.DataFrame([dict(test=t, mask=m, bin=b, n=len(g), **{f"lambda_{q}": lam(g["P"].values, q) for q in QUANTILES})
                       for (t, m, b), g in d.groupby(["TEST", "mask", "bin"])])
    lt.to_csv(f"{a.out}_lambda.tsv", sep="\t", index=False, float_format="%.3f")
    syn = lt[lt["mask"] == "synonymous"]
    print("synonymous (negative control), lambda at 0.5 / 0.01:",
          "; ".join(f"{r.test} {r.bin}: {r['lambda_0.5']:.2f} / {r['lambda_0.01']:.2f}" for _, r in syn.iterrows()))

    d["significant"] = d["P"] < np.where(d["TEST"] == "ADD", BURDEN_P, JOINT_P)
    d["low_carriers"] = d["case_ac"] < a.min_case_carriers
    sig = d[d["significant"]]
    print(f"significant rows: {len(sig)} (burden {int((sig['TEST'] == 'ADD').sum())}, joint {int((sig['TEST'] != 'ADD').sum())}); "
          f"with >= {a.min_case_carriers:g} case alleles: {int((~sig['low_carriers']).sum())}; "
          f"synonymous: {int((sig['mask'] == 'synonymous').sum())}; genes with Cauchy P < {JOINT_P:g}: {int((cg['P'] < JOINT_P).sum())}")
    cols = ["CHROM", "symbol", "gene", "mask", "bin", "TEST", "P", "BETA", "direction", "n_var", "case_ac", "ctrl_ac",
            "significant", "low_carriers"]
    top = mask_counts(d[d["P"] < 1e-4].sort_values("P")[cols], ["case_ac", "ctrl_ac"])
    top.to_csv(f"{a.out}_top.tsv", sep="\t", index=False)
    print(f"rows with P < 1e-4: {len(top)}; best 15:")
    print(top.head(15).to_string(index=False))

    qq_plots(d, a.out)
    pos = d.groupby("gene")[["CHROM", "GENPOS"]].first()
    if a.positions:
        pp = regenie_long(a.positions).groupby("gene")[["CHROM", "GENPOS"]].first()
        pp["CHROM"] = pp["CHROM"].astype(str)  # int in REGENIE, str here: mixed -> float "1.0" dropped all but 551 genes
        pos = pp.combine_first(pos)
    manhattan(d.drop(columns=["CHROM", "GENPOS"]).join(pos, on="gene", how="inner"), a.out, sym)
    for item in a.compare:
        label, path = item.split("=", 1)
        out = compare(d, label, path, a.out)
        print(f"REMETA vs {label}: Pearson r of -log10 P per test x mask x bin")
        if len(out):
            print(out.pivot_table(index=["mask", "bin"], columns="test", values="pearson_r").round(2).to_string())
    print(f"written: {a.out}_*")


if __name__ == "__main__":
    main()
