#!/usr/bin/env python3
"""
Calibration checks and plots for REGENIE gene-based output (burden + joint tests), one merged file per run.

Input: a merged all-chromosome file of the REGENIE gene-based run, e.g.
  gene_based_AUD_AUD_inout_bt_2026-10-28_eas_Ancestry_3SD_allchr_allbyallQC_firth_annov2_AUD.regenie.gz
(##MASKS line, then CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ [A1FREQ_CASES A1FREQ_CONTROLS] N [N_CASES N_CONTROLS]
TEST BETA SE CHISQ LOG10P EXTRA). ID = <gene>.<mask>.<bin>; TEST = ADD (burden) or ADD-SKAT/SKATO/ACATV/ACATO.

Outputs (<outdir>/<file stem>_*):
  _lambda.tsv     lambda at the 0.5 / 0.1 / 0.01 / 0.001 quantiles of P, per test x mask x AAF bin; for the burden test
                  also per cumulative-MAC stratum (< 10, 10-99, >= 100 mask alleles)
  _top.tsv        every row with P < 1e-4, with case/control mask allele counts (~ carriers for rare masks) and flags
  _controls.tsv   best P per test and mask at ADH1B, ADH1C, ALDH2 (their known variants are common, so rare-variant
                  masks need not show them; a sanity look-up, not a positive control in the strict sense)
  _qq_<test>.png  QQ plot per test, one panel per mask, one colour per AAF bin, 95 % band
  _manhattan.png  gene-level minimum P (burden; joint tests), thresholds burden 6.7e-7, joint 2.5e-7 (All by All)
Thresholds follow Genebass (Karczewski et al. 2022).

Usage:
  python gene_based_qc.py --in <merged>.regenie.gz [more files] --outdir gene_based_qc [--gene-map genes.tsv]
--gene-map: optional TSV with columns gene_id and symbol (Ensembl IDs without version), used for labels.
"""
import argparse
import gzip
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist, chi2

BURDEN_P, JOINT_P = 6.7e-7, 2.5e-7
CONTROLS = {"ENSG00000196616": "ADH1B", "ENSG00000248144": "ADH1C", "ENSG00000111275": "ALDH2"}
QUANTILES = [0.5, 0.1, 0.01, 0.001]


def read_regenie(path):
    op = gzip.open if path.endswith(".gz") else open
    skip = 0
    with op(path, "rt") as f:
        for line in f:
            if not line.startswith("##"):
                break
            skip += 1
    d = pd.read_csv(path, sep=" ", skiprows=skip, na_values="NA", low_memory=False)
    d["gene"] = d["ID"].str.split(".", n=1).str[0]
    mb = d["ALLELE1"].str.split(".", n=1, expand=True)
    d["mask"], d["bin"] = mb[0], mb[1]
    return d


def add_carriers(d):
    """Mask allele counts from the burden rows, copied to the joint-test rows of the same gene x mask x bin."""
    add = d[d["TEST"] == "ADD"].copy()
    add["mac"] = add["A1FREQ"] * 2 * add["N"]
    cols = ["gene", "mask", "bin", "mac"]
    if "A1FREQ_CASES" in add:
        add["case_ac"] = add["A1FREQ_CASES"] * 2 * add["N_CASES"]
        add["ctrl_ac"] = add["A1FREQ_CONTROLS"] * 2 * add["N_CONTROLS"]
        cols += ["case_ac", "ctrl_ac"]
    add = add[cols].drop_duplicates(["gene", "mask", "bin"])
    return d.merge(add, on=["gene", "mask", "bin"], how="left")


def lam(p, q):
    p = p[np.isfinite(p)]
    if len(p) < 10 / q:
        return np.nan
    return chi2.isf(np.quantile(p, q), 1) / chi2.isf(q, 1)


def lambda_table(d):
    rows = []
    for (t, m, b), g in d.groupby(["TEST", "mask", "bin"]):
        rows.append(dict(test=t, mask=m, bin=b, stratum="all", n=len(g),
                         **{f"lambda_{q}": lam(g["P"].values, q) for q in QUANTILES}))
    add = d[d["TEST"] == "ADD"]
    strata = pd.cut(add["mac"], [-np.inf, 10, 100, np.inf], right=False, labels=["MAC<10", "MAC10-99", "MAC>=100"])
    for (m, s), g in add.groupby([add["mask"], strata], observed=True):
        rows.append(dict(test="ADD", mask=m, bin="all bins", stratum=str(s), n=len(g),
                         **{f"lambda_{q}": lam(g["P"].values, q) for q in QUANTILES}))
    return pd.DataFrame(rows)


def qq_plots(d, stem):
    masks = sorted(d["mask"].unique())
    for t in sorted(d["TEST"].unique()):
        dt = d[d["TEST"] == t]
        ncol = 4
        nrow = int(np.ceil(len(masks) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 4 * nrow), squeeze=False)
        for ax, m in zip(axes.flat, masks):
            dm = dt[dt["mask"] == m]
            nmax = 0
            for b, g in dm.groupby("bin"):
                p = np.sort(g["P"].values)
                n = len(p)
                if n == 0:
                    continue
                nmax = max(nmax, n)
                e = -np.log10((np.arange(1, n + 1) - 0.5) / n)
                ax.scatter(e, -np.log10(p), s=1.5, alpha=0.7, linewidths=0, label=f"{b} (λ {lam(p, 0.5):.2f})",
                           rasterized=True)
            if nmax:
                i = np.arange(1, nmax + 1)
                ax.fill_between(-np.log10((i - 0.5) / nmax), -np.log10(beta_dist.ppf(0.975, i, nmax - i + 1)),
                                -np.log10(beta_dist.ppf(0.025, i, nmax - i + 1)), color="0.85", zorder=0)
                lim = -np.log10(0.5 / nmax)
                ax.plot([0, lim], [0, lim], color="0.4", lw=0.8)
            ax.set_title(m)
            ax.set_xlabel("expected −log10 P")
            ax.set_ylabel("observed −log10 P")
            ax.legend(fontsize=7, title="max AAF", title_fontsize=7, markerscale=4)
        for ax in list(axes.flat)[len(masks):]:
            ax.axis("off")
        fig.suptitle(f"{os.path.basename(stem)} · {t}")
        fig.tight_layout()
        fig.savefig(f"{stem}_qq_{t}.png", dpi=150)
        plt.close(fig)


MANHATTAN_COLORS = ("#4b9dba", "#f19b57")  # odd / even chromosomes, as analysis/08_figures/manhattan_plots.R and notebooks/08.Plotting.ipynb


def manhattan(d, stem, sym):
    chroms = [str(c) for c in range(1, 23)]
    d = d[d["CHROM"].astype(str).isin(chroms)].copy()
    d["CHROM"] = d["CHROM"].astype(int)
    offs, x0 = {}, 0
    for c in range(1, 23):
        offs[c] = x0
        x0 += d.loc[d["CHROM"] == c, "GENPOS"].max() if (d["CHROM"] == c).any() else 0
    fig, axes = plt.subplots(2, 1, figsize=(16, 8), sharex=True)
    for ax, (name, sel, thr) in zip(axes, [("Burden (min P over masks and bins)", d["TEST"] == "ADD", BURDEN_P),
                                          ("Joint tests (min P over SKAT, SKAT-O, ACAT-V, ACAT-O)", d["TEST"] != "ADD", JOINT_P)]):
        g = d[sel].sort_values("P").drop_duplicates("gene")
        if g.empty:
            ax.set_title(f"{name}: no rows")
            continue
        g["x"] = g["GENPOS"] + g["CHROM"].map(offs)
        ax.scatter(g["x"], -np.log10(g["P"]), c=np.where(g["CHROM"] % 2, *MANHATTAN_COLORS), s=6, rasterized=True)
        ax.axhline(-np.log10(thr), color="#A64B14", ls="--", lw=1)
        for _, r in g.head(8).iterrows():
            ax.annotate(sym.get(r["gene"], r["gene"]), (r["x"], -np.log10(r["P"])), fontsize=7,
                        xytext=(3, 3), textcoords="offset points")
        ax.set_title(f"{name}: {len(g):,} genes; dashed line P = {thr:g}")
        ax.set_ylabel("−log10 P")
    axes[1].set_xticks([offs[c] + d.loc[d["CHROM"] == c, "GENPOS"].max() / 2 for c in range(1, 23) if (d["CHROM"] == c).any()])
    axes[1].set_xticklabels([str(c) for c in range(1, 23) if (d["CHROM"] == c).any()], fontsize=8)
    fig.suptitle(os.path.basename(stem))
    fig.tight_layout()
    fig.savefig(f"{stem}_manhattan.png", dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inputs", nargs="+", required=True)
    ap.add_argument("--outdir", default="gene_based_qc")
    ap.add_argument("--gene-map", help="TSV with gene_id and symbol")
    ap.add_argument("--min-case-carriers", type=float, default=5)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    sym = dict(CONTROLS)
    if a.gene_map:
        gm = pd.read_csv(a.gene_map, sep="\t", dtype=str)
        sym.update(dict(zip(gm["gene_id"].str.split(".").str[0], gm["symbol"])))

    for path in a.inputs:
        stem = os.path.join(a.outdir, os.path.basename(path).replace(".gz", "").replace(".regenie", ""))
        d = read_regenie(path)
        n_all = len(d)
        na = d["LOG10P"].isna()
        print(f"\n== {os.path.basename(path)}")
        print(f"rows {n_all:,}; genes {d['gene'].nunique():,}; LOG10P missing {na.sum():,} "
              f"({d.loc[na, 'TEST'].value_counts().to_dict()})")
        d = d[~na].copy()
        d["P"] = 10.0 ** (-d["LOG10P"])
        d = add_carriers(d)
        d["symbol"] = d["gene"].map(sym).fillna("")

        lt = lambda_table(d)
        lt.to_csv(f"{stem}_lambda.tsv", sep="\t", index=False, float_format="%.3f")
        # The median sits where REGENIE reports the uncorrected score test (P >= --pThresh gets no Firth/SPA), so
        # judge calibration on the tail (lambda at the 0.01 / 0.001 quantiles), which is in the corrected range.
        for q, label in [("0.5", "median"), ("0.01", "0.01 quantile, Firth-corrected range")]:
            show = lt[lt["stratum"] == "all"].pivot_table(index=["mask", "bin"], columns="test", values=f"lambda_{q}")
            print(f"lambda ({label}) per mask x bin x test:")
            print(show.round(2).to_string())
        syn = lt[(lt["mask"].str.lower() == "synonymous") & (lt["stratum"] == "all")]
        print("synonymous (negative control), lambda at 0.5 / 0.01:",
              "; ".join(f"{r.test} {r.bin}: {r['lambda_0.5']:.2f} / {r['lambda_0.01']:.2f}" for _, r in syn.iterrows()))

        thr = np.where(d["TEST"] == "ADD", BURDEN_P, JOINT_P)
        d["significant"] = d["P"] < thr
        d["low_carriers"] = d["case_ac"] < a.min_case_carriers if "case_ac" in d else False
        sig = d[d["significant"]]
        print(f"significant rows: {len(sig)} (burden {int((sig['TEST'] == 'ADD').sum())}, joint {int((sig['TEST'] != 'ADD').sum())}); "
              f"with >= {a.min_case_carriers:g} case alleles: {int((~sig['low_carriers']).sum())}")

        top = d[d["P"] < 1e-4].sort_values("P")
        keep = ["CHROM", "GENPOS", "gene", "symbol", "mask", "bin", "TEST", "P", "BETA", "SE", "mac",
                "case_ac", "ctrl_ac", "N_CASES", "N_CONTROLS", "significant", "low_carriers"]
        top[[c for c in keep if c in top]].to_csv(f"{stem}_top.tsv", sep="\t", index=False)
        print(f"rows with P < 1e-4: {len(top)}; best 10:")
        print(top[[c for c in ["symbol", "gene", "mask", "bin", "TEST", "P", "BETA", "case_ac", "ctrl_ac"] if c in top]]
              .head(10).to_string(index=False))

        ctl = (d[d["gene"].isin(CONTROLS)].sort_values("P").groupby(["gene", "TEST", "mask"], as_index=False).first())
        ctl[[c for c in ["symbol", "gene", "TEST", "mask", "bin", "P", "BETA", "case_ac", "ctrl_ac"] if c in ctl]] \
            .to_csv(f"{stem}_controls.tsv", sep="\t", index=False)

        qq_plots(d, stem)
        manhattan(d, stem, sym)
        print(f"written: {stem}_*.tsv, _qq_*.png, _manhattan.png")


if __name__ == "__main__":
    main()
