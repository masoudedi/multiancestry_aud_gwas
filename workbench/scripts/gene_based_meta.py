#!/usr/bin/env python3
"""
Cross-ancestry meta-analysis of gene-level results (REGENIE or SAIGE-GENE+), one phenotype per call.
Needs gene_based_qc.py and saige_gene_qc.py in the same directory.

What can be meta-analysed from gene-level files:
* Burden: fixed-effect inverse-variance meta of the per-ancestry burden log-OR (BETA, SE), per gene x mask x bin.
  REGENIE: Firth BETA/SE (--firth --approx --firth-se). SAIGE-GENE+: BETA_Burden/SE_Burden (weighted burden score).
  Cochran's Q, I2 and the direction per ancestry are reported.
* SKAT, SKAT-O, ACAT-V, ACAT-O: no effect size, so no proper meta from gene-level files. They are combined here with
  the Cauchy (ACAT) combination of the per-ancestry P values, weights proportional to sqrt(N_eff). This is a valid test
  (ancestries are disjoint samples) but not a joint-test meta-analysis; that is Meta-SAIGE or REMETA.
* Ancestries without a row for a gene x mask x bin (no carriers, or test failed) are left out of that row.

Inputs: --in LABEL=FILE ... (merged all-chromosome files; label order = order of the direction string).
Optional --pooled FILE: the REGENIE trans-ancestry (pooled) run, compared with the meta as a consistency check.

Outputs (<out>_*; full tables contain allele counts < 20 and stay on the workspace):
  _burden_ivw.tsv.gz  gene mask bin k direction BETA SE Z P Q_P I2 case_ac ctrl_ac + per-ancestry BETA/SE/P
  _joint_cct.tsv.gz   gene mask bin TEST k P_cauchy P_min_anc + per-ancestry P
  _lambda.tsv         lambda (0.5 / 0.1 / 0.01 / 0.001 quantiles) per test x mask x bin
  _top.tsv            rows with P < 1e-4 (allele counts 1-20 written as "<=20")
  _qq_<test>.png, _manhattan.png
  _vs_pooled.tsv/.png only with --pooled: r of signed Z (burden) and of -log10 P (joint tests), meta vs pooled
Thresholds: burden 6.7e-7, joint 2.5e-7; >= 5 case alleles summed over ancestries.

Usage:
  python gene_based_meta.py --format regenie --in EUR=eur.regenie.gz AFR=afr.regenie.gz AMR=... EAS=... \
      --pooled trans.regenie.gz --out gene_meta/regenie_AUD
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2, pearsonr


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # companion scripts, also under python -I
from gene_based_qc import BURDEN_P, CONTROLS, JOINT_P, QUANTILES, lam, manhattan, qq_plots
from saige_gene_qc import mask_counts, read_saige, regenie_long

KEY = ["gene", "mask", "bin"]


def cauchy(p, w):
    """Cauchy combination (Liu & Xie 2020) of P values p with weights w (normalised to sum 1); NaN entries dropped."""
    ok = np.isfinite(p) & np.isfinite(w) & (w > 0)
    p, w = np.clip(p[ok], 1e-300, 1 - 1e-15), w[ok]
    if len(p) == 0:
        return np.nan
    if len(p) == 1:
        return p[0]
    w = w / w.sum()
    small = p < 1e-15
    t = np.sum(w[~small] * np.tan((0.5 - p[~small]) * np.pi)) + np.sum(w[small] / p[small] / np.pi)
    return 1 / t / np.pi if t > 1e15 else 0.5 - np.arctan(t) / np.pi


def load(fmt, path):
    if fmt == "regenie":
        d = regenie_long(path)
        neff = 4 / (1 / d["N_CASES"].iloc[0] + 1 / d["N_CONTROLS"].iloc[0]) if "N_CASES" in d else d["N"].iloc[0]
        pos = d.groupby("gene")[["CHROM", "GENPOS"]].first()
        keep = KEY + ["TEST", "P", "BETA", "SE", "case_ac", "ctrl_ac"]
        return d[[c for c in keep if c in d]], neff, pos
    d = read_saige(path)
    d = d[(d["mask"] != "cauchy") & d["P"].notna()]
    return d[KEY + ["TEST", "P", "BETA", "SE", "case_ac", "ctrl_ac"]], np.nan, None


def burden_ivw(per, labels):
    """per: {label: burden rows}. Fixed-effect IVW per gene x mask x bin."""
    wide = None
    for lab in labels:
        b = per[lab]
        b = b[(b["TEST"] == "ADD") & np.isfinite(b["BETA"]) & np.isfinite(b["SE"]) & (b["SE"] > 0)]
        b = b[KEY + ["BETA", "SE", "P", "case_ac", "ctrl_ac"]].rename(
            columns={c: f"{c}_{lab}" for c in ["BETA", "SE", "P", "case_ac", "ctrl_ac"]})
        wide = b if wide is None else wide.merge(b, on=KEY, how="outer")
    B = np.column_stack([wide[f"BETA_{l}"].values for l in labels])
    S = np.column_stack([wide[f"SE_{l}"].values for l in labels])
    W = 1 / S ** 2
    W[~np.isfinite(W)] = 0
    Bz = np.where(W > 0, B, 0)
    sw = W.sum(1)
    beta = (W * Bz).sum(1) / sw
    se = 1 / np.sqrt(sw)
    z = beta / se
    q = (W * (Bz - beta[:, None]) ** 2).sum(1)
    k = (W > 0).sum(1)
    wide["k"] = k
    wide["direction"] = ["".join("?" if w == 0 else ("+" if b > 0 else "-") for b, w in zip(br, wr))
                         for br, wr in zip(B, W)]
    wide["BETA"], wide["SE"], wide["Z"] = beta, se, z
    wide["P"] = chi2.sf(z ** 2, 1)
    wide["Q_P"] = np.where(k > 1, chi2.sf(q, np.maximum(k - 1, 1)), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        wide["I2"] = np.where((k > 1) & (q > 0), np.clip((q - (k - 1)) / q, 0, 1), np.nan)
    for c in ["case_ac", "ctrl_ac"]:
        wide[c] = np.nansum(np.column_stack([wide[f"{c}_{l}"].values for l in labels]), 1)
    wide["TEST"] = "ADD"
    first = KEY + ["TEST", "k", "direction", "BETA", "SE", "Z", "P", "Q_P", "I2", "case_ac", "ctrl_ac"]
    return wide[first + [c for c in wide.columns if c not in first]]


def joint_cct(per, labels, neff):
    wide = None
    for lab in labels:
        j = per[lab]
        j = j[j["TEST"] != "ADD"][KEY + ["TEST", "P"]].rename(columns={"P": f"P_{lab}"})
        wide = j if wide is None else wide.merge(j, on=KEY + ["TEST"], how="outer")
    P = np.column_stack([wide[f"P_{l}"].values for l in labels])
    w = np.sqrt(np.array([neff[l] for l in labels], dtype=float))
    if not np.all(np.isfinite(w)):
        w = np.ones(len(labels))
    wide["k"] = np.isfinite(P).sum(1)
    wide["P"] = [cauchy(row, w) for row in P]
    wide["P_min_anc"] = np.nanmin(np.where(np.isfinite(P), P, np.nan), 1)
    # carriers from the burden rows of the same gene x mask x bin (summed over ancestries)
    car = []
    for lab in labels:
        b = per[lab]
        car.append(b[b["TEST"] == "ADD"][KEY + ["case_ac", "ctrl_ac"]].drop_duplicates(KEY))
    car = pd.concat(car).groupby(KEY, as_index=False)[["case_ac", "ctrl_ac"]].sum(min_count=1)
    wide = wide.merge(car, on=KEY, how="left")
    first = KEY + ["TEST", "k", "P", "P_min_anc", "case_ac", "ctrl_ac"]
    return wide[first + [c for c in wide.columns if c not in first]]


def vs_pooled(meta, pooled_path, stem):
    p = regenie_long(pooled_path)
    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    b = meta[meta["TEST"] == "ADD"].merge(p[p["TEST"] == "ADD"][KEY + ["BETA", "SE", "P"]], on=KEY,
                                          suffixes=("", "_pooled"))
    b = b[np.isfinite(b["SE_pooled"]) & (b["SE_pooled"] > 0)]
    b["Z_pooled"] = b["BETA_pooled"] / b["SE_pooled"]
    for (mk, bn), g in b.groupby(["mask", "bin"]):
        if len(g) > 20:
            rows.append(dict(test="ADD", mask=mk, bin=bn, n=len(g), measure="signed Z",
                             r=pearsonr(g["Z"], g["Z_pooled"])[0]))
    axes[0].scatter(b["Z_pooled"], b["Z"], s=2, alpha=0.4, linewidths=0, rasterized=True)
    axes[0].set_xlabel("pooled (trans) burden Z")
    axes[0].set_ylabel("IVW meta burden Z")
    axes[0].set_title(f"Burden: {len(b):,} rows")
    j = meta[meta["TEST"] != "ADD"].merge(p[p["TEST"] != "ADD"][KEY + ["TEST", "P"]], on=KEY + ["TEST"],
                                          suffixes=("", "_pooled"))
    j = j[(j["P"] > 0) & (j["P_pooled"] > 0)]
    for (t, mk, bn), g in j.groupby(["TEST", "mask", "bin"]):
        if len(g) > 20:
            rows.append(dict(test=t, mask=mk, bin=bn, n=len(g), measure="-log10 P",
                             r=pearsonr(-np.log10(g["P"]), -np.log10(g["P_pooled"]))[0]))
    sk = j[j["TEST"] == "ADD-SKATO"]
    axes[1].scatter(-np.log10(sk["P_pooled"]), -np.log10(sk["P"]), s=2, alpha=0.4, linewidths=0, rasterized=True)
    axes[1].set_xlabel("pooled (trans) SKAT-O −log10 P")
    axes[1].set_ylabel("Cauchy over ancestries −log10 P")
    axes[1].set_title(f"SKAT-O: {len(sk):,} rows")
    fig.suptitle(os.path.basename(stem))
    fig.tight_layout()
    fig.savefig(f"{stem}_vs_pooled.png", dpi=150)
    plt.close(fig)
    out = pd.DataFrame(rows)
    out.to_csv(f"{stem}_vs_pooled.tsv", sep="\t", index=False, float_format="%.3f")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--format", choices=["regenie", "saige"], required=True)
    ap.add_argument("--in", dest="inputs", nargs="+", required=True, help="LABEL=FILE, one per ancestry")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--pooled", help="REGENIE trans-ancestry (pooled) merged file for comparison")
    ap.add_argument("--positions", help="any merged REGENIE file, for gene positions (needed for SAIGE input)")
    ap.add_argument("--gene-map", help="TSV with gene_id and symbol")
    ap.add_argument("--neff", nargs="*", default=[], help="LABEL=N_eff weights for the P-value combination "
                    "(REGENIE: taken from N_CASES/N_CONTROLS; SAIGE output has no N, so pass them or get equal weights)")
    ap.add_argument("--min-case-carriers", type=float, default=5)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    sym = dict(CONTROLS)
    if a.gene_map:
        gm = pd.read_csv(a.gene_map, sep="\t", dtype=str)
        sym.update(dict(zip(gm["gene_id"].str.split(".").str[0], gm["symbol"])))

    labels, per, neff, pos = [], {}, {}, None
    for item in a.inputs:
        lab, path = item.split("=", 1)
        labels.append(lab)
        per[lab], neff[lab], p = load(a.format, path)
        if p is not None:
            pos = p if pos is None else pos.combine_first(p)
        print(f"{lab}: {len(per[lab]):,} rows, {per[lab]['gene'].nunique():,} genes, N_eff {neff[lab]:,.0f}  ({path})")
    for item in a.neff:
        lab, v = item.split("=", 1)
        neff[lab] = float(v)
    if not all(np.isfinite(neff[l]) for l in labels):
        print("N_eff missing for some ancestries: equal weights in the Cauchy combination of joint tests")
    if a.positions:
        pp = regenie_long(a.positions).groupby("gene")[["CHROM", "GENPOS"]].first()
        pos = pp if pos is None else pos.combine_first(pp)

    burden = burden_ivw(per, labels)
    joint = joint_cct(per, labels, neff)
    burden.to_csv(f"{a.out}_burden_ivw.tsv.gz", sep="\t", index=False, float_format="%.6g")
    joint.to_csv(f"{a.out}_joint_cct.tsv.gz", sep="\t", index=False, float_format="%.6g")

    both = pd.concat([burden[KEY + ["TEST", "k", "P", "BETA", "SE", "Z", "Q_P", "I2", "direction", "case_ac", "ctrl_ac"]],
                      joint[KEY + ["TEST", "k", "P", "P_min_anc", "case_ac", "ctrl_ac"]]], ignore_index=True)
    both = both[np.isfinite(both["P"])].copy()
    both["P"] = both["P"].clip(lower=1e-300)
    both["symbol"] = both["gene"].map(sym).fillna("")
    print(f"\nburden rows {len(burden):,} (k = 1: {int((burden['k'] == 1).sum()):,}; k >= 2: {int((burden['k'] >= 2).sum()):,}); "
          f"joint rows {len(joint):,}")

    lt = pd.DataFrame([dict(test=t, mask=m, bin=b, n=len(g), **{f"lambda_{q}": lam(g["P"].values, q) for q in QUANTILES})
                       for (t, m, b), g in both.groupby(["TEST", "mask", "bin"])])
    lt.to_csv(f"{a.out}_lambda.tsv", sep="\t", index=False, float_format="%.3f")
    print("lambda (median) per mask x bin x test:")
    print(lt.pivot_table(index=["mask", "bin"], columns="test", values="lambda_0.5").round(2).to_string())

    both["significant"] = both["P"] < np.where(both["TEST"] == "ADD", BURDEN_P, JOINT_P)
    both["low_carriers"] = both["case_ac"] < a.min_case_carriers
    sig = both[both["significant"]]
    print(f"significant rows: {len(sig)} (burden {int((sig['TEST'] == 'ADD').sum())}, joint {int((sig['TEST'] != 'ADD').sum())}); "
          f"with >= {a.min_case_carriers:g} case alleles: {int((~sig['low_carriers']).sum())}; "
          f"synonymous: {int((sig['mask'] == 'synonymous').sum())}")
    top = both[both["P"] < 1e-4].sort_values("P")
    mask_counts(top, ["case_ac", "ctrl_ac"]).to_csv(f"{a.out}_top.tsv", sep="\t", index=False)
    print(f"rows with P < 1e-4: {len(top)}; best 15:")
    print(mask_counts(top, ["case_ac", "ctrl_ac"])[["symbol", "gene", "mask", "bin", "TEST", "k", "P", "direction",
                                                     "Q_P", "case_ac", "ctrl_ac"]].head(15).to_string(index=False))

    qq_plots(both, a.out)
    if pos is not None:
        manhattan(both.join(pos, on="gene", how="inner"), a.out, sym)
    if a.pooled:
        vp = vs_pooled(both, a.pooled, a.out)
        print("meta vs pooled (trans) run, r per test x mask x bin:")
        if len(vp):
            print(vp.pivot_table(index=["mask", "bin"], columns="test", values="r").round(2).to_string())
    print(f"written: {a.out}_*")


if __name__ == "__main__":
    main()
