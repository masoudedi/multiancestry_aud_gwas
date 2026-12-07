#!/usr/bin/env python3
"""
Supplementary Fig. 2: quantile-quantile plots of every AoU GWAS (EUR, AFR, AMR, EAS, SAS, pooled; AUD and AUD-R) and of
the AUD meta-analyses (AoU + PAU2 EUR, AFR, EAS; cross-ancestry without SAS). lambda_GC from the median chi2 of all
variants in the file (MAF >= 1%); LDSC intercept from the AoU LD-score run (results/ldsc/aou_ld/ldsc_h2.tsv)
where LDSC is interpreted (not for EAS, SAS, the pooled GWAS and the cross-ancestry meta-analysis). The y axis is capped at
-log10(P) = 40 (triangles above). Points with expected -log10(P) < 2 are thinned for plotting only.
Usage (repo root): python -I analysis/08_figures/qq_plots_supp.py
Output: results/figures/supplementary/SFig2_qq.{png,pdf}, qq_lambda.tsv
"""
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2

OUT = "results/figures/supplementary"
G = "results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24_{a}_Ancestry_3SD_ALL_{p}_annotated.regenie.gz"
M = "results/meta/per_ancestry/full/AUD_AoU_PAU2_{a}_QCed_hetstd.tsv.gz"
CROSS = os.path.expanduser("work/metal/cross/AUD_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz")
PANELS = []
for p, plab in (("AUD", "AUD"), ("AUD_inout", "AUD-R")):
    for a, alab in (("eur", "EUR"), ("afr", "AFR"), ("amr", "AMR"), ("eas", "EAS"), ("sas", "SAS"), ("trans", "pooled")):
        ld = f"AoU_{'AUD' if p == 'AUD' else 'AUDinout'}_{'TRANS' if a == 'trans' else alab}"
        PANELS.append((f"AoU {alab}, {plab}", G.format(a=a, p=p), "regenie", ld))
for a, alab in (("eur", "EUR"), ("afr", "AFR"), ("eas", "EAS")):
    PANELS.append((f"AoU + PAU2 {alab}, AUD", M.format(a=a), "metal", f"META_AUD_{alab}"))
PANELS.append(("AoU + PAU2 cross-ancestry, AUD", CROSS, "metal", ""))
CAP = 40


def load(args):
    lab, f, kind, _ = args
    if kind == "regenie":  # LOG10P = column 17 (space-delimited)
        cmd = f"gzip -dc '{f}' | awk 'NR > 1 && $17 != \"NA\" {{print $17}}'"
        lp = np.fromstring(subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout, sep="\n")
    else:  # METAL P-value column (tab-delimited)
        p = pd.read_csv(f, sep="\t", usecols=["P-value"])["P-value"].to_numpy(float)
        lp = -np.log10(np.clip(p, 1e-300, 1))
    lp = np.sort(lp[np.isfinite(lp)])[::-1]
    n = len(lp)
    lam = chi2.isf(10 ** -np.median(lp), 1) / chi2.ppf(0.5, 1)
    exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    keep = (exp >= 2) | (np.random.default_rng(1).random(n) < 20_000 / max(n, 1))
    return lab, n, lam, exp[keep], lp[keep]


def main():
    os.makedirs(OUT, exist_ok=True)
    h2 = pd.read_csv("results/ldsc/aou_ld/ldsc_h2.tsv", sep="\t").set_index("dataset_id")
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(load, PANELS))
    fig, axs = plt.subplots(4, 4, figsize=(183 / 25.4, 183 / 25.4), constrained_layout=True)
    rows = []
    for ax, (lab, n, lam, e, o), (_, _, _, ld) in zip(axs.flat, res, PANELS):
        top = np.minimum(o, CAP)
        cap = o > CAP
        ax.scatter(e[~cap], top[~cap], s=1.5, c="#4b9dba", lw=0, rasterized=True)
        ax.scatter(e[cap], top[cap], s=6, marker="^", c="#f19b57", lw=0)
        m = max(e.max(), 1)
        ax.plot([0, m], [0, m], color="#a0a0a0", lw=0.6)
        ax.axhline(-np.log10(5e-8), color="#e67d5e", lw=0.4, ls="--")
        txt = f"λ$_{{GC}}$ {lam:.3f}"
        ok = ld in h2.index and str(h2.loc[ld, "h2_status"]).startswith("valid")
        if ok:
            txt += f"\nLDSC intercept {h2.loc[ld, 'intercept']:.3f}"
        ax.text(0.04, 0.96, txt, transform=ax.transAxes, va="top", fontsize=5.5)
        ax.set_title(lab, fontsize=6.2, pad=2)
        ax.set_ylim(0, CAP + 2)
        ax.tick_params(labelsize=5, length=2)
        rows.append(dict(panel=lab, variants=n, lambda_GC=round(lam, 4),
                         ldsc_intercept=h2.loc[ld, "intercept"] if ok else np.nan))
    for ax in axs[-1]:
        ax.set_xlabel("Expected −log$_{10}$ P", fontsize=6)
    for ax in axs[:, 0]:
        ax.set_ylabel("Observed −log$_{10}$ P", fontsize=6)
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/SFig2_qq.{ext}", dpi=300)
    pd.DataFrame(rows).to_csv(f"{OUT}/qq_lambda.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string())


if __name__ == "__main__":
    main()
