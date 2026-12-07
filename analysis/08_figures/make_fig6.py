#!/usr/bin/env python3
"""
Fig. 6: polygenic prediction of AUD in All of Us, laid out as PGC-MDD 2025 (Adams et al., Cell 188:640) Fig. 4A and
Fig. 5 (results/prs/prs_eval.all.tsv from aou_prs_eval.py; Supplementary Table 24; AUD, liability-scale R2
at K = 0.103 with 100-bootstrap 95% CIs).
  a  AoU EUR: every method (COJO; clumping and thresholding at the ten P thresholds of the within-ancestry variant set;
     SBayesR; SBayesRC), trained on PAU2 EUR and on the PAU2 multi-ancestry meta-analysis;
  b  AoU AFR, AMR, EAS and EUR: as PGC-MDD Fig. 5 / Table S7B, the best P threshold of the cross-ancestry variant set in
     each non-European group, and P <= 0.05 of the within-ancestry variant set in EUR.
Usage (repo root): python -I \
    analysis/08_figures/make_fig6.py
Writes results/figures/main/Fig6_polygenic_prediction.{pdf,png}.
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.abspath(os.path.join(HERE, "../../results/prs/prs_eval.all.tsv"))
OUT = os.path.abspath(os.path.join(HERE, "../../results/figures/main"))
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "pdf.fonttype": 42, "font.size": 7, "mathtext.default": "regular"})
TRAIN = [("EUR", "PAU2 EUR", "#4b9dba"), ("MULTI", "PAU2 multi-ancestry", "#f19b57")]
K = "r2l_K0.103"
PT_EUR = [5e-8, 1e-6, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0]
PT_LAB = [r"$5{\times}10^{-8}$", r"$10^{-6}$", r"$10^{-4}$", "0.001", "0.01", "0.05", "0.1", "0.2", "0.5", "1"]
GROUPS = ["AFR", "AMR", "EAS", "EUR"]


def pct(d):
    return 100 * d[K], 100 * d[K + "_L95"], 100 * d[K + "_U95"]


def main():
    d = pd.read_csv(SRC, sep="\t")
    d = d[d.pheno == "AUD"]
    fig = plt.figure(figsize=(183 / 25.4, 72 / 25.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.75, 1], wspace=0.28)

    # a: EUR, every method
    a = fig.add_subplot(gs[0, 0])
    e = d[d.ancestry == "EUR"]
    labels = ["COJO"] + PT_LAB + ["SBayesR", "SBayesRC"]
    x = np.arange(len(labels), dtype=float)
    x[1:] += 0.5
    x[-2:] += 0.5
    for j, (tr, name, col) in enumerate(TRAIN):
        rows = [e[(e.train == tr) & (e.method == "COJO")]]
        rows += [e[(e.train == tr) & (e.method == "P+T") & (e.arm == "EUR") & np.isclose(e.pt, p)] for p in PT_EUR]
        rows += [e[(e.train == tr) & (e.method == m)] for m in ("SBayesR", "SBayesRC")]
        r = pd.concat(rows)
        assert len(r) == len(labels), (tr, len(r))
        y, lo, hi = pct(r)
        a.errorbar(x + (j - 0.5) * 0.28, y, yerr=[y - lo, hi - y], fmt="o", ms=3.2, color=col, ecolor=col,
                   elinewidth=0.8, capsize=0, label=f"Trained on {name}")
    a.set_xticks(x, labels, rotation=45, ha="right", rotation_mode="anchor")
    a.set_xlim(x[0] - 0.6, x[-1] + 0.6)
    a.set_ylim(0, 4.6)
    a.set_ylabel("Liability-scale R² (%)")
    a.yaxis.grid(True, color="#e6e6e6", lw=0.5)
    a.set_axisbelow(True)
    a.plot([x[1] - 0.3, x[10] + 0.3], [4.3, 4.3], color="#777777", lw=0.6)
    a.text((x[1] + x[10]) / 2, 4.36, "Clumping and thresholding (P threshold)", ha="center", va="bottom", fontsize=6.5,
           color="#555555")
    a.set_title("a  European ancestry, by method", loc="left", fontsize=8, fontweight="bold")
    a.legend(loc="lower right", frameon=False, fontsize=6.5, handletextpad=0.2)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)

    # b: across ancestry groups (PGC-MDD Fig. 5)
    b = fig.add_subplot(gs[0, 1])
    w = 0.38
    for j, (tr, name, col) in enumerate(TRAIN):
        rows = []
        for g in GROUPS:
            s = d[(d.ancestry == g) & (d.train == tr) & (d.method == "P+T")]
            if g == "EUR":
                rows.append(s[(s.arm == "EUR") & np.isclose(s.pt, 0.05)])
            else:
                s = s[s.arm == "CROSS"]
                rows.append(s.loc[[s[K].idxmax()]])
        r = pd.concat(rows)
        y, lo, hi = pct(r)
        xx = np.arange(len(GROUPS)) + (j - 0.5) * (w + 0.04)
        b.bar(xx, y, width=w, color=col, label=name)
        b.errorbar(xx, y, yerr=[y - lo, hi - y], fmt="none", ecolor="#333333", elinewidth=0.6, capsize=0)
        for xi, yi, hi_ in zip(xx, y, hi):
            b.text(xi, hi_ + 0.08, f"{yi:.1f}", ha="center", va="bottom", fontsize=5.8, color="#333333")
    cases = d.groupby("ancestry").n_case.first()
    b.set_xticks(range(len(GROUPS)), [f"{g}\n{cases[g]:,}" for g in GROUPS])
    b.set_xlabel("Target group (cases)")
    b.set_ylim(0, 6.0)
    b.set_ylabel("Liability-scale R² (%)")
    b.yaxis.grid(True, color="#e6e6e6", lw=0.5)
    b.set_axisbelow(True)
    b.set_title("b  Across ancestry groups", loc="left", fontsize=8, fontweight="bold")
    b.legend(loc="upper left", frameon=False, fontsize=6.5, handletextpad=0.4, title="Training", title_fontsize=6.5,
             alignment="left")
    for s in ("top", "right"):
        b.spines[s].set_visible(False)

    fig.subplots_adjust(left=0.07, right=0.99, top=0.92, bottom=0.2)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"Fig6_polygenic_prediction.{ext}"), dpi=300)
    print("wrote", os.path.join(OUT, "Fig6_polygenic_prediction.{pdf,png}"))


if __name__ == "__main__":
    main()
