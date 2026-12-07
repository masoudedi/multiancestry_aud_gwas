#!/usr/bin/env python3
"""
Supplementary Fig. 8: AUD vs AUDIT-P contrast at the EUR leads (pau_aud_contrast.py output):
z_diff per lead (AUDIT-P effect vs k x AUD effect, oriented to the AUD risk allele), one row per locus class.
Usage (repo root): python analysis/08_figures/aud_vs_auditp_plot.py
Out: results/figures/pau/aud_vs_auditp_zdiff.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

IN = "results/comparison/pau/aud_vs_auditp.tsv"
OUT = "results/figures/pau/aud_vs_auditp_zdiff.png"
INK, MUTED, GRID = "#17233A", "#5D6878", "#D5DBE2"
ROWS = [("AUD", "AUD meta only", "#A64B14"), ("both", "Both metas", "#8A94A3"), ("PAU", "PAU meta only", "#1E6A8C")]
LABEL = ["SPPL3", "NRP1", "SLC39A8", "CALN1"]

d = pd.read_csv(IN, sep="\t").dropna(subset=["z_diff"])
bonf = norm.isf(3.2e-4 / 2)
rng = np.random.default_rng(1)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": INK})
fig, ax = plt.subplots(figsize=(10, 4.6), dpi=200)
for y, (key, name, col) in enumerate(ROWS):
    g = d[d.locus_in == key]
    yy = y + rng.uniform(-0.22, 0.22, len(g))
    ax.scatter(g.z_diff, yy, s=46, color=col, edgecolor="white", linewidth=1.2, zorder=3)
    m = g.z_diff.median()
    ax.plot([m, m], [y - 0.34, y + 0.34], color=INK, linewidth=2.5, zorder=4)
    ax.text(5.15, y, f"n = {len(g)}\nmedian {m:+.2f}", va="center", ha="left", fontsize=11, color=MUTED)
    for _, r in g[g.gene.isin(LABEL)].iterrows():
        yi = yy[list(g.index).index(r.name)]
        ax.annotate(f"{r.gene}", (r.z_diff, yi), xytext=(0, 13), textcoords="offset points", ha="center",
                    fontsize=11, fontstyle="italic", color=INK)
for x in (-bonf, bonf):
    ax.axvline(x, color=MUTED, linestyle=(0, (4, 3)), linewidth=1)
ax.axvline(0, color=GRID, linewidth=1.2, zorder=1)
ax.text(-bonf, 2.62, "Bonferroni", ha="center", fontsize=10, color=MUTED)
ax.text(bonf, 2.62, "Bonferroni", ha="center", fontsize=10, color=MUTED)
ax.set_yticks(range(3), [r[1] for r in ROWS])
ax.set_ylim(-0.6, 2.8)
ax.set_xlim(-5, 5)
ax.set_xlabel("z_diff   ← AUD-leaning      AUDIT-P-leaning →")
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color(GRID)
ax.tick_params(axis="y", length=0)
fig.subplots_adjust(left=0.17, right=0.86, bottom=0.16, top=0.95)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT, facecolor="white")
print("wrote", OUT)
