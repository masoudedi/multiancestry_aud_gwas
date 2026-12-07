#!/usr/bin/env python3
"""
Supplementary Fig. 1: sample flow from the AoU v9 short-read WGS release to the participants analysed, by ancestry
group (AUD). Counts from the REGENIE step-2 logs and Table 1. The exclusions between the WGS release and the ancestry
groups (participants outside the five analysed groups, sex-chromosome aneuploidy, > 3 s.d. from the group centroid)
are shown as one step.
Every count shown is >= 20 (AoU Data and Statistics Dissemination Policy), including differences between boxes.
Usage (repo root): python -I analysis/08_figures/make_sfig1.py
Writes results/figures/supplementary/SFig1_sample_flow.{pdf,png}.
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../results/figures/supplementary")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "pdf.fonttype": 42})
WGS = 535_662
GROUPS = [  # group, after ancestry QC (genotyped, --keep), analysed, cases, controls
    ("EUR", 297_643, 274_913, 16_086, 258_827), ("AFR", 99_020, 78_159, 8_364, 69_795),
    ("AMR", 104_216, 82_436, 5_753, 76_683), ("EAS", 15_616, 12_564, 270, 12_294), ("SAS", 6_072, 4_232, 96, 4_136)]
QC = sum(g[1] for g in GROUPS)
AN = sum(g[2] for g in GROUPS)
for g, a, b, ca, co in GROUPS:  # dissemination check on every shown count and difference
    assert min(a, b, ca, co, a - b) >= 20 and ca + co == b, g
assert WGS - QC >= 20 and QC - AN >= 20

C = {"aou": ("#D6E9F5", "#0072B2"), "anc": ("#EEF1F4", "#5B6770"), "out": ("#D4EFE6", "#009E73"),
     "ex": ("#FFFFFF", "#9AA3AA")}
fig = plt.figure(figsize=(183 / 25.4, 3.9))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 56); ax.axis("off")


def box(x0, y0, x1, y1, kind, title, body="", fs=6.4):
    fill, edge = C[kind]
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=0.8", fc=fill, ec=edge,
                                lw=0.9, ls=(0, (3, 2)) if kind == "ex" else "-"))
    ax.text((x0 + x1) / 2, y1 - 1.2, title, ha="center", va="top", fontsize=fs + 0.6, fontweight="bold", color="#1A1A1A")
    if body:
        ax.text((x0 + x1) / 2, y1 - 4.2, body, ha="center", va="top", fontsize=fs, color="#1A1A1A", linespacing=1.3)


def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=7, lw=0.9, color="#5B6770",
                                 shrinkA=0, shrinkB=0))


f = lambda n: f"{n:,}"
box(30, 47, 70, 55, "aou", "AoU v9 short-read WGS (ACAF call set)", f"{f(WGS)} participants")
box(73, 46.5, 99, 55.5, "ex", "Excluded", f"outside the five ancestry groups,\nsex-chromosome aneuploidy,\n> 3 s.d. from group centroid: {f(WGS - QC)}", fs=5.8)
arrow(50, 47, 50, 41.5); arrow(70, 51, 73, 51)
box(30, 33.5, 70, 41.5, "anc", "Five genetically inferred ancestry groups", f"{f(QC)} participants after sample QC")
box(73, 33, 99, 42, "ex", "Not case or control", f"neither a case nor an eligible control\n(e.g. never drank, no drinking answer): {f(QC - AN)}", fs=5.8)
arrow(70, 37.5, 73, 37.5)
w, gap, x = 17.6, 2.0, 1.0
for g, a, b, ca, co in GROUPS:
    arrow(50, 33.5, x + w / 2, 27.5)
    box(x, 15, x + w, 27.5, "anc", g, f"after QC {f(a)}\nanalysed {f(b)}\n{f(ca)} cases\n{f(co)} controls", fs=6.0)
    arrow(x + w / 2, 15, x + w / 2, 11)
    x += w + gap
box(1, 3, 99, 11, "out", "Analysed (AUD)",
    f"{f(AN)} participants: {f(sum(g[3] for g in GROUPS))} cases, {f(sum(g[4] for g in GROUPS))} controls; "
    "EUR, AFR and EAS meta-analysed with PAU2, then with AMR across ancestries; SAS analysed alone")
for ext in ("pdf", "png"):
    fig.savefig(f"{OUT}/SFig1_sample_flow.{ext}", dpi=300)
print("written", f"{OUT}/SFig1_sample_flow.pdf/.png")
