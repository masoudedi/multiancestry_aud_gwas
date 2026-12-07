#!/usr/bin/env python3
"""
Fig. 1: overview of the study (data -> ancestry groups -> GWAS -> meta-analyses -> loci -> follow-up; rare-variant gene
tests). The numbers shown are those of Table 1 and the Results.
Usage (repo root): python -I analysis/08_figures/make_fig1.py
Writes results/figures/main/Fig1_study_overview.{pdf,png}; 183 mm wide (double column).
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../results/figures/main")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "pdf.fonttype": 42, "svg.fonttype": "none"})

# Okabe-Ito based fills (colour-blind safe), light tints for the boxes, full colour for the edges
C = {"aou": ("#D6E9F5", "#0072B2"), "pau2": ("#FBEBCB", "#E69F00"), "anc": ("#EEF1F4", "#5B6770"),
     "common": ("#E3EEF7", "#0072B2"), "out": ("#D4EFE6", "#009E73"), "follow": ("#F2F2F2", "#5B6770"),
     "rare": ("#F6E1EC", "#CC79A7")}
W_IN, H_IN = 183 / 25.4, 5.5
fig = plt.figure(figsize=(W_IN, H_IN))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 79.5); ax.axis("off")
FS, FT = 6.3, 6.9  # body and title font sizes (pt)
LH = 1.75          # body line height in axis units


def box(x0, y0, x1, y1, kind, title, body="", dashed=False):
    fill, edge = C[kind]
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=0.8",
                                fc=fill, ec=edge, lw=0.9, ls=(0, (3, 2)) if dashed else "-"))
    xc = (x0 + x1) / 2
    ax.text(xc, y1 - 1.1, title, ha="center", va="top", fontsize=FT, fontweight="bold", color="#1A1A1A")
    if body:
        ax.text(xc, y1 - 3.9, body, ha="center", va="top", fontsize=FS, color="#1A1A1A", linespacing=1.3)


def arrow(x0, y0, x1, y1, color="#5B6770"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=7, lw=0.9, color=color,
                                 shrinkA=0, shrinkB=0))


def band(y0, y1, label):
    ax.add_patch(FancyBboxPatch((0.6, y0), 8.4, y1 - y0, boxstyle="round,pad=0,rounding_size=0.8",
                                fc="#FFFFFF", ec="#BFC5CA", lw=0.6))
    ax.text(4.8, (y0 + y1) / 2, label, ha="center", va="center", fontsize=FT, fontweight="bold", color="#5B6770",
            rotation=90, linespacing=1.1)


# rows (axis units, bottom/top)
DATA, GRP, COM, OUTR, FOL, RARE = (66.5, 78.5), (56.5, 64.5), (42.5, 53.5), (31, 40.5), (16, 28), (1, 13)
band(*DATA, "Data")
band(*GRP, "Ancestry\ngroups")
band(OUTR[0], COM[1], "Common variants\n(MAF ≥ 1%)")
band(*FOL, "Follow-up")
band(*RARE, "Rare variants\n(AAF ≤ 1%)")

# data
box(11, DATA[0], 44, DATA[1], "aou", "All of Us Research Program (v9)",
    "short-read whole genomes + electronic health records\n452,304 participants · 30,569 AUD cases\n"
    "39% of non-European genetic ancestry")
box(46, DATA[0], 70, DATA[1], "aou", "Phenotypes",
    "AUD: diagnosis of AUD or alcohol-induced\ncondition, or AUD medication\n"
    "AUD-R (sensitivity): established\nhealth-system use")
box(72.5, DATA[0], 99.4, DATA[1], "pau2", "PAU2 (Zhou et al. 2023)",
    "MVP + partner cohorts, imputed arrays\nAUD summary statistics, N$_{eff}$:\n"
    "EUR 352,373 · AFR 105,433 · EAS 7,087")

# ancestry groups
groups = [("EUR", "16,086", "60,579"), ("AFR", "8,364", "29,876"), ("AMR", "5,753", "21,406"),
          ("EAS", "270", "1,057"), ("SAS", "96", "375")]
gw, gap, gx = 10.2, 1.0, 11
for i, (g, ca, ne) in enumerate(groups):
    x0 = gx + i * (gw + gap)
    box(x0, GRP[0], x0 + gw, GRP[1], "anc", g, f"{ca} cases\nN$_{{eff}}$ {ne}")
ax.text(gx + 5 * (gw + gap) + 0.4, sum(GRP) / 2, "SAS analysed alone;\nnot in cross-ancestry\nmeta-analyses",
        ha="left", va="center", fontsize=FS - 0.4, color="#5B6770", style="italic", linespacing=1.2)
arrow(27.5, DATA[0], 27.5, GRP[1] + 0.2)

# common variants
box(11, COM[0], 39.5, COM[1], "common", "GWAS within ancestry groups",
    "REGENIE, 9.95–18.0 million variants per group\n6 loci: ADH1B (EUR, AFR, AMR), KLB (EUR),\n"
    "FNBP1 (AFR), IFIH1/GCA (AMR)")
box(41.5, COM[0], 70, COM[1], "common", "Meta-analysis within ancestry",
    "AoU + PAU2, corrected for cross-study correlation\nEUR: 87 loci (N$_{eff}$ 412,952)\n"
    "AFR: 3 loci (135,308) · EAS: 2 loci (8,144)")
box(72, COM[0], 99.4, COM[1], "common", "Cross-ancestry meta-analysis",
    "EUR, AFR and EAS meta-analyses + AoU AMR\nN$_{eff}$ 577,810\n103 loci (corrected)")
ym = sum(COM) / 2
arrow(25, GRP[0], 25, COM[1] + 0.2)
arrow(39.5, ym, 41.3, ym)
arrow(70, ym, 71.8, ym)
# PAU2 enters the within-ancestry meta-analyses: down the right side, along the gap, into the box top
pc = C["pau2"][1]; yg = (GRP[0] + COM[1]) / 2
ax.plot([86, 86, 60], [DATA[0], yg, yg], color=pc, lw=0.9, solid_capstyle="butt")
arrow(60, yg, 60, COM[1] + 0.2, color=pc)
ax.text(86.8, sum(GRP) / 2, "PAU2 EUR, AFR, EAS\nsummary statistics", ha="left", va="center", fontsize=FS - 0.4,
        color=pc, linespacing=1.2)

box(11, OUTR[0], 39.5, OUTR[1], "out", "Replication of PAU2 leads in AoU",
    "EUR: 77 of 81 leads in the same direction\n(sign test P = 7.2 × 10$^{-19}$)\nall 5 ancestry-specific AUD leads")
box(41.5, OUTR[0], 99.4, OUTR[1], "out", "36 loci not reported by PAU2 (45 before correction)",
    "14 share a signal with alcohol use · 10 only with other substance use · 12 with no addiction-related trait\n"
    "AoU-only signals at FNBP1 (AFR, WGS-only variants) and IFIH1/GCA (AMR)")
arrow(25, COM[0], 25, OUTR[1] + 0.2)
arrow(56, COM[0], 56, OUTR[1] + 0.2)
arrow(86, COM[0], 86, OUTR[1] + 0.2)

# follow-up
box(11, FOL[0], 39.5, FOL[1], "follow", "Heritability and genetic correlation",
    "SNP-heritability 0.114 (AoU EUR, observed scale)\ngenetic correlation 0.93 with PAU2 AUD (EUR)\n"
    "Popcorn across ancestries")
box(41.5, FOL[0], 63.5, FOL[1], "follow", "Robustness",
    "AUD-R case definition\ncorrelation with PAU2 statistics\nPAU and AUD vs AUDIT-P")
box(65.5, FOL[0], 99.4, FOL[1], "follow", "Fine-mapping and gene prioritisation",
    "SuSiE-RSS + PolyFun priors with All of Us LD:\nEUR 93 credible sets, 12 of a single variant;\n"
    "AFR ADH1B Arg370Cys and His48Arg separated\ngene assigned to 78 of 93 EUR sets (71 genes);\n33 PGC-MDD high-confidence genes")
arrow(52.5, OUTR[0], 52.5, FOL[1] + 0.2)
arrow(82, OUTR[0], 82, FOL[1] + 0.2)

# rare variants
box(11, RARE[0], 54, RARE[1], "rare", "Gene-based tests within ancestry groups",
    "REGENIE and SAIGE-GENE+ on exome variants; masks: loss-of-function,\nSpliceAI, missense (REVEL), indel; synonymous = negative control\n"
    "17,700–19,400 genes per group: no exome-wide significant gene")
box(56, RARE[0], 99.4, RARE[1], "rare", "Gene-based meta-analysis across ancestry groups",
    "EUR, AFR, AMR, EAS · REMETA (from REGENIE), Meta-SAIGE (from SAIGE)\n"
    "per-variant statistics + per-group LD matrices\nno exome-wide significant gene (19,590–19,667 genes)")
arrow(54, sum(RARE) / 2, 55.8, sum(RARE) / 2)

for ext in ("pdf", "png"):
    fig.savefig(f"{OUT}/Fig1_study_overview.{ext}", dpi=300)
print("written", f"{OUT}/Fig1_study_overview.pdf/.png")
