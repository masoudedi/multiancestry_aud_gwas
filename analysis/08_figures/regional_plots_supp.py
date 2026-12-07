#!/usr/bin/env python3
"""
Supplementary Fig. 5: regional plots of the two AoU-only signals.
  a  FNBP1, AoU AFR (AUD): -log10 P against position (hg38, lead +/- 500 kb), coloured by r2 with rs144102435 in
     1000 Genomes AFR; below, PAU2 AFR AUD P at the same variants (matched by rsID), same colours.
  b  IFIH1/GCA, AoU AMR (AUD): coloured by r2 with rs73971815 in 1000 Genomes AMR.
Gene track: protein-coding genes (GENCODE v39). LD: PLINK 2 unphased r2 in the 1000 Genomes high-coverage MAF >= 5%
references (variants absent there are grey).
Usage (repo root): python -I analysis/08_figures/regional_plots_supp.py
Output: results/figures/supplementary/SFig5_regional.{png,pdf}
"""
import os
import subprocess
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = "results/figures/supplementary"
G = "results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24_{a}_Ancestry_3SD_ALL_AUD_annotated.regenie.gz"
REF = os.path.expanduser("resources/1000g_ref/1kg_hg38_{p}_maf005")
PLINK = os.path.expanduser("plink2")
GENES = os.path.expanduser("resources/gene_annotation/gencode_v39_genes_hg38.tsv")
PAU2_AFR = "results/external/PAU2/full/AUD_AFR_Aug2023.txt.gz"
W = 500_000
BINS = [(0.8, "#d7301f", "0.8–1"), (0.6, "#fc8d59", "0.6–0.8"), (0.4, "#41ab5d", "0.4–0.6"), (0.2, "#74add1", "0.2–0.4"),
        (0.0, "#313695", "< 0.2")]


def region(anc, chrom, lo, hi):
    cmd = (f"gzip -dc '{G.format(a=anc)}' | awk 'NR > 1 && $1 == \"{chrom}\" && $2 >= {lo} && $2 <= {hi} "
           f"{{print $2\"\\t\"$20\"\\t\"$17}}'")
    t = subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout
    d = pd.DataFrame([x.split("\t") for x in t.strip().split("\n")], columns=["pos", "rsid", "lp"])
    d["pos"], d["lp"] = d.pos.astype(int), pd.to_numeric(d.lp, errors="coerce")
    return d.dropna()


def ld(pop, lead):
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([PLINK, "--bfile", REF.format(p=pop), "--r2-unphased", "--ld-snp", lead, "--ld-window-kb", "1000",
                        "--ld-window", "999999", "--ld-window-r2", "0", "--out", f"{tmp}/ld"], capture_output=True, check=True)
        r = pd.read_csv(f"{tmp}/ld.vcor", sep=r"\s+")
    return dict(zip(r["ID_B"], r["UNPHASED_R2"]))


def colour(r2):
    if pd.isna(r2):
        return "#c8c8c8"
    return next(c for t, c, _ in BINS if r2 >= t)


def draw(ax, d, lead, ylab, extra=()):
    d = d.sort_values("r2", na_position="first")
    ax.scatter(d.pos / 1e6, d.lp, s=6, c=[colour(x) for x in d.r2], lw=0)
    x = d[d.rsid == lead]
    if len(x):
        ax.scatter(x.pos / 1e6, x.lp, s=40, marker="D", c="#7a0177", ec="black", lw=0.5, zorder=3)
        ax.annotate(lead, (x.pos.iloc[0] / 1e6, x.lp.iloc[0]), xytext=(6, 2), textcoords="offset points", fontsize=6.5)
    for e in extra:  # other labelled variants (e.g. the second lead, absent from the LD reference)
        y = d[d.rsid == e].sort_values("lp").tail(1)  # an rsID can carry several alleles at one site: the strongest
        if len(y):
            ax.scatter(y.pos / 1e6, y.lp, s=30, marker="s", facecolors="none", edgecolors="#7a0177", lw=0.8, zorder=3)
            ax.annotate(e, (y.pos.iloc[0] / 1e6, y.lp.iloc[0]), xytext=(-8, 4), textcoords="offset points", fontsize=6.5,
                        ha="right")
    ax.axhline(-np.log10(5e-8), color="#a0a0a0", lw=0.5, ls="--")
    ax.set_ylim(0, max(8.5, d.lp.max()) * 1.18)
    ax.set_ylabel(ylab, fontsize=7)
    ax.tick_params(labelsize=6)


def genes(ax, chrom, lo, hi):
    g = pd.read_csv(GENES, sep="\t", dtype={"chr": str})
    g = g[(g.chr.str.replace("chr", "") == str(chrom)) & (g.gene_type == "protein_coding") & (g.end >= lo) & (g.start <= hi)]
    g = g.sort_values("start")
    rows, ends = [], []
    for _, r in g.iterrows():
        k = next((i for i, e in enumerate(ends) if r.start > e + 110_000), len(ends))
        if k == len(ends):
            ends.append(r.end)
        else:
            ends[k] = r.end
        rows.append(k)
        ax.plot([max(r.start, lo) / 1e6, min(r.end, hi) / 1e6], [-k, -k], color="#377e8d", lw=2.5, solid_capstyle="butt")
        ax.text((max(r.start, lo) + min(r.end, hi)) / 2e6, -k - 0.45, r.gene_symbol, ha="center", va="top", fontsize=5.5,
                style="italic")
    ax.set_ylim(-max(rows, default=0) - 1.2, 0.6)
    ax.set_yticks([])
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel(f"Chromosome {chrom} position (Mb, GRCh38)", fontsize=7)
    ax.tick_params(labelsize=6)


def main():
    os.makedirs(OUT, exist_ok=True)
    fig = plt.figure(figsize=(183 / 25.4, 7.6))
    gs = fig.add_gridspec(6, 1, height_ratios=[3, 2.2, 0.9, 0.45, 3, 0.9], hspace=0.25)
    # a: FNBP1, AoU AFR
    chrom, pos, lead = 9, 129_925_791, "rs144102435"
    lo, hi = pos - W, pos + W
    a = region("afr", chrom, lo, hi)
    r2 = ld("AFR", lead)
    a["r2"] = a.rsid.map(r2)
    ax1 = fig.add_subplot(gs[0])
    draw(ax1, a, lead, "AoU AFR\n−log$_{10}$ P", extra=("rs11410932",))
    ax1.set_title("a  FNBP1 (AoU AFR, AUD)", loc="left", fontsize=8, fontweight="bold")
    # PAU2 AFR at the same variants (rsID), hg38 positions from AoU
    p = pd.concat(c[c.SNP_ID.isin(set(a.rsid))] for c in pd.read_csv(PAU2_AFR, sep="\t", usecols=["SNP_ID", "PValue"],
                                                                       chunksize=2_000_000))
    pp = a[["rsid", "pos", "r2"]].merge(p.rename(columns={"SNP_ID": "rsid"}), on="rsid")
    pp["lp"] = -np.log10(pp.PValue.clip(lower=1e-300))
    ax2 = fig.add_subplot(gs[1], sharex=ax1)
    draw(ax2, pp, lead, "PAU2 AFR\n−log$_{10}$ P")
    ax2.set_ylim(0, max(8, ax1.get_ylim()[1]))
    partners = {k for k, v in r2.items() if v >= 0.4} | {lead}
    ax2.text(0.01, 0.6, f"Absent from PAU2 AFR: rs144102435, rs11410932 and {len(partners - set(pp.rsid)) - 1} of "
                        f"{len(partners) - 1} variants with r² ≥ 0.4 with rs144102435",
             transform=ax2.transAxes, fontsize=6, va="top")
    genes(fig.add_subplot(gs[2], sharex=ax1), chrom, lo, hi)
    plt.setp(ax1.get_xticklabels(), visible=False)
    plt.setp(ax2.get_xticklabels(), visible=False)
    # b: IFIH1/GCA, AoU AMR
    chrom, pos, lead = 2, 162_299_348, "rs73971815"
    lo, hi = pos - W, pos + W
    b = region("amr", chrom, lo, hi)
    b["r2"] = b.rsid.map(ld("AMR", lead))
    ax3 = fig.add_subplot(gs[4])
    draw(ax3, b, lead, "AoU AMR\n−log$_{10}$ P")
    ax3.set_title("b  IFIH1 / GCA (AoU AMR, AUD)", loc="left", fontsize=8, fontweight="bold")
    plt.setp(ax3.get_xticklabels(), visible=False)
    genes(fig.add_subplot(gs[5], sharex=ax3), chrom, lo, hi)
    hs = [plt.Line2D([], [], marker="o", ls="", color=c, label=l, ms=4) for _, c, l in BINS] + \
         [plt.Line2D([], [], marker="o", ls="", color="#c8c8c8", label="not in reference", ms=4)]
    fig.legend(handles=hs, title="r² with lead (1000 Genomes)", loc="upper right", fontsize=6, title_fontsize=6.5,
               ncol=6, frameon=False, bbox_to_anchor=(0.99, 0.94))
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/SFig5_regional.{ext}", dpi=300, bbox_inches="tight")
    print("FNBP1 region:", len(a), "AoU variants;", len(pp), "in PAU2 AFR; partners r2>=0.4:", len(partners),
          "missing in PAU2:", len(partners - set(pp.rsid)), "| IFIH1 region:", len(b))


if __name__ == "__main__":
    main()
