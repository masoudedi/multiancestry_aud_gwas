#!/usr/bin/env python3
"""
Fig. 5: fine-mapping and gene prioritisation of the EUR meta-analysis, loci significant after the overlap correction
(results/finemapping/S17W_gene_calls.tsv and S17W_credible_sets_reported.tsv; Supplementary Tables 17 and 19).
  a  size of the 97 reported 95% credible sets;
  b  basis of the gene assigned to each credible set (first rule that applies, Methods);
  c  lines of evidence for each assigned gene (union over its credible sets); orange gene names, loci not reported by
     PAU2; B / L, expressed mainly in brain / in liver or gut (GTEx).
Usage (repo root): python -I \
    analysis/08_figures/make_fig5.py
Writes results/figures/main/Fig5_finemapping_genes.{pdf,png}.
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
OUT = os.path.abspath(os.path.join(HERE, "../../results/figures/main"))
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "pdf.fonttype": 42, "font.size": 7})
BASIS = [("1 coding", "Coding variant", "#377e8d"), ("2 convergent", "FLAMES + other evidence", "#4b9dba"),
         ("3 PGC", "PGC high-confidence", "#a7c9e9"), ("4 FLAMES", "FLAMES only", "#b68cbf"),
         ("5 QTL", "QTL / enhancer only", "#f19b57"), ("6 unresolved", "Unresolved", "#dfdfdf")]
EVID = [("Coding", "coding"), ("Gene body", "gene_body"), ("Enhancer", "enhancer_ge0.5"), ("ColocBoost", "colocboost"),
        ("coloc-SuSiE", "coloc_susie_pp4_0.8"), ("TWAS + FOCUS", "locus_twas_focus"), ("SMR + coloc", "smr_coloc"),
        ("FLAMES", "flames_gene"), ("Nearest gene", "nearest_gene")]


def main():
    T = pd.read_csv(f"{R}/S17W_gene_calls.tsv", sep="\t").fillna("")
    # credible sets at loci significant after correction for the AoU-PAU2 cross-study correlation
    fr = pd.read_csv(os.path.join(R, "../ldsc/aou_ld/corrected_primary/finemap_regions_corrected.tsv"), sep="\t")
    keep = set(fr.loc[fr.kept_EUR == True, "region_id"])
    e = T[(T.ancestry == "EUR") & (T.call_basis != "no credible set") & T.region_id.isin(keep)].copy()
    rep = pd.read_csv(f"{R}/S17W_credible_sets_reported.tsv", sep="\t")
    rep = rep[(rep.ancestry == "EUR") & rep.region_id.isin(keep)]
    fig = plt.figure(figsize=(183 / 25.4, 230 / 25.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.15], height_ratios=[1, 1.1], wspace=0.35, hspace=0.3)
    # a: credible-set sizes
    a = fig.add_subplot(gs[0, 0])
    bins = [(1, 1, "1"), (2, 5, "2–5"), (6, 10, "6–10"), (11, 20, "11–20"), (21, 50, "21–50"), (51, 10**6, "> 50")]
    n = [int(((rep["size"] >= lo) & (rep["size"] <= hi)).sum()) for lo, hi, _ in bins]
    a.bar(range(len(n)), n, color="#4b9dba"); a.set_ylim(0, max(n) * 1.25)
    for i, v in enumerate(n):
        a.text(i, v + 0.5, str(v), ha="center", fontsize=6.5)
    a.set_xticks(range(len(n)), [b[2] for b in bins])
    a.set_xlabel("Variants in the 95% credible set"); a.set_ylabel("Credible sets (EUR)")
    a.set_title("a  Credible-set size", loc="left", fontsize=8, fontweight="bold")
    a.text(0.02, 0.99, f"{len(rep)} sets at {rep.region_id.nunique()} loci\nmedian {int(rep['size'].median())} variants",
           transform=a.transAxes, ha="left", va="top", fontsize=6.5)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    # b: basis of the gene call
    b = fig.add_subplot(gs[1, 0])
    cnt = [int(e.call_basis.str.startswith(k).sum()) for k, _, _ in BASIS]
    b.barh(range(len(BASIS)), cnt, color=[c for _, _, c in BASIS])
    for i, v in enumerate(cnt):
        b.text(v + 0.5, i, str(v), va="center", fontsize=6.5)
    b.set_yticks(range(len(BASIS)), [l for _, l, _ in BASIS]); b.invert_yaxis()
    b.set_xlabel("EUR credible sets")
    b.set_title("b  Basis of the assigned gene", loc="left", fontsize=8, fontweight="bold")
    for s in ("top", "right"):
        b.spines[s].set_visible(False)
    # c: evidence matrix of the assigned genes
    c = fig.add_subplot(gs[:, 1])
    called = e[e.gene_call != ""]
    rows = []
    for g, d in called.groupby("gene_call", sort=False):
        ev = []
        for _, col in EVID:
            if col in ("flames_gene", "nearest_gene"):
                ev.append(bool((d[col] == g).any()))
            elif col == "coding":
                ev.append(bool(d[col].str.contains(rf"(^|; ){g} ").any()))
            else:
                ev.append(bool(d[col].str.split(",").apply(lambda x: g in x).any()))
        basis = min(d.call_basis)
        rows.append(dict(gene=g, basis=basis, new="new" in "".join(d.locus_status), bias=d.tissue_bias.iloc[0], ev=ev,
                         chr=int(d.region_id.iloc[0].split("_chr")[1].split("_")[0])))
    M = pd.DataFrame(rows).sort_values(["basis", "chr", "gene"]).reset_index(drop=True)
    colmap = {k: col for k, _, col in BASIS}
    for i, r in M.iterrows():
        fc = colmap[next(k for k in colmap if r.basis.startswith(k))]
        for j, on in enumerate(r.ev):
            c.scatter(j, i, s=16 if on else 3, color=fc if on else "#dfdfdf", lw=0)
        c.text(-0.7, i, r.gene, ha="right", va="center", fontsize=5.6, style="italic",
               color="#d9701e" if r.new else "#1a1a1a")
        if r.bias in ("brain-biased", "liver/GI-biased"):
            c.text(len(EVID) - 0.3, i, "B" if r.bias == "brain-biased" else "L", ha="left", va="center", fontsize=5.2,
                   color="#5b6770")
    c.set_xticks(range(len(EVID)), [l for l, _ in EVID], rotation=60, ha="right", fontsize=6)
    c.xaxis.tick_top(); c.tick_params(axis="x", length=0, pad=1)
    plt.setp(c.get_xticklabels(), rotation=60, ha="left", rotation_mode="anchor")
    c.set_yticks([]); c.set_ylim(len(M) - 0.5, -0.5); c.set_xlim(-0.5, len(EVID) + 0.4)
    for s in c.spines.values():
        s.set_visible(False)
    c.set_title("c  Evidence for the assigned genes", loc="left", fontsize=8, fontweight="bold", pad=52)
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/Fig5_finemapping_genes.{ext}", dpi=300, bbox_inches="tight")
    print(f"{len(rep)} sets; calls {len(called)} signals, {len(M)} genes; basis {dict(zip([k for k, _, _ in BASIS], cnt))}")


if __name__ == "__main__":
    main()
