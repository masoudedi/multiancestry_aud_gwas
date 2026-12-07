"""E08. Collect the tissue / cell-type enrichment results (E06 MAGMA, E07 S-LDSC), FDR per dataset x method x GWAS
(Benjamini-Hochberg, as PGC-MDD 2025), write the result tables and figures.

  python -I e08_collect.py <work> <out dir> <figure dir>
Tables:  enrichment_long.tsv  (every dataset x type x method x GWAS)
         enrichment_primary.tsv (one row per dataset x type: EUR meta MAGMA + S-LDSC, cross-ancestry MAGMA,
                                 PAU2-alone and AoU-alone S-LDSC, PAU2-alone MAGMA)
         enrichment_significant.tsv (rows with q < 0.05 in either primary method)
Figures: enrichment_main.{pdf,png}  (GTEx tissues, Siletti superclusters, Zeisel L4, HMBA subclasses)
         enrichment_clusters.{pdf,png} (top 20 of Siletti clusters, Zeisel L5, HMBA groups; GTEx tissue sites)
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WORK, OUT, FIG = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

DATASETS = {  # name: (description, level, primary?)
    "gtex_tissue": ("GTEx v11 bulk tissues", "tissue (SMTS)", True),
    "gtex_subtissue": ("GTEx v11 bulk tissue sites", "tissue site (SMTSD)", False),
    "siletti_super": ("Siletti 2023 adult human brain (snRNA-seq)", "supercluster", True),
    "siletti_cluster": ("Siletti 2023 adult human brain (snRNA-seq)", "cluster", False),
    "zeisel_L4": ("Zeisel 2018 mouse nervous system (scRNA-seq)", "level 4", True),
    "zeisel_L5": ("Zeisel 2018 mouse nervous system (scRNA-seq)", "level 5 (>= 20 cells)", False),
    "hmba_subclass": ("Allen HMBA human basal ganglia (exploratory)", "subclass", True),
    "hmba_group": ("Allen HMBA human basal ganglia (exploratory)", "group", False),
    # not in PGC-MDD 2025
    "yao_class": ("Yao 2023 Allen whole mouse brain (scRNA-seq)", "class", True),
    "yao_subclass": ("Yao 2023 Allen whole mouse brain (scRNA-seq)", "subclass (>= 20 cells)", False),
    "catlas_subclass": ("CATLAS human brain open chromatin, Li 2023 (snATAC-seq; S-LDSC only, "
                        "control: all cCREs)", "subclass (>= 1,000 cCREs)", True),
}
MAGMA_GWAS = {"AoU_PAU2_AUD_EUR": "EUR meta", "AoU_PAU2_AUD_cross_noSAS": "cross-ancestry meta (no SAS)",
              "PAU2_AUD_EUR": "PAU2 EUR alone"}
SLDSC_GWAS = {"META_AUD_EUR": "EUR meta", "PAU2_AUD_EUR": "PAU2 EUR alone", "AoU_AUD_EUR": "AoU EUR alone"}

rows = []
for ds, (desc, level, _) in DATASETS.items():
    codes = pd.read_csv(WORK / "annot" / ds / "codes.tsv", sep="\t")
    codes["label"] = codes["label"].fillna(codes["type"])
    for g, gl in MAGMA_GWAS.items():
        f = WORK / "magma_sets" / f"{g}.{ds}.gsa.out"
        if not f.exists():
            continue
        m = pd.read_csv(f, sep=r"\s+", comment="#")
        m = m.rename(columns={"VARIABLE": "code", "NGENES": "n_genes", "BETA": "estimate", "SE": "se", "P": "p"})
        m["method"], m["gwas"], m["gwas_label"] = "MAGMA", g, gl
        m["z"] = norm.isf(m["p"])                      # one-sided P -> Z
        rows.append(m[["code", "method", "gwas", "gwas_label", "n_genes", "estimate", "se", "z", "p"]].assign(dataset=ds))
    for g, gl in SLDSC_GWAS.items():
        f = WORK / "sldsc" / f"{g}.{ds}.cell_type_results.txt"
        if not f.exists():
            continue
        s = pd.read_csv(f, sep="\t").rename(columns={"Name": "code", "Coefficient": "estimate",
                                                     "Coefficient_std_error": "se", "Coefficient_P_value": "p"})
        s["method"], s["gwas"], s["gwas_label"] = "S-LDSC", g, gl
        s["z"] = s["estimate"] / s["se"]
        s["n_genes"] = np.nan
        rows.append(s[["code", "method", "gwas", "gwas_label", "n_genes", "estimate", "se", "z", "p"]].assign(dataset=ds))
d = pd.concat(rows, ignore_index=True)
d["q"] = d.groupby(["dataset", "method", "gwas"])["p"].transform(lambda p: false_discovery_control(p.clip(1e-300, 1)))
lab = pd.concat([pd.read_csv(WORK / "annot" / ds / "codes.tsv", sep="\t").assign(dataset=ds) for ds in DATASETS])
lab["label"] = lab["label"].fillna(lab["type"])
if "tested" in lab.columns:                            # CATLAS: subclasses with < 1,000 cCREs were not tested
    lab = lab[lab["tested"].fillna(True).astype(bool)]
lab = lab.reindex(columns=list(dict.fromkeys(list(lab.columns) + ["n", "n_genes_universe", "n_top10",
                                                                   "n_genes_in_magma_set", "n_cCREs"])))
lab["n"] = lab["n"].fillna(lab["n_cCREs"])            # CATLAS: n = number of cCREs
d = d.merge(lab[["dataset", "code", "type", "label", "n", "n_genes_universe", "n_top10", "n_genes_in_magma_set",
                 "prop_snps_annotated"]], on=["dataset", "code"], how="left")
d["dataset_description"] = d["dataset"].map(lambda x: DATASETS[x][0])
d["level"] = d["dataset"].map(lambda x: DATASETS[x][1])
cols = ["dataset", "dataset_description", "level", "code", "type", "label", "n", "method", "gwas", "gwas_label",
        "n_genes", "estimate", "se", "z", "p", "q", "n_genes_universe", "n_top10", "n_genes_in_magma_set", "prop_snps_annotated"]
d = d[cols].sort_values(["dataset", "method", "gwas", "p"])
d.to_csv(OUT / "enrichment_long.tsv", sep="\t", index=False, float_format="%.4g")

# wide primary table
def pick(method, gwas, pre):
    x = d[(d["method"] == method) & (d["gwas"] == gwas)][["dataset", "code", "estimate", "se", "p", "q"]]
    return x.rename(columns={c: f"{pre}_{c}" for c in ["estimate", "se", "p", "q"]})
w = lab[["dataset", "code", "type", "label", "n", "prop_snps_annotated"]].copy()
for method, gwas, pre in [("S-LDSC", "META_AUD_EUR", "sldsc_eur"), ("MAGMA", "AoU_PAU2_AUD_EUR", "magma_eur"),
                          ("MAGMA", "AoU_PAU2_AUD_cross_noSAS", "magma_cross"), ("S-LDSC", "PAU2_AUD_EUR", "sldsc_pau2"),
                          ("MAGMA", "PAU2_AUD_EUR", "magma_pau2"), ("S-LDSC", "AoU_AUD_EUR", "sldsc_aou")]:
    w = w.merge(pick(method, gwas, pre), on=["dataset", "code"], how="left")
w["sig_eur_either"] = (w["sldsc_eur_q"] < 0.05) | (w["magma_eur_q"] < 0.05)
w["sig_eur_both"] = (w["sldsc_eur_q"] < 0.05) & (w["magma_eur_q"] < 0.05)
w["min_p_eur"] = w[["sldsc_eur_p", "magma_eur_p"]].min(axis=1)
w = w.sort_values(["dataset", "min_p_eur"])
w.to_csv(OUT / "enrichment_primary.tsv", sep="\t", index=False, float_format="%.4g")
w[w["sig_eur_either"]].to_csv(OUT / "enrichment_significant.tsv", sep="\t", index=False, float_format="%.4g")

# console summary
for ds in DATASETS:
    x = w[w["dataset"] == ds]
    print(f"== {ds} ({len(x)} types): S-LDSC q<0.05 {int((x.sldsc_eur_q < 0.05).sum())}, MAGMA q<0.05 "
          f"{int((x.magma_eur_q < 0.05).sum())}, both {int(x.sig_eur_both.sum())}; cross MAGMA q<0.05 "
          f"{int((x.magma_cross_q < 0.05).sum())}; PAU2 S-LDSC {int((x.sldsc_pau2_q < 0.05).sum())}, "
          f"PAU2 MAGMA {int((x.magma_pau2_q < 0.05).sum())}, AoU S-LDSC {int((x.sldsc_aou_q < 0.05).sum())}")
    print(x.head(6)[["label", "sldsc_eur_p", "sldsc_eur_q", "magma_eur_p", "magma_eur_q", "magma_cross_p",
                     "sldsc_pau2_p", "sldsc_aou_p"]].to_string(index=False))

# ---------------- figures ----------------
# Reference palette (dataviz skill): categorical slot 1 blue = S-LDSC, slot 2 orange = MAGMA; filled = FDR q < 0.05,
# open = not significant. Text in neutral ink; one x-axis (-log10 P) per panel.
C = {"S-LDSC": "#2a78d6", "MAGMA": "#eb6834"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({"font.family": "sans-serif", "font.size": 7, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK, "axes.linewidth": 0.6, "pdf.fonttype": 42})


ABBR = [  # CATLAS subclass names (Li 2023 Table S4) are long sentences
    (r"Intratelencephalic projecting neurons", "IT neurons"), (r"Extratelencephalic projecting neurons", "ET neurons"),
    (r"GABAergic(-like)? neurons", r"GABA\1"), (r"Glutamatergic neurons", "Glut"), (r"projection neurons", "proj."),
    (r"cortical layer ", "L"), (r"Oligodendrocytes precursor cells", "OPC"), (r" from ", ", "),
    (r"^(\w+): (\1)\b", r"\1"),
]


def short(s, n=46, abbr=False):
    for a, b in (ABBR if abbr else []):
        s = re.sub(a, b, s)
    return s if len(s) <= n else s[: n - 1] + "…"


def panel(ax, ds, title, top=None):
    x = w[w["dataset"] == ds].copy()
    x["minp"] = x[["sldsc_eur_p", "magma_eur_p"]].min(axis=1)
    x = x.sort_values("minp")
    if top:
        x = x.head(top)
    x = x.iloc[::-1]
    y = np.arange(len(x))
    for k, (meth, pre, dy) in enumerate([("S-LDSC", "sldsc_eur", 0.17), ("MAGMA", "magma_eur", -0.17)]):
        lp = -np.log10(x[f"{pre}_p"].clip(lower=1e-300))
        sig = x[f"{pre}_q"] < 0.05
        ax.scatter(lp[sig], y[sig.values] + dy, s=16, color=C[meth], edgecolor="white", linewidth=0.6, zorder=3,
                   label=f"{meth}, FDR < 0.05")
        ax.scatter(lp[~sig], y[~sig.values] + dy, s=14, facecolor="white", edgecolor=C[meth], linewidth=1.0, zorder=3,
                   label=f"{meth}, n.s.")
    ax.set_yticks(y)
    ax.set_yticklabels([short(s, abbr=ds.startswith("catlas")) for s in x["label"]])
    ax.set_ylim(-0.7, len(x) - 0.3)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.set_xlabel("−log$_{10}$ P (one-sided)")
    ax.set_title(title, loc="left", fontsize=7.5, color=INK, fontweight="bold")
    ax.set_xlim(left=0)


def figure(specs, name, height):
    fig, axes = plt.subplots(1, len(specs), figsize=(7.2, height))
    for ax, (ds, title, top) in zip(np.atleast_1d(axes), specs):
        panel(ax, ds, title, top)
    h, l = np.atleast_1d(axes)[0].get_legend_handles_labels()
    order = [l.index(s) for s in ["S-LDSC, FDR < 0.05", "S-LDSC, n.s.", "MAGMA, FDR < 0.05", "MAGMA, n.s."] if s in l]
    fig.legend([h[i] for i in order], [l[i] for i in order], loc="lower center", ncol=4, frameon=False,
               fontsize=7, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.04, 1, 1), w_pad=1.0)
    for ext in ["pdf", "png"]:
        fig.savefig(FIG / f"{name}.{ext}", dpi=300)
    plt.close(fig)


figure([("gtex_tissue", "a  GTEx v11 tissues", None), ("siletti_super", "b  Human brain superclusters", None)],
       "enrichment_main_ab", 4.6)
figure([("zeisel_L4", "c  Mouse nervous system, level 4", None), ("hmba_subclass", "d  Basal ganglia (HMBA)", None)],
       "enrichment_main_cd", 5.6)
figure([("gtex_subtissue", "GTEx v11 tissue sites (top 20)", 20), ("siletti_cluster", "Human brain clusters (top 20)", 20)],
       "enrichment_fine_ab", 3.8)
figure([("zeisel_L5", "Mouse level 5 (top 20)", 20), ("hmba_group", "Basal ganglia groups (top 20)", 20)],
       "enrichment_fine_cd", 3.8)
# Allen whole mouse brain (Yao 2023) and CATLAS human brain open chromatin (Li 2023)
figure([("yao_class", "e  Mouse whole brain classes (Yao 2023)", None),
        ("catlas_subclass", "f  Open chromatin (CATLAS)", None)], "enrichment_main_ef", 6.4)
figure([("yao_subclass", "Mouse whole brain subclasses (top 20)", 20)], "enrichment_fine_e", 3.8)

# agreement: S-LDSC Z vs MAGMA Z (EUR) per dataset; meta vs PAU2-alone S-LDSC Z
ag = []
for ds in DATASETS:
    x = w[w["dataset"] == ds]
    zs = x["sldsc_eur_estimate"] / x["sldsc_eur_se"]
    zm = pd.Series(norm.isf(x["magma_eur_p"]), index=x.index)   # newer scipy returns an ndarray
    zp = x["sldsc_pau2_estimate"] / x["sldsc_pau2_se"]
    za = x["sldsc_aou_estimate"] / x["sldsc_aou_se"]
    zc = pd.Series(norm.isf(x["magma_cross_p"]), index=x.index)
    ag.append({"dataset": ds, "n_types": len(x),   # CATLAS: S-LDSC only, MAGMA columns NaN
               "r_sldsc_vs_magma_EUR": np.corrcoef(zs, zm)[0, 1] if zs.notna().all() and zm.notna().all() else np.nan,
               "r_sldsc_meta_vs_pau2": np.corrcoef(zs, zp)[0, 1] if zp.notna().all() else np.nan,
               "r_sldsc_meta_vs_aou": np.corrcoef(zs, za)[0, 1] if za.notna().all() else np.nan,
               "r_magma_eur_vs_cross": np.corrcoef(zm, zc)[0, 1] if zc.notna().all() else np.nan})
ag = pd.DataFrame(ag)
ag.to_csv(OUT / "enrichment_agreement.tsv", sep="\t", index=False, float_format="%.3f")
print(ag.to_string(index=False))
