#!/usr/bin/env python3
"""
Merge, check and compare Meta-SAIGE output (RV_meta_GC.R), one phenotype per call. Needs gene_based_qc.py and
saige_gene_qc.py in the same directory.

Meta-SAIGE writes one file per chromosome: CHR GENE Group Pval MAC '#Rare Variants' '#Ultra Rare Variants'
'P-value of Collapsed Ultra Rare'. Group = <annotation>_<max MAF> (annotations joined by '_', e.g.
lof_spliceai_revel_0.01) or 'Cauchy'. Pval is the SKAT-O P value of the meta-analysis.

The Meta-SAIGE run (workbench notebook 08) adds a union mask (--drop-masks, default lof_spliceai_missense_synonymous_revel_indel):
Meta-SAIGE loads each gene through the widest mask and subsets the others from it, so without the union the masks
outside lof_spliceai_revel (missense, synonymous, indel) would be empty. The union mask and Meta-SAIGE's own Cauchy
row (which includes the union and the synonymous mask) are dropped here; the gene-level Cauchy is recomputed over the
functional masks (synonymous excluded: it is the negative control).

Checks: chromosomes present, genes per chromosome (vs the group file with --groupfile-dir), missing P, lambda per
mask x MAF, synonymous mask, significant genes (SKAT-O and Cauchy P < 2.5e-7), and agreement with
  --compare LABEL=FILE  SAIGE-GENE+ or REGENIE merged file (e.g. the pooled run; SKAT-O, 0.01).

Outputs (<out>_*): _all.tsv.gz (merged rows kept), _cauchy.tsv.gz (gene-level), _lambda.tsv, _top.tsv (P < 1e-4;
MAC 1-20 written "<=20"), _qq_SKATO.png, _manhattan.png (with --positions), _vs_<LABEL>.tsv/.png.

Usage:
  python meta_saige_collect.py --in 'meta_saige/meta_saige_AUD_*_chr*.txt' --out gene_meta/meta_saige_AUD \
      --positions <merged regenie>.regenie.gz --compare REGENIE_trans=<trans>.regenie.gz
"""
import argparse
import glob
import gzip
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # companion scripts, also under python -I
from gene_based_meta import cauchy
from gene_based_qc import CONTROLS, JOINT_P, QUANTILES, lam, manhattan, qq_plots
from saige_gene_qc import canon_bin, canon_mask, mask_counts, read_saige, regenie_long

UNION = "lof_spliceai_missense_synonymous_revel_indel"


def read_meta_saige(paths):
    parts = []
    for p in paths:
        d = pd.read_csv(p, sep="\t", na_values=["NA"])
        d["file"] = os.path.basename(p)
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    d = d.rename(columns={"#Rare Variants": "n_rare", "#Ultra Rare Variants": "n_ultra_rare",
                          "P-value of Collapsed Ultra Rare": "P_collapsed_urv", "GENE": "gene", "Pval": "P",
                          "MAC": "mac"})
    grp = d["Group"].astype(str)
    is_c = grp == "Cauchy"
    d["anno"] = np.where(is_c, "cauchy", grp.str.rsplit("_", n=1).str[0])
    d["bin"] = np.where(is_c, "all", grp.str.rsplit("_", n=1).str[-1].map(canon_bin))
    d["gene"] = d["gene"].astype(str).str.split(".").str[0]
    for c in ["P", "mac", "n_rare", "n_ultra_rare", "P_collapsed_urv"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    return d


def compare(m, label, path, stem):
    """Meta-SAIGE SKAT-O vs SAIGE-GENE+ SKAT-O (all bins) or REGENIE ADD-SKATO (0.01 bin)."""
    with open(path, "rb") as f:
        is_gz = f.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rt") if is_gz else open(path)) as f:
        first = f.readline()
    if first.startswith("##") or first.startswith("CHROM"):
        o = regenie_long(path)
    else:
        o = read_saige(path)
        o = o[o["mask"] != "cauchy"]
    o = o[o["TEST"] == "ADD-SKATO"][["gene", "mask", "bin", "P"]]
    x = m.merge(o, on=["gene", "mask", "bin"], suffixes=("", "_other"))
    x = x[(x["P"] > 0) & (x["P_other"] > 0)]
    x["lp"], x["lp_other"] = -np.log10(x["P"]), -np.log10(x["P_other"])
    rows = [dict(mask=mk, bin=b, n=len(g), pearson_r=pearsonr(g["lp"], g["lp_other"])[0],
                 spearman_r=spearmanr(g["lp"], g["lp_other"])[0],
                 median_abs_diff_log10p=np.median(np.abs(g["lp"] - g["lp_other"])),
                 n_p1e4_meta=int((g["P"] < 1e-4).sum()), n_p1e4_other=int((g["P_other"] < 1e-4).sum()))
            for (mk, b), g in x.groupby(["mask", "bin"]) if len(g) > 20]
    out = pd.DataFrame(rows)
    out.to_csv(f"{stem}_vs_{label}.tsv", sep="\t", index=False, float_format="%.3f")
    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.scatter(x["lp_other"], x["lp"], s=2, alpha=0.4, linewidths=0, rasterized=True)
    lim = max(x["lp"].max(), x["lp_other"].max(), 1) * 1.05
    ax.plot([0, lim], [0, lim], color="0.4", lw=0.8)
    ax.set_xlabel(f"{label} SKAT-O −log10 P")
    ax.set_ylabel("Meta-SAIGE SKAT-O −log10 P")
    ax.set_title(f"{len(x):,} gene-mask rows")
    fig.tight_layout()
    fig.savefig(f"{stem}_vs_{label}.png", dpi=150)
    plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inputs", nargs="+", required=True, help="per-chromosome files or glob patterns")
    ap.add_argument("--out", required=True)
    ap.add_argument("--drop-masks", nargs="*", default=[UNION])
    ap.add_argument("--groupfile-dir", help="directory with Meta-SAIGE group files group_chr<c>.txt (gene counts)")
    ap.add_argument("--positions", help="any merged REGENIE file, for gene positions")
    ap.add_argument("--compare", nargs="*", default=[], help="LABEL=FILE (SAIGE-GENE+ or REGENIE merged file)")
    ap.add_argument("--gene-map", help="TSV with gene_id and symbol")
    ap.add_argument("--min-mac", type=float, default=10, help="flag rows with total MAC below this")
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    sym = dict(CONTROLS)
    if a.gene_map:
        gm = pd.read_csv(a.gene_map, sep="\t", dtype=str)
        sym.update(dict(zip(gm["gene_id"].str.split(".").str[0], gm["symbol"])))

    paths = sorted({p for pat in a.inputs for p in (glob.glob(pat) or [pat])})
    d = read_meta_saige(paths)
    chroms = sorted(d["CHR"].astype(str).str.replace("chr", "").unique(), key=lambda c: int(c) if c.isdigit() else 99)
    print(f"{len(paths)} files; chromosomes: {', '.join(chroms)}")
    missing = [str(c) for c in range(1, 23) if str(c) not in chroms]
    if missing:
        print(f"WARNING: no output for chromosome(s) {', '.join(missing)}")
    if a.groupfile_dir:
        for c in chroms:
            gf = os.path.join(a.groupfile_dir, f"group_chr{c}.txt")
            if os.path.exists(gf):
                with open(gf) as f:
                    n_gf = sum(1 for line in f if line.split(" ", 2)[1:2] == ["var"])
                n_out = d.loc[d["CHR"].astype(str).str.replace("chr", "") == c, "gene"].nunique()
                flag = "" if n_out >= 0.95 * n_gf else "   <-- fewer genes than in the group file"
                print(f"  chr{c}: {n_out:,} genes in output / {n_gf:,} in group file{flag}")

    dup = d.duplicated(["gene", "Group"]).sum()
    if dup:
        print(f"WARNING: {dup} duplicated gene x group rows (chromosome run twice?); keeping the first")
        d = d.drop_duplicates(["gene", "Group"])
    d = d[~d["anno"].isin(a.drop_masks + ["cauchy"])].copy()
    d["mask"] = d["anno"].map(canon_mask)
    print(f"rows {len(d):,}; genes {d['gene'].nunique():,}; P missing {int(d['P'].isna().sum()):,}")
    d = d[d["P"].notna()].copy()
    d["P"] = d["P"].clip(lower=1e-300)
    d["TEST"] = "SKATO"
    d["symbol"] = d["gene"].map(sym).fillna("")

    func = d[d["mask"] != "synonymous"]
    cg = func.groupby(["CHR", "gene"])["P"].apply(lambda p: cauchy(p.values, np.ones(len(p)))).reset_index()
    best = func.sort_values("P").drop_duplicates("gene").set_index("gene")[["mask", "bin", "P", "mac"]]
    cg = cg.join(best.add_suffix("_best_mask"), on="gene")
    cg["symbol"] = cg["gene"].map(sym).fillna("")
    cg.to_csv(f"{a.out}_cauchy.tsv.gz", sep="\t", index=False, float_format="%.6g")
    d.drop(columns=["file", "anno"]).to_csv(f"{a.out}_all.tsv.gz", sep="\t", index=False, float_format="%.6g")

    lt = pd.DataFrame([dict(mask=m, bin=b, n=len(g), **{f"lambda_{q}": lam(g["P"].values, q) for q in QUANTILES})
                       for (m, b), g in d.groupby(["mask", "bin"])]
                      + [dict(mask="cauchy (functional masks)", bin="all", n=len(cg),
                              **{f"lambda_{q}": lam(cg["P"].values, q) for q in QUANTILES})])
    lt.to_csv(f"{a.out}_lambda.tsv", sep="\t", index=False, float_format="%.3f")
    print("lambda at 0.5 / 0.01 per mask x max MAF:")
    print(lt.set_index(["mask", "bin"])[["n", "lambda_0.5", "lambda_0.01"]].round(2).to_string())

    sig = d[d["P"] < JOINT_P]
    print(f"significant gene-mask rows (P < {JOINT_P:g}): {len(sig)} in {sig['gene'].nunique()} genes; "
          f"MAC >= {a.min_mac:g}: {int((sig['mac'] >= a.min_mac).sum())}; synonymous: {int((sig['mask'] == 'synonymous').sum())}")
    print(f"genes with Cauchy P < {JOINT_P:g}: {int((cg['P'] < JOINT_P).sum())}")
    top = d[d["P"] < 1e-4].sort_values("P")
    cols = ["CHR", "symbol", "gene", "mask", "bin", "P", "mac", "n_rare", "n_ultra_rare", "P_collapsed_urv"]
    mask_counts(top[cols], ["mac"]).to_csv(f"{a.out}_top.tsv", sep="\t", index=False)
    print(f"rows with P < 1e-4: {len(top)}; best 15:")
    print(mask_counts(top[cols], ["mac"]).head(15).to_string(index=False))

    qq_plots(d, a.out)
    if a.positions:
        pos = regenie_long(a.positions).groupby("gene")[["CHROM", "GENPOS"]].first()
        dm = d.join(pos, on="gene", how="inner")
        if len(dm):
            manhattan(dm, a.out, sym)
    for item in a.compare:
        label, path = item.split("=", 1)
        out = compare(d, label, path, a.out)
        print(f"Meta-SAIGE vs {label} (SKAT-O, Pearson r of -log10 P):")
        if len(out):
            print(out.round(3).to_string(index=False))
    print(f"written: {a.out}_*")


if __name__ == "__main__":
    main()
