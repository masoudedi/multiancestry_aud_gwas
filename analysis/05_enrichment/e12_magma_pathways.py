#!/usr/bin/env python3
"""
E12. Genome-wide pathway analysis: MAGMA competitive gene-set analysis of MSigDB 2026.2 gene sets.

Gene sets: GO biological process, cellular component and molecular function (C5) and the canonical pathways of C2
(Reactome, KEGG legacy and MEDICUS, WikiPathways, BioCarta, PID), Entrez IDs (E11).
Gene results: the MAGMA gene analysis of the tissue / cell-type enrichment (E01: MAF >= 1 %, 35 kb up / 10 kb down,
1000G EUR, NCBI37.3, SNP-wise mean), i.e. the meta-analysis Z scores as computed, as for every genome-wide method
(Methods). MAGMA defaults: one-sided competitive test, conditioned on gene size, density, sample size, inverse MAC and
their logs; gene-gene correlations from the .genes.raw file.
Tested: sets with 10-1,000 genes in the analysis; Benjamini-Hochberg FDR within each collection (GO:BP, GO:CC, GO:MF,
CP) and GWAS; Bonferroni over all sets tested in a GWAS as a second flag.
Sensitivity (leave-one-locus-out): the genes of every set with FDR < 0.05 are grouped into loci (single linkage, genes
< 1 Mb apart on a chromosome); each locus containing a gene with MAGMA P < 1e-3 is removed in turn and the set tested
again. The largest P over these runs, and the locus giving it, show whether a set is carried by one locus (e.g. the
chr4 ADH cluster).

  e12_magma_pathways.py <gwas name> [<gwas name> ...]     names as in E01 (AoU_PAU2_AUD_EUR, AoU_PAU2_AUD_cross_noSAS)
Outputs: results/enrichment/pathways/magma_pathways.tsv (all tested sets, both GWAS),
         magma_pathways_significant.tsv (FDR < 0.05, with the leave-one-locus-out P); MAGMA files in
         $EN_WORK/pathways/magma/.
Usage (repo root): python -I analysis/05_enrichment/e12_magma_pathways.py \
    AoU_PAU2_AUD_EUR AoU_PAU2_AUD_cross_noSAS
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

FM_RES = os.environ.get("FM_RES", "resources/finemapping")
MAGMA = os.environ.get("MAGMA", "magma")
GENE_LOC = f"{FM_RES}/magma/NCBI37.3/NCBI37.3.gene.loc"
EN_WORK = os.environ.get("EN_WORK", "work/enrichment")
MSIG = os.environ.get("EN_RES", "resources/enrichment") + "/pathways/msigdb_2026.2.Hs"
WORK = f"{EN_WORK}/pathways/magma"
OUT = "results/enrichment/pathways"
COLL = {"GO:BP": "c5.go.bp", "GO:CC": "c5.go.cc", "GO:MF": "c5.go.mf", "CP": "c2.cp"}
MIN_G, MAX_G, GAP, LOCUS_P = 10, 1000, 1_000_000, 1e-3
os.makedirs(WORK, exist_ok=True)
os.makedirs(OUT, exist_ok=True)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def read_gmt(path):
    sets = {}
    for ln in open(path):
        f = ln.rstrip("\n").split("\t")
        sets[f[0]] = [g for g in f[2:] if g]
    return sets


def write_sets(sets, path):
    with open(path, "w") as fh:
        for k, g in sets.items():
            fh.write(k + " " + " ".join(g) + "\n")


def run_magma(raw, set_file, prefix):
    subprocess.run([MAGMA, "--gene-results", raw, "--set-annot", set_file, "--out", prefix],
                   check=True, stdout=subprocess.DEVNULL)
    g = pd.read_csv(f"{prefix}.gsa.out", sep=r"\s+", comment="#")
    if "FULL_NAME" not in g:
        g["FULL_NAME"] = g["VARIABLE"]
    return g


# gene sets (one file for all collections; FDR within collection afterwards)
sets, coll_of = {}, {}
for c, f in COLL.items():
    s = read_gmt(f"{MSIG}/{f}.v2026.2.Hs.entrez.gmt")
    sets.update(s)
    coll_of.update({k: c for k in s})
set_file = f"{WORK}/msigdb_2026.2_go_cp.sets.txt"
write_sets(sets, set_file)
print(f"gene sets: {len(sets):,} ({', '.join(f'{c} {sum(v == c for v in coll_of.values()):,}' for c in COLL)})", flush=True)

sym = pd.read_csv(GENE_LOC, sep="\t", header=None, usecols=[0, 5], names=["GENE", "SYMBOL"]).set_index("GENE").SYMBOL
allres, sig = [], []
for name in sys.argv[1:]:
    raw = f"{EN_WORK}/magma/{name}.maf01.genes.raw"
    gout = pd.read_csv(f"{EN_WORK}/magma/{name}.maf01.genes.out", sep=r"\s+")
    gout["SYMBOL"] = gout.GENE.map(sym)
    bonf_gene = 0.05 / len(gout)
    prefix = f"{WORK}/{name}.msigdb_go_cp"
    g = run_magma(raw, set_file, prefix)
    g["collection"] = g.FULL_NAME.map(coll_of)
    g = g[(g.NGENES >= MIN_G) & (g.NGENES <= MAX_G)].copy()
    g["FDR"] = np.nan
    for c in COLL:
        m = g.collection == c
        g.loc[m, "FDR"] = bh(g.loc[m, "P"])
    g["P_bonferroni_all"] = np.minimum(g.P * len(g), 1)
    g.insert(0, "gwas", name)
    print(f"{name}: {len(g):,} sets tested (genes in analysis {len(gout):,}); FDR < 0.05: "
          + ", ".join(f"{c} {int(((g.collection == c) & (g.FDR < 0.05)).sum())}" for c in COLL)
          + f"; Bonferroni (all) {int((g.P_bonferroni_all < 0.05).sum())}", flush=True)

    # leave-one-locus-out for sets with FDR < 0.05
    s = g[g.FDR < 0.05].copy()
    gi = gout.set_index("GENE")
    mod, info, loci = {}, {}, {}
    for i, full in enumerate(s.FULL_NAME):
        genes = [int(x) for x in sets[full] if x.isdigit() and int(x) in gi.index]
        sub = gi.loc[genes].sort_values(["CHR", "START"]).copy()
        lab, k, chr_, end = [], -1, None, -1
        for c, st, sp in zip(sub.CHR, sub.START, sub.STOP):
            if c != chr_ or st > end + GAP:
                k += 1
                chr_, end = c, sp
            end = max(end, sp)
            lab.append(k)
        sub["locus"] = lab
        hit = sub[sub.P < LOCUS_P].locus.unique()
        top = sub.loc[sub.ZSTAT.idxmax()]
        sigg = sub[sub.P < bonf_gene].sort_values("P")
        info[full] = dict(top_gene=top.SYMBOL, top_gene_P=top.P, n_set_genes_bonferroni=len(sigg),
                          set_genes_bonferroni=",".join(sigg.SYMBOL.astype(str)), n_loci_gene_P_1e3=len(hit))
        for h in hit:
            key = f"S{i}_L{h}"
            mod[key] = [str(x) for x in sub[sub.locus != h].index]
            loci[key] = (full, ",".join(sub[sub.locus == h].SYMBOL.astype(str)))
    if mod:
        mf = f"{WORK}/{name}.lolo_sets.txt"
        write_sets(mod, mf)
        lo = run_magma(raw, mf, f"{WORK}/{name}.lolo")
        lo["set"] = lo.FULL_NAME.map(lambda x: loci[x][0])
        lo["locus_genes"] = lo.FULL_NAME.map(lambda x: loci[x][1])
        lo.to_csv(f"{WORK}/{name}.lolo_results.tsv", sep="\t", index=False)
        worst = lo.sort_values("P").groupby("set").tail(1).set_index("set")
        for full in s.FULL_NAME:
            if full in worst.index:
                r = worst.loc[full]
                info[full].update(P_max_leave_one_locus_out=float(r.P), locus_giving_max_P=r.locus_genes)
        s = s.join(pd.DataFrame.from_dict(info, orient="index"), on="FULL_NAME")
    sig.append(s)
    allres.append(g)

cols = ["gwas", "collection", "FULL_NAME", "NGENES", "BETA", "BETA_STD", "SE", "P", "FDR", "P_bonferroni_all"]
a = pd.concat(allres)[cols].sort_values(["gwas", "P"])
a.to_csv(f"{OUT}/magma_pathways.tsv", sep="\t", index=False, float_format="%.4g")
s = pd.concat(sig)
s = s[cols + [c for c in s.columns if c not in cols and c not in ("VARIABLE", "TYPE")]].sort_values(["gwas", "P"])
s.to_csv(f"{OUT}/magma_pathways_significant.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 60)
s["locus_giving_max_P"] = s.locus_giving_max_P.str.slice(0, 40)
print(s[["gwas", "collection", "FULL_NAME", "NGENES", "P", "FDR", "n_loci_gene_P_1e3", "P_max_leave_one_locus_out",
         "locus_giving_max_P"]].to_string(index=False))
