#!/usr/bin/env python3
"""
E13. Over-representation analysis (ORA) of the prioritised AUD genes, as PGC-MDD 2025 did with SynGO for its
high-confidence genes. Descriptive: the gene lists are short and FLAMES includes PoPS, whose gene features include
pathway membership, so the genome-wide MAGMA test (E12) is the primary pathway analysis.

Gene lists (credible sets in regions with a locus significant after the overlap correction, finemap_regions_corrected.tsv
of overlap_corrected_primary.py; EUR, AFR and EAS gene calls of results/finemapping/S17W_gene_calls.tsv):
  assigned           every assigned gene (gene_call; "ALDH2/BRAP" counts both genes)
  assigned_no_flames assigned genes with evidence other than FLAMES (bases 1, 2, 3, 5; drops "4 FLAMES only")
  high_confidence    PGC-MDD high-confidence genes (criteria a-c) of the same credible sets
Gene sets and tests:
  SynGO 1.3, as the SynGO portal: each term holds the genes annotated to it or to any descendant; background = the
    portal's "brain expressed" set (expressed in any GTEx v7 brain tissue; HGNC IDs); input genes outside the
    background are dropped; one-sided Fisher exact test with the portal's table (m11 = input genes in the term,
    m21 = background genes in the term, m12 / m22 = the rest of the input / background); terms with >= 3 input genes;
    FDR on the most specific term of each "gene cluster" (identical set of input genes), within CC and BP.
  MSigDB 2026.2 GO BP / CC / MF and canonical pathways (C2:CP), Entrez IDs: background = HGNC protein-coding genes with
    an Entrez ID that are in at least one set of the collection; sets with 10-1,000 background genes; one-sided
    hypergeometric test; Benjamini-Hochberg FDR within collection and list (all sets of the size range counted).
Outputs: results/enrichment/pathways/ora_gene_lists.tsv, ora_syngo.tsv, ora_msigdb.tsv (all tested terms).
Usage (repo root): python -I analysis/05_enrichment/e13_ora_prioritised_genes.py
"""
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom

R = os.environ.get("EN_RES", "resources/enrichment") + "/pathways"
OUT = "results/enrichment/pathways"
CP = "results/ldsc/aou_ld/corrected_primary"
COLL = {"GO:BP": "c5.go.bp", "GO:CC": "c5.go.cc", "GO:MF": "c5.go.mf", "CP": "c2.cp"}
MIN_G, MAX_G, SYNGO_MIN = 10, 1000, 3
os.makedirs(OUT, exist_ok=True)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


# ---- HGNC: symbol -> HGNC ID / Entrez ------------------------------------------------------------------------------
h = pd.read_csv(f"{R}/hgnc/hgnc_complete_set.txt", sep="\t", low_memory=False,
                usecols=["hgnc_id", "symbol", "locus_group", "entrez_id", "prev_symbol", "alias_symbol"])
cur = dict(zip(h.symbol, h.hgnc_id))
alt = {}
for col in ["prev_symbol", "alias_symbol"]:
    for hid, v in zip(h.hgnc_id, h[col]):
        for s in str(v).split("|"):
            if s and s != "nan":
                alt.setdefault(s, set()).add(hid)
ent = dict(zip(h.hgnc_id, h.entrez_id))
sym_of = dict(zip(h.hgnc_id, h.symbol))


def to_hgnc(s):
    if s in cur:
        return cur[s]
    a = alt.get(s, set())
    return next(iter(a)) if len(a) == 1 else None


# ---- gene lists ----------------------------------------------------------------------------------------------------
gc = pd.read_csv("results/finemapping/S17W_gene_calls.tsv", sep="\t").fillna("")
fr = pd.read_csv(f"{CP}/finemap_regions_corrected.tsv", sep="\t")
kept = {(a, r.region_id): r[f"kept_{a}"] for _, r in fr.iterrows() for a in ["EUR", "AFR", "EAS"]}
gc["region_kept"] = [kept.get((a, rid)) for a, rid in zip(gc.ancestry, gc.region_id)]
y = gc[(gc.call_basis != "no credible set") & (gc.region_kept == True)]


def split(v, sep=r"[/,;]"):
    return [x.strip().split(" ")[0] for x in pd.Series([v]).str.split(sep, regex=True)[0] if x.strip()]


lists = {
    "assigned": sorted({g for v in y.gene_call for g in split(v)}),
    "assigned_no_flames": sorted({g for v, b in zip(y.gene_call, y.call_basis) if not b.startswith("4") for g in split(v)}),
    "high_confidence": sorted({g for v in y.pgc_high_confidence for g in split(v)}),
}
rows = []
for k, gl in lists.items():
    for g in gl:
        hid = to_hgnc(g)
        rows.append(dict(list=k, symbol=g, hgnc_id=hid, entrez_id=ent.get(hid), locus_group=
                         h.set_index("hgnc_id").locus_group.get(hid) if hid else None))
L = pd.DataFrame(rows)
print("gene lists (EUR sets in kept regions: "
      f"{int(((y.ancestry == 'EUR')).sum())}; AFR/EAS {int((y.ancestry != 'EUR').sum())}):")
for k in lists:
    z = L[L.list == k]
    print(f"  {k}: {len(z)} genes; unmapped {list(z[z.hgnc_id.isna()].symbol)}; not protein-coding "
          f"{list(z[z.locus_group != 'protein-coding gene'].symbol)}")

# ---- SynGO ---------------------------------------------------------------------------------------------------------
onto = pd.read_excel(f"{R}/syngo1.3/complete/ontologies.xlsx")
ann = pd.read_excel(f"{R}/syngo1.3/complete/annotations.xlsx")
bg = set(json.load(open(f"{R}/syngo1.3/background_brain.json"))["genes"])
children = {}
for t, p in zip(onto.id, onto.parent_id):
    if isinstance(p, str):
        children.setdefault(p, []).append(t)
direct = ann.groupby("go_id").hgnc_id.apply(set).to_dict()


def rec(t):
    s = set(direct.get(t, set()))
    for c in children.get(t, []):
        s |= rec(c)
    return s


def depth(t, par=dict(zip(onto.id, onto.parent_id))):
    d = 0
    while isinstance(par.get(t), str):
        t, d = par[t], d + 1
    return d


term_genes = {t: rec(t) for t in onto.id}
dep = {t: depth(t) for t in onto.id}
syn_rows = []
for k in lists:
    x = set(L[(L.list == k) & L.hgnc_id.isin(bg)].hgnc_id)
    for dom in ["CC", "BP"]:
        res = []
        for t, name in zip(onto[onto.domain == dom].id, onto[onto.domain == dom].name):
            tg = term_genes[t]
            m11, m21 = len(x & tg), len(bg & tg)
            m12, m22 = len(x) - m11, len(bg) - m21
            p = fisher_exact([[m11, m21], [m12, m22]], alternative="greater")[1] if m11 >= SYNGO_MIN else np.nan
            res.append(dict(list=k, domain=dom, term=t, name=name, depth=dep[t], n_input_in_background=len(x),
                            n_background=len(bg), input_in_term=m11, background_in_term=m21, P=p,
                            genes=",".join(sorted(sym_of[g] for g in x & tg))))
        r = pd.DataFrame(res)
        v = r[r.P.notna()].copy()
        # most specific term per gene cluster: deepest term, then smallest background count
        v = v.sort_values(["genes", "depth", "background_in_term"], ascending=[True, False, True])
        rep = v.drop_duplicates("genes").index
        r["gene_cluster_representative"] = r.index.isin(rep)
        r["FDR"] = np.nan
        r.loc[rep, "FDR"] = bh(r.loc[rep, "P"])
        syn_rows.append(r)
S = pd.concat(syn_rows)
S.to_csv(f"{OUT}/ora_syngo.tsv", sep="\t", index=False, float_format="%.4g")
print("\nSynGO 1.3 (brain-expressed background):")
for k in lists:
    z = S[S.list == k]
    print(f"  {k}: {z.n_input_in_background.iloc[0]} genes in background, "
          f"{len(set(','.join(z[z.input_in_term > 0].genes).split(',')) - {''})} with a SynGO annotation; "
          f"terms FDR < 0.05: {int((z.FDR < 0.05).sum())}, < 0.01: {int((z.FDR < 0.01).sum())}")
    print(z[z.P.notna()].sort_values("P").head(6)[["domain", "name", "input_in_term", "background_in_term", "P", "FDR",
                                                     "genes"]].to_string(index=False))

# ---- MSigDB ----------------------------------------------------------------------------------------------------------
pc = h[(h.locus_group == "protein-coding gene") & h.entrez_id.notna()]
pc_ent = set(pc.entrez_id.astype(int).astype(str))
ms_rows = []
for c, f in COLL.items():
    sets = {}
    for ln in open(f"{R}/msigdb_2026.2.Hs/{f}.v2026.2.Hs.entrez.gmt"):
        p = ln.rstrip("\n").split("\t")
        sets[p[0]] = set(p[2:]) & pc_ent
    univ = set().union(*sets.values())
    sets = {k: v for k, v in sets.items() if MIN_G <= len(v) <= MAX_G}
    for k in lists:
        x = set(L[(L.list == k) & L.entrez_id.notna()].entrez_id.astype(int).astype(str)) & univ
        res = []
        for s, g in sets.items():
            ov = x & g
            p = hypergeom.sf(len(ov) - 1, len(univ), len(g), len(x))
            res.append(dict(list=k, collection=c, set=s, set_size=len(g), n_list=len(x), n_background=len(univ),
                            overlap=len(ov), expected=len(g) * len(x) / len(univ), P=p,
                            genes=",".join(sorted(sym_of.get(h.loc[h.entrez_id == float(e), "hgnc_id"].iloc[0], e)
                                                  for e in ov))))
        r = pd.DataFrame(res)
        r["FDR"] = bh(r.P)
        ms_rows.append(r)
M = pd.concat(ms_rows).sort_values(["list", "collection", "P"])
M.to_csv(f"{OUT}/ora_msigdb.tsv", sep="\t", index=False, float_format="%.4g")
print("\nMSigDB (protein-coding background):")
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 70)
for k in lists:
    z = M[M.list == k]
    print(f"  {k} ({z.n_list.iloc[0]} genes in GO:BP background): FDR < 0.05 " +
          ", ".join(f"{c} {int(((z.collection == c) & (z.FDR < 0.05)).sum())}" for c in COLL))
    print(z.sort_values("P").head(8)[["collection", "set", "set_size", "overlap", "expected", "P", "FDR", "genes"]]
          .to_string(index=False))
L.to_csv(f"{OUT}/ora_gene_lists.tsv", sep="\t", index=False)
