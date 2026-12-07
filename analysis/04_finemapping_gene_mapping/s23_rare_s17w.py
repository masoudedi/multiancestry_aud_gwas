#!/usr/bin/env python3
"""
Rare-variant convergence for the candidate genes of the reported credible sets.

Candidates: every gene named for a signal in S17W_gene_calls.tsv (s17w_gene_calls.py): gene call, coding, gene body,
enhancer (alpha mass >= 0.5), ColocBoost, PGC high-confidence, SMR + colocalisation, FLAMES gene; plus the nearest
protein-coding gene. Rare-variant tests: AoU Firth REGENIE gene-based results, exported for the fine-mapping
candidate genes (workbench notebook 11: results/finemapping/rare_variant_s23/rare_variant_candidates_v2.tsv.gz;
statistics only where the mask allele count is >= 20).

Per gene and ancestry (AUD; AUD-R as a secondary phenotype): the functional masks (LoF, missense, REVEL, SpliceAI,
all; every allele-frequency bin and test: burden, SKAT, SKAT-O, ACAT-V, ACAT-O) combined into one P by the Cauchy
combination (ACAT; Liu & Xie 2020), which is valid under the strong correlation between these tests. The synonymous
mask is combined the same way as a negative control. Primary test: AUD in the ancestry of the signal;
candidate-gene Bonferroni over the genes tested (0.05 / n). Also reported: the four ancestries combined by ACAT.

Outputs (all ancestries in one table): results/finemapping/AoU_PAU2_AUD_EUR/v2/rare_variant_candidates_s17w.{tsv,log}
Usage: python3 s23_rare_s17w.py
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import cauchy

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
GENES = os.path.expanduser("resources/gene_annotation/gencode_v39_genes_hg38.tsv")
FUNCTIONAL = {"Lof", "Missense", "Revel", "Splice_AI", "All", "Indel"}


def acat(p):
    p = np.asarray([x for x in p if np.isfinite(x)], float)
    if len(p) == 0:
        return np.nan
    p = np.clip(p, 1e-300, 1 - 1e-15)
    t = np.mean(np.tan((0.5 - p) * np.pi))
    return float(cauchy.sf(t))


def main():
    G = pd.read_csv(GENES, sep="\t").drop_duplicates("gene_symbol")
    sym2id = G.set_index("gene_symbol")["gene_id"].to_dict()
    id2sym = G.drop_duplicates("gene_id").set_index("gene_id")["gene_symbol"].to_dict()
    T = pd.read_csv(f"{R}/S17W_gene_calls.tsv", sep="\t").fillna("")
    T = T[T["call_basis"] != "no credible set"]
    rows = []
    for _, r in T.iterrows():
        src = {"call": r["gene_call"].split("/"), "nearest": [r["nearest_gene"]],
               "coding": [x.split(" ")[0] for x in r["coding"].split("; ") if x],
               "gene_body": r["gene_body"].split(","), "enhancer": r["enhancer_ge0.5"].split(","),
               "colocboost": r["colocboost"].split(","), "smr_coloc": r["smr_coloc"].split(","),
               "pgc_high_confidence": [x.split(" (")[0] for x in r["pgc_high_confidence"].split("; ") if x],
               "flames": [r["flames_gene"]]}
        genes = {}
        for k, gs in src.items():
            for g in gs:
                if g:
                    genes.setdefault(g, set()).add(k)
        for g, ks in genes.items():
            if g == "ALDH2/BRAP":
                continue
            rows.append({"signal_id": r["signal_id"], "ancestry": r["ancestry"], "gene": g, "gene_id": sym2id.get(g, ""),
                         "sources": ",".join(sorted(ks)), "is_call": "call" in ks})
    if any(r["signal_id"].startswith("EAS:R093") for _, r in T.iterrows()):
        for g in ("ALDH2", "BRAP"):
            rows.append({"signal_id": T.loc[T["signal_id"].str.startswith("EAS:R093"), "signal_id"].iloc[0], "ancestry": "EAS",
                         "gene": g, "gene_id": sym2id.get(g, ""), "sources": "call", "is_call": True})
    C = pd.DataFrame(rows)
    C = C[C["gene_id"].str.startswith("ENSG")]

    rv = pd.read_csv(f"{R}/rare_variant_s23/rare_variant_candidates_v2.tsv.gz", sep="\t")
    rv = rv[rv["mac_ge20"] & rv["LOG10P"].notna()].copy()
    rv["P"] = 10 ** (-rv["LOG10P"])
    rv["set"] = np.where(rv["mask"] == "synonymous", "synonymous", np.where(rv["mask"].isin(FUNCTIONAL), "functional", "other"))
    agg = rv.groupby(["phenotype", "ancestry", "gene_id", "set"]).agg(
        P_acat=("P", acat), min_P=("P", "min"), n_tests=("P", "size"),
        best=("P", lambda x: "")).reset_index()
    best = rv.loc[rv.groupby(["phenotype", "ancestry", "gene_id", "set"])["P"].idxmin(),
                  ["phenotype", "ancestry", "gene_id", "set", "mask", "aaf_bin", "TEST", "BETA"]]
    agg = agg.drop(columns="best").merge(best, on=["phenotype", "ancestry", "gene_id", "set"])
    W = {}
    for (ph, st), d in agg.groupby(["phenotype", "set"]):
        W[(ph, st)] = d.set_index(["ancestry", "gene_id"])
    cross = agg.groupby(["phenotype", "set", "gene_id"])["P_acat"].apply(acat)

    out = []
    for _, c in C.drop_duplicates(["signal_id", "gene_id"]).iterrows():
        a = c["ancestry"].lower()
        o = c.to_dict()
        for ph in ("AUD", "AUD_inout"):
            for st in ("functional", "synonymous"):
                tag = f"{ph}_{st}"
                w = W.get((ph, st))
                x = w.loc[(a, c["gene_id"])] if w is not None and (a, c["gene_id"]) in w.index else None
                o[f"{tag}_P"] = np.nan if x is None else x["P_acat"]
                if st == "functional":
                    o[f"{tag}_n_tests"] = 0 if x is None else int(x["n_tests"])
                    o[f"{tag}_best"] = "" if x is None else f"{x['mask']} {x['aaf_bin']} {x['TEST']} P {x['min_P']:.2g} beta {x['BETA']:.2f}"
                o[f"{tag}_P_4anc"] = cross.get((ph, st, c["gene_id"]), np.nan)
        out.append(o)
    O = pd.DataFrame(out)
    n = O.drop_duplicates(["ancestry", "gene_id"])["AUD_functional_P"].notna().sum()
    thr = 0.05 / max(n, 1)
    O["bonferroni_threshold"] = thr
    O["significant"] = O["AUD_functional_P"] < thr
    O["nominal"] = O["AUD_functional_P"] < 0.05
    O = O.sort_values("AUD_functional_P")
    O.to_csv(f"{R}/AoU_PAU2_AUD_EUR/v2/rare_variant_candidates_s17w.tsv", sep="\t", index=False, float_format="%.4g")
    tested = O.drop_duplicates(["ancestry", "gene_id"])
    tested = tested[tested["AUD_functional_P"].notna()]
    L = [f"candidate genes: {C['gene_id'].nunique()} ({C[['ancestry', 'gene_id']].drop_duplicates().shape[0]} ancestry x gene); "
         f"with a functional rare-variant test (mask allele count >= 20) in the signal's ancestry: {len(tested)}; "
         f"Bonferroni threshold 0.05/{len(tested)} = {thr:.2g}",
         f"significant: {int((tested['AUD_functional_P'] < thr).sum())}; nominal P < 0.05: {int((tested['AUD_functional_P'] < 0.05).sum())} "
         f"(expected {0.05 * len(tested):.1f}); synonymous nominal: {int((tested['AUD_synonymous_P'] < 0.05).sum())} of "
         f"{tested['AUD_synonymous_P'].notna().sum()}",
         f"called genes tested: {int(tested['is_call'].sum())}; nominal among them: {int((tested['is_call'] & (tested['AUD_functional_P'] < 0.05)).sum())}",
         "top 15 (AUD, functional masks, ACAT):"]
    for _, r in tested.head(15).iterrows():
        L.append(f"  {r['gene']} ({r['ancestry']}, {r['sources']}): P {r['AUD_functional_P']:.2g}; best {r['AUD_functional_best']}; "
                 f"4 ancestries P {r['AUD_functional_P_4anc']:.2g}; AUD-R P {r['AUD_inout_functional_P']:.2g}; synonymous P {r['AUD_synonymous_P']:.2g}")
    open(f"{R}/AoU_PAU2_AUD_EUR/v2/rare_variant_candidates_s17w.log", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
