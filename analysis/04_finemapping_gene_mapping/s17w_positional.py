#!/usr/bin/env python3
"""
Positional mapping of the reported credible sets of the primary fine-mapping (PGC-MDD rule (a), extended by
enhancer-gene links).

Rules (one output row per signal x gene x rule [x biosample class]):
  gene_body  every variant of the 95 % credible set lies inside the gene body (protein-coding, GENCODE v39, hg38)
  ABC        credible-set variants inside an ABC element linked to the gene (Nasser et al. 2021,
             AllPredictions.AvgHiC.ABC0.015, hg19, ABC score >= 0.015); biosamples below
  rE2G       credible-set variants inside an ENCODE-rE2G thresholded element linked to the gene (hg38; downloaded by
             s21_e2g.py fetch: brain tissue, neural cells, astrocytes, liver/hepatocyte/HepG2)
For ABC and rE2G: alpha_mass = sum of the signal's alpha over credible-set variants in a linked element of that
class (each variant counted once per gene and class), n_variants, max score, the biosamples. These genes are
"positional (enhancer)" and are kept apart from gene-body genes in the gene tiers and calls.

Input: <name>/v2/<name>.s17w.signals.tsv.gz (s17w_signals.py). Output: <name>/v2/<name>.s17w.positional.tsv and
<name>/v2/<name>.s17w.positional_links.tsv.gz (variant-level links).
Usage: python3 analysis/04_finemapping_gene_mapping/s17w_positional.py
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
RES = os.path.expanduser("resources/finemapping")
ABC = f"{RES}/abc/AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt.gz"
E2G = f"{RES}/encode_re2g"
GENES = os.path.expanduser("resources/gene_annotation/gencode_v39_genes_hg38.tsv")
NAMES = {"EUR": "AoU_PAU2_AUD_EUR", "AFR": "AoU_PAU2_AUD_AFR", "EAS": "AoU_PAU2_AUD_EAS"}
# S17W_SET=susiex: the same steps for the SuSiEx cross-ancestry sets (exploratory)
TAG = os.environ.get("S17W_SET", "s17w")
if TAG == "susiex":
    NAMES = {"XAN": "AoU_PAU2_AUD_cross_noSAS"}
ABC_CELLS = {  # ABC biosample -> class (brain, neural, astrocyte and liver biosamples)
    "astrocyte-ENCODE": "astrocyte",
    "bipolar_neuron_from_iPSC-ENCODE": "neural_cell",
    "H1_Derived_Neuronal_Progenitor_Cultured_Cells-Roadmap": "neural_cell",
    "SK-N-SH-ENCODE": "neural_cell",
    "spinal_cord_fetal-ENCODE": "neural_cell",
    "hepatocyte-ENCODE": "liver",
    "liver-ENCODE": "liver",
    "HepG2-Roadmap": "liver",
}


def intersect(var, el, pos_col):
    """var: credible-set variants (CHR str, pos_col); el: elements (chr, start, end; 0-based half-open).
    Returns (variant index, element index) pairs with start < pos <= end."""
    out = []
    for c, e in el.groupby("chr"):
        v = var[(var["CHR"] == c) & var[pos_col].notna()].sort_values(pos_col)  # no hg19 position: no ABC overlap
        if v.empty:
            continue
        pos = v[pos_col].to_numpy()
        lo = np.searchsorted(pos, e["start"].to_numpy(), side="right")
        hi = np.searchsorted(pos, e["end"].to_numpy(), side="right")
        for k in np.nonzero(hi > lo)[0]:
            for j in range(lo[k], hi[k]):
                out.append((v.index[j], e.index[k]))
    return out


def main():
    G = pd.read_csv(GENES, sep="\t", dtype={"chr": str})
    G["chr"] = G["chr"].str.replace("chr", "", regex=False)
    pc = G[G["gene_type"] == "protein_coding"]
    pc_sym, pc_id = set(pc["gene_symbol"]), set(pc["gene_id"])

    sig = {anc: pd.read_csv(f"{R}/{n}/v2/{n}.{TAG}.signals.tsv.gz", sep="\t", dtype={"CHR": str}) for anc, n in NAMES.items()}
    cs = pd.concat([s[s["in_cs"]] for s in sig.values()], ignore_index=True)
    want = {(c, int(p)) for c, p in zip(cs["CHR"], cs["POS_hg19"]) if pd.notna(p)}
    chroms = set(cs["CHR"])

    # ABC (hg19): elements in the chosen biosamples on the signal chromosomes
    parts = []
    for ch in pd.read_csv(ABC, sep="\t", usecols=["chr", "start", "end", "class", "TargetGene", "ABC.Score", "CellType"],
                          chunksize=2_000_000):
        ch = ch[ch["CellType"].isin(ABC_CELLS)]
        ch["chr"] = ch["chr"].str.replace("chr", "", regex=False)
        parts.append(ch[ch["chr"].isin(chroms)])
    abc = pd.concat(parts, ignore_index=True)
    print(f"ABC elements in {abc['CellType'].nunique()} biosamples: {len(abc):,}")
    # rE2G (hg38)
    man = pd.read_csv(f"{E2G}/manifest.tsv", sep="\t")
    parts = []
    for r in man.itertuples():
        e = pd.read_csv(f"{E2G}/{r.file}", sep="\t", usecols=[0, 1, 2, 4, 5, 6, 18], header=0,
                        names=["chr", "start", "end", "el_class", "gene", "gene_id", "score"])
        e["chr"] = e["chr"].str.replace("chr", "", regex=False)
        e = e[e["chr"].isin(chroms)]
        e["class"], e["biosample"] = r._3, f"{r.term} ({r.annotation})"
        parts.append(e)
    e2g = pd.concat(parts, ignore_index=True)
    e2g["gene_id"] = e2g["gene_id"].astype(str).str.split(".").str[0]
    print(f"rE2G elements in {e2g['biosample'].nunique()} biosamples: {len(e2g):,}")

    for anc, name in NAMES.items():
        s = sig[anc]
        c = s[s["in_cs"]].copy()
        rows, links = [], []
        # gene body (rule a): whole set inside a protein-coding gene
        for sid, g in c.groupby("signal_id", sort=False):
            lo, hi, ch = g["POS_hg38"].min(), g["POS_hg38"].max(), g["CHR"].iloc[0]
            for _, x in pc[(pc["chr"] == ch) & (pc["start"] <= lo) & (pc["end"] >= hi)].iterrows():
                rows.append({"signal_id": sid, "gene": x["gene_symbol"], "gene_id": x["gene_id"], "rule": "gene_body",
                             "class": "", "alpha_mass": round(g["alpha"].sum(), 4), "n_variants": len(g), "max_score": np.nan,
                             "n_biosamples": np.nan, "biosamples": "", "protein_coding": True})
        # ABC
        for vi, ei in intersect(c, abc, "POS_hg19"):
            v, e = c.loc[vi], abc.loc[ei]
            links.append({"signal_id": v["signal_id"], "rsid": v["rsid"], "ID": v["ID"], "alpha": v["alpha"], "rule": "ABC",
                          "gene": e["TargetGene"], "gene_id": "", "class": ABC_CELLS[e["CellType"]], "biosample": e["CellType"],
                          "element_class": e["class"], "score": e["ABC.Score"]})
        # rE2G
        for vi, ei in intersect(c, e2g, "POS_hg38"):
            v, e = c.loc[vi], e2g.loc[ei]
            links.append({"signal_id": v["signal_id"], "rsid": v["rsid"], "ID": v["ID"], "alpha": v["alpha"], "rule": "rE2G",
                          "gene": e["gene"], "gene_id": e["gene_id"], "class": e["class"], "biosample": e["biosample"],
                          "element_class": e["el_class"], "score": e["score"]})
        L = pd.DataFrame(links)
        if len(L):
            u = L.drop_duplicates(["signal_id", "rsid", "gene", "rule", "class"])
            agg = u.groupby(["signal_id", "gene", "rule", "class"]).agg(alpha_mass=("alpha", "sum"), n_variants=("rsid", "size")).reset_index()
            sc = L.groupby(["signal_id", "gene", "rule", "class"]).agg(
                max_score=("score", "max"), n_biosamples=("biosample", "nunique"),
                biosamples=("biosample", lambda x: ",".join(sorted(set(x)))),
                gene_id=("gene_id", lambda x: ",".join(sorted({i for i in x if i})))).reset_index()
            agg = agg.merge(sc, on=["signal_id", "gene", "rule", "class"])
            agg["protein_coding"] = [g_ in pc_sym or any(i in pc_id for i in str(gi).split(",") if i)
                                     for g_, gi in zip(agg["gene"], agg["gene_id"])]
            agg["alpha_mass"] = agg["alpha_mass"].round(4)
            rows.extend(agg.to_dict("records"))
        P = pd.DataFrame(rows)
        P = P.sort_values(["signal_id", "rule", "alpha_mass"], ascending=[True, True, False])
        d = f"{R}/{name}/v2"
        P.to_csv(f"{d}/{name}.{TAG}.positional.tsv", sep="\t", index=False)
        L.to_csv(f"{d}/{name}.{TAG}.positional_links.tsv.gz", sep="\t", index=False, compression="gzip")

        n_sig = s["signal_id"].nunique()
        gb = P[P["rule"] == "gene_body"]
        enh = P[(P["rule"] != "gene_body") & P["protein_coding"]]
        print(f"\n{anc}: {n_sig} signals")
        print(f"  gene body (protein-coding): {gb['signal_id'].nunique()} signals, {gb['gene'].nunique()} genes")
        for t in (0.0, 0.1, 0.5):
            e = enh[enh["alpha_mass"] > t] if t == 0 else enh[enh["alpha_mass"] >= t]
            lab = "any" if t == 0 else f">= {t}"
            print(f"  enhancer-linked protein-coding genes, alpha mass {lab}: {e['signal_id'].nunique()} signals, "
                  f"{e[['signal_id', 'gene']].drop_duplicates().shape[0]} signal x gene pairs, {e['gene'].nunique()} genes "
                  f"(ABC {e.loc[e['rule'] == 'ABC', 'gene'].nunique()}, rE2G {e.loc[e['rule'] == 'rE2G', 'gene'].nunique()})")
        e = enh[enh["alpha_mass"] >= 0.5]
        for sid, g in e.groupby("signal_id"):
            best = g.sort_values("alpha_mass", ascending=False).drop_duplicates("gene")
            print(f"    {sid}: " + ", ".join(f"{x.gene} {x.alpha_mass:.2f} ({x.rule}/{x['class']})" for _, x in best.head(6).iterrows()))


if __name__ == "__main__":
    main()
