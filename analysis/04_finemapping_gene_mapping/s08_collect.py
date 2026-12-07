#!/usr/bin/env python3
"""
S8 collection: every <panel>.smr of a run -> one table, with the thresholds.

  significant  p_SMR < 0.05 / (probes tested in that panel)
  HEIDI pass   p_HEIDI > 0.01 (NA when HEIDI had < 3 SNPs: reported as not tested, not as a pass)

Gene symbols: panels that give only Ensembl IDs (eQTLGen) get them from the .epi files of the other panels
(GTEx, PsychENCODE, BrainMeta: probe ID = Ensembl ID, Gene = symbol), in column Gene_symbol.

Outputs in --dir: <name>.smr_all.tsv.gz (all probes, all panels) and <name>.smr_significant.tsv (significant
probes, with heidi_pass), plus a per-panel count table <name>.smr_panels.tsv.

Gene-level table of the two calls (the SMR call is Bonferroni alone, because HEIDI rejects associations at loci with
multiple causal variants; the HEIDI result is reported alongside):
<name>.smr_genes.tsv, one row per gene significant in >= 1 panel: panels_bonferroni, panels_bonferroni_heidi,
min_p_SMR, call = "both" (Bonferroni + HEIDI pass in >= 1 panel) or "bonferroni_only" (HEIDI failed or not tested
in every significant panel).
  --genes-only: write it from an existing <name>.smr_significant.tsv (no .smr files needed).
  --symbols-from <panels.tsv>: take the Ensembl -> symbol map from the eQTL panels of that list (for a run whose own
  list has no eQTL panel, e.g. the GTEx sQTL panels).
"""
import argparse
import glob
import os

import pandas as pd


def symbol_map(panels, res):
    """Ensembl gene ID (no version) -> symbol, from the .epi files of the eQTL panels that have both."""
    m = {}
    for b in panels.loc[panels["qtl_type"] == "eQTL", "besd"]:
        for f in glob.glob(os.path.join(res, b.replace("{chr}", "*") + ".epi")):
            e = pd.read_csv(f, sep=r"\s+", header=None, usecols=[1, 4], names=["probe", "gene"], dtype=str)
            e = e.dropna()
            e = e[e["probe"].str.startswith("ENSG") & ~e["gene"].str.startswith("ENSG")]
            m.update(zip(e["probe"].str.split(".").str[0], e["gene"]))
    return m


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--name", required=True)
    p.add_argument("--dir", required=True)
    p.add_argument("--panels", required=True)
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--heidi", type=float, default=0.01)
    p.add_argument("--res", default=os.path.expanduser("resources/finemapping"), help="$FM_RES")
    p.add_argument("--genes-only", action="store_true", help="gene table from an existing smr_significant.tsv")
    p.add_argument("--symbols-from", help="panel list whose eQTL .epi files give the Ensembl -> symbol map")
    a = p.parse_args()
    if a.genes_only:
        gene_table(pd.read_csv(os.path.join(a.dir, f"{a.name}.smr_significant.tsv"), sep="\t"), a.dir, a.name)
        return
    panels = pd.read_csv(a.panels, sep="\t", comment="#")
    tabs, counts = [], []
    for _, r in panels.iterrows():
        f = os.path.join(a.dir, f"{r['panel']}.smr")
        if not os.path.exists(f) or os.path.getsize(f) == 0:
            continue
        d = pd.read_csv(f, sep="\t")
        if d.empty:
            continue
        thr = a.alpha / len(d)
        d.insert(0, "panel", r["panel"])
        d.insert(1, "qtl_type", r["qtl_type"])
        d.insert(2, "tissue", r["tissue"])
        d["p_threshold"] = thr
        d["significant"] = d["p_SMR"] < thr
        d["heidi_tested"] = d["p_HEIDI"].notna()
        d["heidi_pass"] = d["heidi_tested"] & (d["p_HEIDI"] > a.heidi)
        tabs.append(d)
        counts.append({"panel": r["panel"], "qtl_type": r["qtl_type"], "tissue": r["tissue"], "probes": len(d),
                       "p_threshold": thr, "significant": int(d["significant"].sum()),
                       "significant_heidi_pass": int((d["significant"] & d["heidi_pass"]).sum())})
    if not tabs:
        print("no SMR results to collect")
        return
    D = pd.concat(tabs, ignore_index=True)
    sym = symbol_map(pd.read_csv(a.symbols_from, sep="\t", comment="#") if a.symbols_from else panels, a.res)
    ens = D["Gene"].astype(str).str.split(".").str[0]
    D.insert(D.columns.get_loc("Gene") + 1, "Gene_symbol",
             ens.map(sym).where(D["Gene"].astype(str).str.startswith("ENSG"), D["Gene"]).fillna(D["Gene"]))
    D.to_csv(os.path.join(a.dir, f"{a.name}.smr_all.tsv.gz"), sep="\t", index=False, float_format="%.4g")
    sig = D[D["significant"]].sort_values("p_SMR")
    sig.to_csv(os.path.join(a.dir, f"{a.name}.smr_significant.tsv"), sep="\t", index=False, float_format="%.4g")
    C = pd.DataFrame(counts)
    C.to_csv(os.path.join(a.dir, f"{a.name}.smr_panels.tsv"), sep="\t", index=False, float_format="%.3g")
    print(C.to_string(index=False))
    gene_table(sig, a.dir, a.name)


def gene_table(sig, d, name):
    j = lambda x: ",".join(sorted(set(x)))
    if sig.empty or "Gene_symbol" not in sig:
        print("\nno significant SMR probes: no gene table")
        return
    no_gene = sig["Gene_symbol"].isna()   # unannotated CpGs, caQTL peaks: not genes
    if no_gene.any():
        print(f"\n{int(no_gene.sum())} significant probes without a gene (CpG/peak) left out of the gene table")
    sig = sig[~no_gene].copy()  # mQTL probes list the gene once per transcript ("CTNND1;CTNND1;..."): keep each once
    sig["Gene_symbol"] = sig["Gene_symbol"].map(lambda x: ";".join(dict.fromkeys(str(x).split(";"))))
    G = sig.groupby("Gene_symbol").agg(panels_bonferroni=("panel", j), min_p_SMR=("p_SMR", "min"))
    G["panels_bonferroni_heidi"] = sig[sig["heidi_pass"]].groupby("Gene_symbol")["panel"].apply(j)
    G["panels_bonferroni_heidi"] = G["panels_bonferroni_heidi"].fillna("")
    G["n_panels_bonferroni"] = G["panels_bonferroni"].str.count(",") + 1
    G["n_panels_bonferroni_heidi"] = G["panels_bonferroni_heidi"].map(lambda x: x.count(",") + 1 if x else 0)
    G["call"] = (G["n_panels_bonferroni_heidi"] > 0).map({True: "both", False: "bonferroni_only"})
    G = G.reset_index().sort_values("min_p_SMR")
    G = G[["Gene_symbol", "call", "min_p_SMR", "n_panels_bonferroni", "n_panels_bonferroni_heidi",
           "panels_bonferroni", "panels_bonferroni_heidi"]]
    G.to_csv(os.path.join(d, f"{name}.smr_genes.tsv"), sep="\t", index=False, float_format="%.4g")
    nb, nh = len(G), int((G["call"] == "both").sum())
    print(f"\nGenes significant (Bonferroni) in >= 1 panel: {nb}; also HEIDI pass in >= 1 panel: {nh}; "
          f"Bonferroni only: {nb - nh}")
    print("Bonferroni only (best first): " + ", ".join(G.loc[G["call"] == "bonferroni_only", "Gene_symbol"].head(40)))


if __name__ == "__main__":
    main()
