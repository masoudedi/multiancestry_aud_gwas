#!/usr/bin/env python3
"""
S29 collect: ColocBoost results (s29_colocboost.R per region x gene) -> per-ancestry tables, and the assignment of each
colocalisation set (CoS) that includes the AUD meta-analysis to the reported credible sets.

A CoS is assigned to a credible set of its region when the set's alpha (signal table from s17w_signals.py; the
single-effect posterior) summed over the CoS variants is >= 0.5. A CoS can match several sets only if they overlap;
CoS matching none are kept with signal_id empty.

Outputs (results/finemapping/<name>/v2/):
  <name>.s17w.colocboost.cos.tsv      one row per CoS with AUD x colocalised QTL trait: region, gene, dataset, study,
                                       context, quant, CoS purity / npc / size / top variant (VCP), max |z| of AUD in the
                                       CoS, matched signal_id(s) and their alpha mass in the CoS
  <name>.s17w.colocboost.summary.tsv  one row per region: status (colocalised / no_colocalisation / not_converged /
                                       failed / no_qtl_traits), genes and traits tested, genes per status, LD panel,
                                       variant matching
  <name>.s17w.colocboost.gene_status.tsv  one row per region x gene run
Usage: python3 s29_collect.py [EUR AFR EAS]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
WORK = os.environ.get("FM_WORK", os.path.expanduser("work/finemapping"))
GENES = os.path.expanduser("resources/gene_annotation/gencode_v39_genes_hg38.tsv")
NAMES = {"EUR": "AoU_PAU2_AUD_EUR", "AFR": "AoU_PAU2_AUD_AFR", "EAS": "AoU_PAU2_AUD_EAS"}
MIN_MASS = 0.5


def main(ancs):
    sym = pd.read_csv(GENES, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["gene_symbol"]
    rep = pd.read_csv(f"{R}/S17W_credible_sets_reported.tsv", sep="\t")
    for anc in ancs:
        name = NAMES[anc]
        sig = pd.read_csv(f"{R}/{name}/v2/{name}.s17w.signals.tsv.gz", sep="\t", usecols=["signal_id", "region_id", "ID", "alpha"])
        regions = sorted(set(rep.loc[rep["ancestry"] == anc, "region_id"]))
        S, G, C = [], [], []
        for reg in regions:
            d = f"{WORK}/s29/{anc}/{reg}"
            if not os.path.exists(f"{d}/cb_status.tsv"):
                S.append({"region_id": reg, "ancestry": anc, "status": "not_run"})
                continue
            st = pd.read_csv(f"{d}/cb_status.tsv", sep="\t")
            info = pd.read_csv(f"{d}/info.tsv", sep="\t")
            st = st.merge(info[["region_id", "ld_panel", "ld_file", "n_region_variants", "n_matched", "frac_matched", "lead_abs_z"]]
                          if "lead_abs_z" in info else info[["region_id"]], on="region_id", how="left")
            S.append(st.iloc[0].to_dict())
            if os.path.exists(f"{d}/cb_gene_status.tsv"):
                G.append(pd.read_csv(f"{d}/cb_gene_status.tsv", sep="\t"))
            if not os.path.exists(f"{d}/cb_cos.tsv"):
                continue
            cos = pd.read_csv(f"{d}/cb_cos.tsv", sep="\t")
            # sets that include the focal outcome (pandas reads ColocBoost's "FALSE" as a boolean, so test membership)
            cos = cos[cos["colocalized_outcomes"].astype(str).str.split("; ").apply(lambda x: "AUD" in x)]
            if cos.empty:
                continue
            vv = pd.read_csv(f"{d}/cb_cos_variants.tsv", sep="\t")
            tr = pd.read_csv(f"{d}/traits.tsv", sep="\t").set_index("trait")
            ss = pd.read_csv(f"{d}/sumstat.tsv.gz", sep="\t")
            aud = ss[ss["trait"] == "AUD"].set_index("variant")["z"]
            sg = sig[sig["region_id"] == reg]
            for _, c in cos.iterrows():
                v = vv[(vv["gene_id"] == c["gene_id"]) & (vv["cos_id"] == c["cos_id"])]
                vs = set(v["variant"])
                mass = sg[sg["ID"].isin(vs)].groupby("signal_id")["alpha"].sum()
                hit = mass[mass >= MIN_MASS]
                best = mass.idxmax() if len(mass) else ""
                top = v.sort_values("vcp", ascending=False).iloc[0]
                for t in [x for x in str(c["colocalized_outcomes"]).split("; ") if x != "AUD"]:
                    ti = tr.loc[t] if t in tr.index else None
                    C.append({"ancestry": anc, "region_id": reg, "gene_id": c["gene_id"], "gene": sym.get(c["gene_id"], c["gene_id"]),
                              "cos_id": c["cos_id"], "trait": t, "dataset": None if ti is None else ti["dataset"],
                              "study": None if ti is None else ti["study"], "context": None if ti is None else ti["context"],
                              "quant": None if ti is None else ti["quant"],
                              "molecular_trait_id": None if ti is None else ti["molecular_trait_id"],
                              "cos_size": int(c["n_variables"]), "purity": c["purity"], "cos_npc": c["cos_npc"],
                              "min_npc_outcome": c["min_npc_outcome"], "top_variant": top["variant"], "top_vcp": top["vcp"],
                              "aud_max_abs_z": float(aud.reindex(list(vs)).abs().max()),
                              "signal_id": ",".join(hit.index), "signal_alpha_mass": ",".join(f"{x:.3f}" for x in hit.values),
                              "best_signal": best, "best_signal_mass": round(float(mass.max()), 3) if len(mass) else 0.0})
        out = f"{R}/{name}/v2/{name}.s17w.colocboost"
        Sd = pd.DataFrame(S)
        Sd.to_csv(f"{out}.summary.tsv", sep="\t", index=False)
        Gd = pd.concat(G, ignore_index=True) if G else pd.DataFrame()
        if len(Gd):
            Gd.insert(2, "gene", Gd["gene_id"].map(lambda g: sym.get(g, g)))
        Gd.to_csv(f"{out}.gene_status.tsv", sep="\t", index=False)
        Cd = pd.DataFrame(C)
        Cd.to_csv(f"{out}.cos.tsv", sep="\t", index=False)
        print(f"\n{anc}: {len(regions)} regions; status " + ", ".join(f"{k} {v}" for k, v in Sd["status"].value_counts().items()))
        if len(Gd):
            print(f"  region x gene runs {len(Gd)}: " + ", ".join(f"{k} {v}" for k, v in Gd["status"].value_counts().items()))
        if len(Cd):
            m = Cd[Cd["signal_id"] != ""]
            weak = Cd.groupby(["region_id", "gene_id", "cos_id"])["aud_max_abs_z"].first()
            print(f"  CoS with AUD: {Cd.groupby(['region_id', 'gene_id', 'cos_id']).ngroups} ({(weak < 3).sum()} with AUD max |z| < 3); "
                  f"genes {Cd['gene'].nunique()}; matched to a reported signal (alpha mass >= {MIN_MASS}): "
                  f"{m.groupby(['region_id', 'gene_id', 'cos_id']).ngroups} CoS, {m['signal_id'].str.split(',').explode().nunique()} signals, "
                  f"{m['gene'].nunique()} genes")
            for sid, g in m.assign(signal_id=m["signal_id"].str.split(",")).explode("signal_id").groupby("signal_id"):
                gs = g.groupby("gene").agg(n=("trait", "size"), ctx=("context", lambda x: ",".join(sorted(set(map(str, x)))[:3])))
                print(f"    {sid}: " + "; ".join(f"{k} ({r.n} traits: {r.ctx})" for k, r in gs.iterrows()))


if __name__ == "__main__":
    main(sys.argv[1:] or list(NAMES))
