#!/usr/bin/env python3
"""
Collect the AoU-alone fine-mapping (workbench notebook 10) and compare it with the primary meta-analysis fine-mapping
and, for AMR, with the exploratory SuSiEx sets.

AoU-alone: SuSiE-RSS (L = 10, uniform prior) on each ancestry's AoU GWAS (all step-2 variants, MAF >= 1 %) with the
AoU in-sample LD, in the fine-mapping regions. Every variant comes from the same participants, so variants that PAU2
lacks (meta_status AoU_only / not_in_meta; mostly indels) compete on equal terms.

Per credible set: size, purity, top variant, strongest |z| (z = BETA/SE), the set's PIP mass on variants absent from
PAU2, overlap with the reported meta-analysis sets of the same ancestry and region (shared variant IDs), and for AMR
the overlap with the SuSiEx sets. Absence from PAU2 is checked a second time by rsID in the PAU2 summary statistics of
the ancestry. Sets in the MHC (chr6:25-34 Mb) and sets whose strongest |z| < 3 are flagged, as for the primary
fine-mapping.

Inputs:  $FM_WORK/aou_alone/<anc>/aou_alone_<anc>_{summary,credible_sets}.tsv (Workbench export), the AoU GWAS files
         (rsIDs), the signal tables (s17w_signals.py), the SuSiEx tables (susiex_collect.py), PAU2 summary statistics,
         GENCODE v39.
Outputs: results/finemapping/AOU_ALONE/aou_alone_sets.tsv (one row per set), aou_alone_set_variants.tsv (one row per
         set member), aou_alone_regions.tsv (per ancestry x region), and the two input tables copied under raw/.
Usage:   python3 analysis/04_finemapping_gene_mapping/aou_alone_collect.py
"""
import os
import shutil

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../.."))
R = f"{REPO}/results/finemapping"
WORK = os.environ.get("FM_WORK", os.path.expanduser("work/finemapping"))
IN = f"{WORK}/aou_alone"
OUT = f"{R}/AOU_ALONE"
GENES = os.path.expanduser("resources/gene_annotation/gencode_v39_genes_hg38.tsv")
GWAS = f"{REPO}/results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24_{{}}_Ancestry_3SD_ALL_AUD_annotated.regenie.gz"
PAU2 = {"eur": "AUD_EUR_Aug2023.txt.gz", "afr": "AUD_AFR_Aug2023.txt.gz", "eas": "AUD_EAS_2023Aug_rsids.txt.gz"}
META = {"eur": "AoU_PAU2_AUD_EUR", "afr": "AoU_PAU2_AUD_AFR", "eas": "AoU_PAU2_AUD_EAS"}
ANCS = ["eur", "afr", "amr", "eas"]


def rsids(anc, ids):
    out = []
    for ch in pd.read_csv(GWAS.format(anc), sep=r"\s+", usecols=["ID", "RSID"], chunksize=3_000_000):
        out.append(ch[ch["ID"].isin(ids)])
    return pd.concat(out).drop_duplicates("ID").set_index("ID")["RSID"]


def in_pau2(anc, rs):
    want = set(rs.dropna().str.split(",").explode())
    hit = set()
    for ch in pd.read_csv(f"{REPO}/results/external/PAU2/full/{PAU2[anc]}", sep="\t", usecols=["SNP_ID"],
                          chunksize=3_000_000):
        hit |= set(ch["SNP_ID"][ch["SNP_ID"].isin(want)])
    return rs.fillna("").str.split(",").map(lambda xs: any(x in hit for x in xs))


def nearest_pc(chrom, pos, G):
    g = G[G["chr"] == str(chrom)]
    if g.empty:
        return ""
    inside = g[(g["start"] <= pos) & (g["end"] >= pos)]
    if len(inside):
        return ",".join(sorted(inside["gene_symbol"].unique()))
    d = np.minimum((g["start"] - pos).abs(), (g["end"] - pos).abs())
    return g.loc[d.idxmin(), "gene_symbol"]


def main():
    os.makedirs(f"{OUT}/raw", exist_ok=True)
    G = pd.read_csv(GENES, sep="\t", dtype={"chr": str})
    G = G[G["gene_type"] == "protein_coding"]
    sx_rep = pd.read_csv(f"{R}/SUSIEX_credible_sets_reported.tsv", sep="\t")
    sx_var = pd.read_csv(f"{R}/AoU_PAU2_AUD_cross_noSAS/v2/AoU_PAU2_AUD_cross_noSAS.susiex.cs_variants.tsv.gz",
                         sep="\t", usecols=["region_id", "CS_ID", "SNP"])
    sx_var = sx_var.merge(sx_rep[["region_id", "cs", "carried_by"]], left_on=["region_id", "CS_ID"],
                          right_on=["region_id", "cs"])
    sets, members, regions = [], [], []
    for anc in ANCS:
        sm = pd.read_csv(f"{IN}/{anc}/aou_alone_{anc}_summary.tsv", sep="\t")
        shutil.copy(f"{IN}/{anc}/aou_alone_{anc}_summary.tsv", f"{OUT}/raw/")
        regions.append(sm.assign(ancestry=anc.upper()))
        f = f"{IN}/{anc}/aou_alone_{anc}_credible_sets.tsv"
        if not os.path.exists(f):
            print(f"{anc}: no credible sets")
            continue
        shutil.copy(f, f"{OUT}/raw/")
        cs = pd.read_csv(f, sep="\t")
        cs["z"] = cs["BETA"] / cs["SE"]
        cs["CHR"] = cs["ID"].str.split(":").str[0].str.replace("chr", "").astype(int)
        cs["rsid"] = cs["ID"].map(rsids(anc, set(cs["ID"])))
        cs["absent_from_pau2"] = ~cs["meta_status"].isin(["both"]) if anc != "amr" else np.nan
        if anc in PAU2:
            cs["rsid_in_pau2"] = in_pau2(anc, cs["rsid"])
        meta = None
        if anc in META:
            s = pd.read_csv(f"{R}/{META[anc]}/v2/{META[anc]}.s17w.signals.tsv.gz", sep="\t",
                            usecols=["signal_id", "region_id", "ID", "in_cs"])
            meta = s[s["in_cs"]]
            rep = pd.read_csv(f"{R}/S17W_credible_sets_reported.tsv", sep="\t")
            rep = rep[rep["ancestry"] == anc.upper()]
            rep_ids = set(anc.upper() + ":" + rep["region_id"] + ":" + rep["cs"])
            meta = meta[meta["signal_id"].isin(rep_ids)]
        for (reg, l), g in cs.groupby(["region_id", "cs"]):
            g = g.sort_values("PIP", ascending=False)
            top = g.iloc[0]
            row = dict(ancestry=anc.upper(), region_id=reg, cs=l, size=len(g), purity=round(top["purity"], 3),
                       top_ID=top["ID"], top_rsid=top["rsid"], top_PIP=round(top["PIP"], 3),
                       top_z=round(top["z"], 2), top_meta_status=top["meta_status"],
                       max_abs_z=round(g["z"].abs().max(), 2), mhc=bool(top["CHR"] == 6 and 25e6 <= top["POS_hg38"] <= 34e6),
                       nearest_gene_top=nearest_pc(top["CHR"], top["POS_hg38"], G))
            row["weak_marginal"] = row["max_abs_z"] < 3
            if anc != "amr":
                ab = g[g["absent_from_pau2"]]
                row.update(n_absent_from_pau2=len(ab), pip_mass_absent=round(ab["PIP"].sum(), 3),
                           n_absent_indel=int(((ab["ID"].str.split(":").str[2].str.len() > 1) |
                                               (ab["ID"].str.split(":").str[3].str.len() > 1)).sum()),
                           top_absent_ID=ab.iloc[0]["ID"] if len(ab) else "",
                           top_absent_rsid=ab.iloc[0]["rsid"] if len(ab) else "",
                           top_absent_PIP=round(ab.iloc[0]["PIP"], 3) if len(ab) else np.nan,
                           absent_rsid_in_pau2=int(ab["rsid_in_pau2"].sum()) if len(ab) else 0)
                m = meta[meta["region_id"] == reg]
                shared = m[m["ID"].isin(set(g["ID"]))]
                row.update(meta_sets_in_region=",".join(sorted(m["signal_id"].unique())),
                           meta_match=",".join(f"{s}({n})" for s, n in shared["signal_id"].value_counts().items()))
            else:
                x = sx_var[(sx_var["region_id"] == reg) & sx_var["SNP"].isin(set(g["ID"]))]
                row.update(susiex_match=",".join(f"{r}:{c}[{cb}]({n})" for (r, c, cb), n in
                                                 x.groupby(["region_id", "cs", "carried_by"]).size().items()))
            sets.append(row)
        members.append(cs.drop(columns=["run"]))
    S = pd.DataFrame(sets)
    S.to_csv(f"{OUT}/aou_alone_sets.tsv", sep="\t", index=False)
    pd.concat(members).to_csv(f"{OUT}/aou_alone_set_variants.tsv", sep="\t", index=False)
    pd.concat(regions).to_csv(f"{OUT}/aou_alone_regions.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_colwidth", 60)
    print(S.to_string(index=False))


if __name__ == "__main__":
    main()
