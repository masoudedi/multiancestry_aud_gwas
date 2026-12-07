#!/usr/bin/env python3
"""
Credible sets of the primary fine-mapping (PolyFun priors + SuSiE-RSS, L <= 10, AoU in-sample LD; workbench notebook
11) of the AoU + PAU2 EUR, AFR and EAS meta-analyses, and the reported subset.

Inputs:
  <FM_RESULTS>/<name>/v2/<name>.s17w.{summary,cs,pip,alpha}.tsv.gz   Workbench export (summary level only)
  <FM_RESULTS>/<name>/windows.tsv                                    fine-mapping windows of the loci (s02_windows.py)
  <AOU_UPLOAD>/finemap_regions_hg38.tsv, meta_<anc>_regions.tsv.gz   make_aou_ld_upload.py (regions, rsIDs)
Credible-set membership is rebuilt from alpha (variants by decreasing alpha until the cumulative alpha reaches 0.95,
as susieR's susie_get_cs), because the export keeps at most 50 IDs per set.
Reported sets: region outside the MHC (chr6:25-34 Mb), overlapping the window of a genome-wide significant locus, and
with marginal support (largest |z| in the set >= 3).

Outputs:
  <FM_RESULTS>/<name>/v2/<name>.s17w.credible_sets.tsv   one row per credible set: size, purity, top variant (rsID, PIP,
                                                          z), variants with PIP >= 0.5, nearest protein-coding gene,
                                                          positive controls, reported flag
  <FM_RESULTS>/S17W_credible_sets_reported.tsv            the reported sets of all three ancestry groups
Usage: python3 analysis/04_finemapping_gene_mapping/finemap_credible_sets.py
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.environ.get("FM_RESULTS", os.path.abspath(os.path.join(HERE, "../../results/finemapping")))
META = os.environ.get("AOU_UPLOAD", "work/finemapping/aou_upload")
GENES = os.environ.get("GENES_HG38", "resources/gene_annotation/gencode_v39_genes_hg38.tsv")
CONTROLS = os.path.join(HERE, "config", "positive_controls.tsv")
MHC = (6, 25_000_000, 34_000_000)
NAMES = {"eur": "AoU_PAU2_AUD_EUR", "afr": "AoU_PAU2_AUD_AFR", "eas": "AoU_PAU2_AUD_EAS"}


def trim(a, b):
    """Minimal representation of an allele pair: shared suffix, then shared prefix removed."""
    while len(a) > 1 and len(b) > 1 and a[-1] == b[-1]:
        a, b = a[:-1], b[:-1]
    while len(a) > 1 and len(b) > 1 and a[0] == b[0]:
        a, b = a[1:], b[1:]
    return a, b


def rsid_map(anc):
    """chr:pos:sorted-alleles (hg38, trimmed) -> rsID, from the meta-analysis rows of the fine-mapping regions."""
    m = pd.read_csv(f"{META}/meta_{anc}_regions.tsv.gz", sep="\t",
                    usecols=["Allele1", "Allele2", "CHR_hg38", "POS_hg38", "RSID"], dtype={"CHR_hg38": str})
    m = m.dropna(subset=["CHR_hg38", "POS_hg38", "RSID"])
    keys = [f"{str(c).replace('chr', '')}:{int(p)}:{':'.join(sorted(trim(str(a).upper(), str(b).upper())))}"
            for c, p, a, b in zip(m["CHR_hg38"], m["POS_hg38"], m["Allele1"], m["Allele2"])]
    return dict(zip(keys, m["RSID"]))


def id_key(i):
    """AoU variant ID chrC:POS:REF:ALT -> the key of rsid_map."""
    c, p, r, a = i.split(":")[:4]
    return f"{c.replace('chr', '')}:{p}:{':'.join(sorted(trim(r, a)))}"


def nearest_gene(genes, chrom, pos):
    g = genes[genes["chr"] == str(chrom)]
    if g.empty:
        return ""
    d = np.where((g["start"] <= pos) & (g["end"] >= pos), 0, np.minimum(abs(g["start"] - pos), abs(g["end"] - pos)))
    i = int(np.argmin(d))
    return f"{g['gene_symbol'].iloc[i]}" + ("" if d[i] == 0 else f" ({d[i] / 1000:.0f} kb)")


def main():
    genes = pd.read_csv(GENES, sep="\t", dtype={"chr": str})
    genes = genes[genes["gene_type"] == "protein_coding"]
    ctrl = pd.read_csv(CONTROLS, sep="\t").set_index("rsid")
    regions = pd.read_csv(f"{META}/finemap_regions_hg38.tsv", sep="\t").set_index("region_id")
    allcs = []
    for anc, name in NAMES.items():
        d = f"{R}/{name}"
        sm = pd.read_csv(f"{d}/v2/{name}.s17w.summary.tsv.gz", sep="\t")
        cs = pd.read_csv(f"{d}/v2/{name}.s17w.cs.tsv.gz", sep="\t")
        pip = pd.read_csv(f"{d}/v2/{name}.s17w.pip.tsv.gz", sep="\t")
        al = pd.read_csv(f"{d}/v2/{name}.s17w.alpha.tsv.gz", sep="\t")
        rs = rsid_map(anc)
        pip["rsid"] = [rs.get(id_key(i), "") for i in pip["ID"]]
        sm = sm.join(regions[["chr", "start", "end"]], on="region_id")
        mhc = set(sm.loc[(sm["chr"] == MHC[0]) & (sm["end"] >= MHC[1]) & (sm["start"] <= MHC[2]), "region_id"])
        win = pd.read_csv(f"{d}/windows.tsv", sep="\t")
        sm["windows"] = [list(win.loc[(win["CHR"] == r["chr"]) & (win["start_hg38"] <= r["end"])
                                      & (win["end_hg38"] >= r["start"]), "window"]) for _, r in sm.iterrows()]
        smi = sm.set_index("region_id")
        rows = []
        for _, c in cs.iterrows():
            p = pip[pip["region_id"] == c["region_id"]].set_index("ID")
            a = al[(al["region_id"] == c["region_id"]) & (al["cs"] == c["cs"])].sort_values("alpha", ascending=False)
            k = int(np.searchsorted(a["alpha"].cumsum().values, 0.95) + 1)
            ids = list(a["ID"].iloc[:k])
            members = p.loc[[i for i in ids if i in p.index]]
            top = members.sort_values("PIP", ascending=False).iloc[0]
            chrom, pos = int(top.name.split(":")[0].replace("chr", "")), int(top["BP"])
            rsids = set(members["rsid"])
            max_z = float(members["z"].abs().max())
            rows.append({"ancestry": anc.upper(), "region_id": c["region_id"], "mhc": c["region_id"] in mhc,
                         "cs": c["cs"], "size": int(c["size"]), "purity": round(c["purity"], 3), "top_ID": top.name,
                         "top_rsid": top["rsid"], "top_PIP": round(top["PIP"], 4), "top_z": round(top["z"], 2),
                         "top_prior_imputed": top["prior_imputed"], "n_PIP_0.5": int((members["PIP"] >= 0.5).sum()),
                         "PIP_0.5_variants": ",".join(f"{r_ or i}:{v:.2f}" for i, r_, v in
                                                      zip(members.index, members["rsid"], members["PIP"]) if v >= 0.5),
                         "nearest_gene_top": nearest_gene(genes, chrom, pos),
                         "positive_controls": ",".join(f"{x}({ctrl.loc[x, 'gene']})" for x in ctrl.index if x in rsids),
                         "max_abs_z_in_set": round(max_z, 2), "weak_marginal": max_z < 3,
                         "locus_windows": ",".join(smi.loc[c["region_id"], "windows"]),
                         "variants": ",".join(f"{r_ or i}" for i, r_ in zip(members.index, members["rsid"]))})
        out = pd.DataFrame(rows)
        out["reported"] = ~out["mhc"] & (out["locus_windows"].fillna("") != "") & ~out["weak_marginal"]
        out.to_csv(f"{d}/v2/{name}.s17w.credible_sets.tsv", sep="\t", index=False)
        allcs.append(out)
        x = out[out["reported"]]
        print(f"{anc.upper()}: {len(out)} credible sets, {len(x)} reported at {x['region_id'].nunique()} regions; "
              f"median size {x['size'].median():.0f}; single-variant sets {int((x['size'] == 1).sum())}")
    allcs = pd.concat(allcs, ignore_index=True)
    allcs[allcs["reported"]].drop(columns=["reported"]).to_csv(f"{R}/S17W_credible_sets_reported.tsv", sep="\t",
                                                              index=False)


if __name__ == "__main__":
    main()
