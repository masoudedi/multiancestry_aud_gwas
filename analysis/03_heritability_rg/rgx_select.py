#!/usr/bin/env python3
"""
Step B of the external genetic-correlation screen: choose the OpenGWAS datasets to download.

PGC-MDD 2025 fetched "full summary statistics for phenotypes returned by the query". Our query returned ~4,800
datasets, most of them molecular or imaging traits, so the rules below were fixed before any rg was computed:

  1. exact rsID match between the PheWAS hit and a looked-up variant (the PheWAS also returns other variants at the
     same position, mostly indels);
  2. population: European (EUR panel) or African American / Afro-Caribbean / Sub-Saharan African (AFR panel);
     other populations have no AUD GWAS with a matching LD reference here;
  3. not a molecular or imaging-derived trait: batches eqtl-a (cis-eQTL), prot-a/b/c (proteins), met-a/c/d
     (metabolites), ubm-a/b (brain MRI phenotypes); ukb-d rows of category "Metabolites"; ebi-a rows from the UK
     Biobank NMR metabolomics study (PMID 35213538) or whose trait name is a metabolite, lipoprotein subclass,
     protein, cytokine, immune-cell, antibody or microbiome measure (regex MOLECULAR below);
  4. sample size: N >= 20,000 and, for case-control datasets, >= 1,000 cases (LDSC needs this to estimate h2);
  5. one dataset per trait: trait names are normalised (case, punctuation, "(UKB data field ...)", the test
     qualifiers "(Firth correction)" / "(SPA correction)" and FinnGen's "(more / no controls excluded)") and, within a name, the dataset with the largest effective N is kept
     (N_eff = 4/(1/ncase + 1/ncontrol) for case-control, N otherwise). The others are listed as alternatives.
  6. the AUD summary statistics themselves are not excluded; datasets that contain alcohol-dependence or AUD
     phenotypes are flagged (they test the same trait in an overlapping or independent sample).

Output: <out>/phewas/selected_opengwas.tsv (one row per kept dataset, with its PheWAS evidence: number of AUD lookup
        variants with P < 1e-5, the strongest one) and <out>/phewas/selection_log.tsv (every dataset and the rule
        that removed it).
Usage : python rgx_select.py results/rg_traits/panukb
"""
import re
import sys

import numpy as np
import pandas as pd

DROP_BATCH = {"eqtl-a", "prot-a", "prot-b", "prot-c", "met-a", "met-b", "met-c", "met-d", "ubm-a", "ubm-b"}
MOLECULAR = re.compile(
    r"(levels? in |ratio in |to total lipids|lipoprotein particle|phosphatidyl|sphingomyelin|triacylglycerol|"
    r"ceramide|cholesteryl ester|\bmeasurement\b|abundance|antibody|seropositivity|\bigg\b|\bcd\d+|hla dr|"
    r" on (naive|memory|transitional|effector|cm |em |b cell|t cell|natural killer|monocyte)|"
    r"interleukin|chemokine|\bccl\d+|\bcxcl\d+|_\[m[+-])", re.I)
MOLECULAR_PMID = {35213538.0}
POP = {"European": "EUR", "African American or Afro-Caribbean": "AFR", "Sub-Saharan African": "AFR"}
ALCOHOL = re.compile(r"alcohol (dependence|use disorder)|alcoholism|alcohol-related disorders|"
                     r"mental and behavioural disorders due to (use of )?alcohol|alcohol abuse|AUDIT", re.I)


def norm(t):
    t = str(t).lower()
    t = re.sub(r"\(ukb data field [^)]*\)", "", t)
    t = re.sub(r"\((firth|spa) correction\)|\((more|no) controls excluded\)", "", t)  # same GWAS, other test/controls
    t = re.sub(r"[^a-z0-9]+", " ", t)
    return re.sub(r"\s+", " ", t).strip()


def main():
    out = sys.argv[1]
    snps = set(open(f"{out}/phewas/lookup_snps.txt").read().split())
    h = pd.read_csv(f"{out}/phewas/phewas_hits.tsv", sep="\t", dtype={"rsid": str, "id": str})
    h["p"] = pd.to_numeric(h["p"], errors="coerce")
    g = pd.read_csv(f"{out}/phewas/gwasinfo_hits.tsv", sep="\t", low_memory=False)
    g["batch2"] = g["id"].str.rsplit("-", n=1).str[0]
    hx = h[h["rsid"].isin(snps)]
    ev = hx.sort_values("p").groupby("id").agg(n_lookup_variants=("rsid", "nunique"), best_variant=("rsid", "first"),
                                                best_p=("p", "first")).reset_index()
    g = g.merge(ev, on="id", how="left")
    g["n_lookup_variants"] = g["n_lookup_variants"].fillna(0).astype(int)
    g["panel"] = g["population"].map(POP)
    nc, nt, n = (pd.to_numeric(g[c], errors="coerce") for c in ("ncase", "ncontrol", "sample_size"))
    cc = nc.notna() & nt.notna() & (nc > 0) & (nt > 0)
    g["case_control"] = cc
    g["n_eff"] = np.where(cc, 4 / (1 / nc.where(cc, 1) + 1 / nt.where(cc, 1)), n)
    g["n_total"] = np.where(cc, nc.fillna(0) + nt.fillna(0), n)
    g["trait_norm"] = g["trait"].map(norm)
    g["alcohol_dependence_trait"] = g["trait"].astype(str).str.contains(ALCOHOL)

    reason = pd.Series("", index=g.index)

    def rule(mask, why):
        m = mask & (reason == "")
        reason[m] = why

    rule(g["n_lookup_variants"] == 0, "1 hit only at a different variant at the same position")
    rule(g["panel"].isna(), "2 population without matching AUD GWAS / LD reference")
    rule(g["batch2"].isin(DROP_BATCH), "3 molecular or imaging batch")
    rule((g["batch2"] == "ukb-d") & (g["category"] == "Metabolites"), "3 molecular trait (ukb-d metabolites)")
    rule((g["batch2"] == "ebi-a") & (g["pmid"].isin(MOLECULAR_PMID) | g["trait"].astype(str).str.contains(MOLECULAR, regex=True)),
         "3 molecular trait (GWAS Catalog)")
    rule(pd.Series(g["n_total"] < 20000, index=g.index).fillna(True), "4 N < 20,000")
    rule(cc & (nc < 1000), "4 fewer than 1,000 cases")
    keep = reason == ""
    k = g[keep].sort_values("n_eff", ascending=False)
    first = ~k.duplicated(["panel", "trait_norm"])
    alt = k[~first].groupby(["panel", "trait_norm"])["id"].apply(lambda s: ",".join(s)).rename("alternatives")
    reason[k.index[~first]] = "5 duplicate trait (larger dataset kept)"
    sel = k[first].merge(alt, left_on=["panel", "trait_norm"], right_index=True, how="left")
    g["selection"] = reason.replace("", "selected")
    cols = ["id", "trait", "panel", "population", "batch2", "case_control", "sample_size", "ncase", "ncontrol",
            "n_eff", "pmid", "author", "year", "consortium", "category", "subcategory", "build", "nsnp",
            "n_lookup_variants", "best_variant", "best_p", "alcohol_dependence_trait", "trait_norm"]
    g[cols + ["selection"]].to_csv(f"{out}/phewas/selection_log.tsv", sep="\t", index=False)
    sel[cols + ["alternatives"]].sort_values(["panel", "batch2", "id"]).to_csv(
        f"{out}/phewas/selected_opengwas.tsv", sep="\t", index=False)
    print(g["selection"].value_counts().to_string())
    print(sel.groupby(["panel", "batch2"]).size().to_string())
    print(f"selected: {len(sel)} datasets")


if __name__ == "__main__":
    main()
