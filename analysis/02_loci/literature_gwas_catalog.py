#!/usr/bin/env python3
"""
Look up signals in the GWAS Catalog: is anything already reported near them, and is it the same signal?

For each region (e.g. new_vs_pau2_regions_hg38.tsv from loci_vs_pau2.py; columns CHR start end lead_SNP
label), every Catalog association with P <= --p (default 5e-8) within the region +/- --window-kb (GRCh38)
is collected and grouped by trait class:
  alcohol     alcohol use: consumption / drinks per week / AUD / dependence / AUDIT / problematic use / binge
              (gene x alcohol interaction studies and alcohol-related organ damage count as "other")
  substance   smoking, nicotine, cannabis, opioid, illicit drugs, substance use, addiction (not medication use)
  psych       psychiatric and behavioural traits (depression, schizophrenia, bipolar, ADHD, risk taking,
              externalizing, neuroticism, educational attainment, cognition, ...)
  other       everything else
LD (r2, unphased) between our lead and each Catalog variant is computed in an LD reference (--bfile,
rsIDs; e.g. 1000 Genomes EUR) with PLINK2, so a nearby report can be told apart from the same signal.
A region is
  known_alcohol_same_signal   an alcohol association with r2 >= --r2-same (default 0.2, as LDtrait) with our lead
  alcohol_nearby_other_signal alcohol association(s) in the window, none in LD (r2 < --r2-same, or not in the reference)
  other_traits_only           associations with other traits only
  none_in_catalog             no association in the window
Outputs: <out>.tsv (one row per region) and <out>_hits.tsv (every Catalog association used, with r2).
Usage (repo root):
  python analysis/02_loci/literature_gwas_catalog.py \
      --regions results/comparison/vs_pau2/eur/new_vs_pau2_regions_hg38.tsv \
      --catalog resources/gwas_catalog/gwas-catalog-download-associations-alt-full.tsv \
      --bfile resources/1000g_ref/1kg_hg38_EUR_maf005 --plink2 plink2 \
      --out results/comparison/vs_pau2/eur/new_vs_pau2_gwas_catalog
"""
import argparse
import os
import re
import subprocess
import tempfile

import numpy as np
import pandas as pd

NOT_USE = r" x |interaction|temperature|with meals|fibrosis|liver|cirrhosis|hepat|pancrea|gamma-glutamyl|in high alcohol intake"
CLASSES = [  # first match wins; GxE interaction studies and alcohol-related organ damage are not alcohol *use*
    ("alcohol", r"alcohol|drinks per|drinking|audit|alcoholism|binge"),
    ("substance", r"smok|cigarette|nicotine|tobacco|cannabis|marijuana|opioid|cocaine|substance use|substance abuse|"
                  r"addiction|illicit drug|recreational drug|drug dependence|drug abuse"),
    ("psych", r"depress|schizo|bipolar|adhd|attention deficit|autism|anxiety|neurotic|risk[- ]taking|risk tolerance|"
              r"adventur|externaliz|impulsiv|educational attainment|cognitive|intelligence|psychiatric|suicid|ptsd|"
              r"post-traumatic|insomnia|well-being|loneliness|mood|irritab|anorexia|obsessive|tourette|chronotype"),
]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--regions", required=True)
    p.add_argument("--catalog", required=True, help="gwas-catalog-download-associations-alt-full.tsv")
    p.add_argument("--bfile", required=True, help="LD reference (rsID variant IDs), same build as the regions")
    p.add_argument("--plink2", default="plink2")
    p.add_argument("--out", required=True)
    p.add_argument("--window-kb", type=int, default=500)
    p.add_argument("--p", type=float, default=5e-8)
    p.add_argument("--r2-same", type=float, default=0.2)
    p.add_argument("--extra", nargs="*", default=[], metavar="TSV:AUTHOR:YEAR:TRAIT",
                   help="published loci not (yet) in the Catalog: TSV with rsID, CHR, POS_hg38, P (e.g. Icick 2025 "
                        "resources/published/icick2025/S1_gws_loci.tsv:Icick R:2025:Alcohol use disorder)")
    return p.parse_args()


def trait_class(t):
    t = t.lower()
    if re.search(NOT_USE, t):
        return "other"
    for name, rx in CLASSES:
        if re.search(rx, t):
            return name
    return "other"


def ld_with_lead(a, lead, snps):
    """r2 between `lead` and `snps` in the reference (NaN if either is missing)."""
    with tempfile.TemporaryDirectory() as tmp:
        with open(f"{tmp}/snps.txt", "w") as fh:
            fh.write("\n".join(set(snps) | {lead}) + "\n")
        r = subprocess.run([a.plink2, "--bfile", a.bfile, "--extract", f"{tmp}/snps.txt", "--r2-unphased", "--ld-snp", lead, "--ld-window-kb", "100000",
                            "--ld-window", "999999", "--ld-window-r2", "0", "--out", f"{tmp}/ld"], capture_output=True, text=True)
        f = f"{tmp}/ld.vcor"
        if r.returncode != 0 or not os.path.exists(f):
            return {}
        d = pd.read_csv(f, sep=r"\s+")
        return dict(zip(d["ID_B"], d["UNPHASED_R2"]))


def main():
    a = parse_args()
    w = a.window_kb * 1000
    reg = pd.read_csv(a.regions, sep="\t", dtype={"CHR": str})
    cols = ["FIRST AUTHOR", "DATE", "PUBMEDID", "DISEASE/TRAIT", "MAPPED_TRAIT", "CHR_ID", "CHR_POS", "SNPS",
            "STRONGEST SNP-RISK ALLELE", "P-VALUE", "MAPPED_GENE", "STUDY ACCESSION", "INITIAL SAMPLE SIZE"]
    cat = pd.read_csv(a.catalog, sep="\t", usecols=cols, dtype=str, low_memory=False)
    cat["P"] = pd.to_numeric(cat["P-VALUE"], errors="coerce")
    cat["POS"] = pd.to_numeric(cat["CHR_POS"], errors="coerce")
    cat = cat[(cat["P"] <= a.p) & cat["POS"].notna() & cat["CHR_ID"].isin(set(reg["CHR"]))]
    for spec in a.extra:  # e.g. Icick 2025, not curated by the Catalog yet
        path, author, year, trait = spec.split(":")
        x = pd.read_csv(path, sep="\t", dtype={"CHR": str})
        x = x.dropna(subset=["POS_hg38"])
        sample = x["sample"] + " " if "sample" in x else ""
        cat = pd.concat([cat, pd.DataFrame({
            "FIRST AUTHOR": author, "DATE": year, "PUBMEDID": "not in Catalog", "DISEASE/TRAIT": trait + " (" + sample.str.strip() + ")",
            "MAPPED_TRAIT": trait, "CHR_ID": x["CHR"], "CHR_POS": x["POS_hg38"].astype(int).astype(str), "SNPS": x["rsID"],
            "STRONGEST SNP-RISK ALLELE": x["rsID"], "P-VALUE": x["P"].astype(str), "MAPPED_GENE": x.get("gene", ""),
            "STUDY ACCESSION": "not in Catalog", "INITIAL SAMPLE SIZE": "", "P": x["P"], "POS": x["POS_hg38"]})],
            ignore_index=True)
        print(f"Added {len(x)} associations from {path} ({author} {year})")
    cat["class"] = (cat["DISEASE/TRAIT"].fillna("") + " | " + cat["MAPPED_TRAIT"].fillna("")).map(trait_class)
    print(f"Catalog associations with P <= {a.p:g} on the regions' chromosomes: {len(cat):,}")

    rows, hits = [], []
    for _, r in reg.iterrows():
        lo, hi = int(r["start"]) - w, int(r["end"]) + w
        h = cat[(cat["CHR_ID"] == r["CHR"]) & cat["POS"].between(lo, hi)].copy()
        lead_pos = int(r["lead_POS_hg38"]) if "lead_POS_hg38" in r else int((r["start"] + r["end"]) / 2)
        h["dist_kb"] = ((h["POS"] - lead_pos).abs() / 1000).round(1)
        h["rsid"] = h["SNPS"].str.extract(r"(rs\d+)")[0]
        ld = ld_with_lead(a, r["lead_SNP"], h["rsid"].dropna()) if len(h) else {}
        h["r2_with_lead"] = h["rsid"].map(ld)
        h.loc[h["rsid"] == r["lead_SNP"], "r2_with_lead"] = 1.0
        h.insert(0, "lead_SNP", r["lead_SNP"])
        hits.append(h)

        def summary(cls):
            x = h[h["class"] == cls].sort_values(["r2_with_lead", "P"], ascending=[False, True])
            if x.empty:
                return ".", np.nan, 0
            best = x.iloc[0]
            return (f"{best['rsid']} r2={best['r2_with_lead']:.2f} {best['dist_kb']}kb P={best['P']:.0e} "
                    f"{best['DISEASE/TRAIT']} ({best['FIRST AUTHOR']} {str(best['DATE'])[:4]})",
                    x["r2_with_lead"].max(), x["PUBMEDID"].nunique())
        alc, alc_r2, alc_n = summary("alcohol")
        sub, sub_r2, _ = summary("substance")
        psy, psy_r2, _ = summary("psych")
        status = ("known_alcohol_same_signal" if alc_r2 >= a.r2_same else
                  "alcohol_nearby_other_signal" if alc_n else
                  "other_traits_only" if len(h) else "none_in_catalog")
        other = h[h["class"] == "other"]["MAPPED_TRAIT"].fillna(h["DISEASE/TRAIT"]).value_counts().head(4)
        rows.append({**{k: r[k] for k in r.index}, "n_catalog_assoc": len(h), "n_alcohol_papers": alc_n,
                     "alcohol_best": alc, "alcohol_max_r2": alc_r2, "substance_best": sub, "substance_max_r2": sub_r2,
                     "psych_best": psy, "psych_max_r2": psy_r2,
                     "other_traits_top": "; ".join(f"{t} ({n})" for t, n in other.items()) or ".", "catalog_status": status})
    res = pd.DataFrame(rows)
    res.to_csv(f"{a.out}.tsv", sep="\t", index=False)
    pd.concat(hits).to_csv(f"{a.out}_hits.tsv", sep="\t", index=False)
    print(f"Status: {res['catalog_status'].value_counts().to_dict()}")
    for _, r in res.iterrows():
        print(f"  {r['label']:28s} {r['catalog_status']:28s} alcohol: {r['alcohol_best']}")
        if r["catalog_status"] != "known_alcohol_same_signal":
            print(f"  {'':28s} {'':28s} substance: {r['substance_best']}\n  {'':57s} psych: {r['psych_best']}")


if __name__ == "__main__":
    main()
