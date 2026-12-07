#!/usr/bin/env python3
"""
Summary-level files uploaded to the Workbench for the fine-mapping with the AoU LD reference (workbench notebook 10):
primary SuSiE-RSS of the meta-analyses, SuSiEx and the AoU-alone fine-mapping.

  finemap_regions_hg38.tsv   union of the loci of every AUD analysis below, each locus +- --flank (50 kb, as S2),
                             overlapping ones merged; region_id chr start end (fine-mapping window, hg38),
                             start_pad end_pad (+- --pad, what the LD reference extracts), sources, leads
  meta_<anc>_regions.tsv.gz  the AoU + PAU2 meta-analysis (whole `_QCed_hetstd` file) restricted to the padded regions
  polyfun_priors_regions.tsv.gz  (--priors) MarkerName SNPVAR: S3 PolyFun per-SNP priors (approach 2, fitted on the
                             EUR meta-analysis and used for AFR and EAS too) for every meta-analysis variant of the
                             three region files, matched on hg19 CHR:POS + unordered alleles

Loci (hg38, independent_loci.py): AoU + PAU2 EUR, AFR, EAS; AoU + PAU2 cross-ancestry without SAS; AoU alone EUR,
AFR, AMR.

  python make_aou_ld_upload.py --out-dir work/finemapping/aou_upload
  python make_aou_ld_upload.py --out-dir work/finemapping/aou_upload --priors-only \
      --priors work/finemapping/AoU_PAU2_AUD_EUR/s03/AoU_PAU2_AUD_EUR.priors.tsv.gz
    (--priors-only: priors for the region files already in --out-dir, which are not rewritten)
"""
import argparse
import os

import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
IND = os.path.join(REPO, "results", "independent")
LOCI = {
    "meta_EUR": f"{IND}/per_ancestry/AUD_AoU_PAU2_EUR.loci.tsv",
    "meta_AFR": f"{IND}/per_ancestry/AUD_AoU_PAU2_AFR.loci.tsv",
    "meta_EAS": f"{IND}/per_ancestry/AUD_AoU_PAU2_EAS.loci.tsv",
    "meta_cross_noSAS": f"{IND}/cross/AUD_AoU_PAU2_cross_noSAS_EURref.loci.tsv",
    "AoU_EUR": f"{IND}/per_ancestry/AoU_AUD_EUR.loci.tsv",
    "AoU_AFR": f"{IND}/per_ancestry/AoU_AUD_AFR.loci.tsv",
    "AoU_AMR": f"{IND}/per_ancestry/AoU_AUD_AMR.loci.tsv",
}
FULL = os.path.join(REPO, "results", "meta", "per_ancestry", "full")
METAS = {a: f"{FULL}/AUD_AoU_PAU2_{a}_QCed_hetstd.tsv.gz" for a in ("eur", "afr", "eas")}
KEEP_COLS = ["MarkerName", "Allele1", "Allele2", "Freq1", "Weight", "Zscore", "P-value", "Direction", "N_STUDIES",
             "BETA_std", "SE_std", "CHR", "POS", "CHR_hg38", "POS_hg38", "RSID"]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--flank", type=int, default=50_000)
    p.add_argument("--pad", type=int, default=250_000)
    p.add_argument("--priors", default=None, help="S3 <name>.priors.tsv.gz (CHR BP SNP A1 A2 SNPVAR, hg19)")
    p.add_argument("--priors-only", action="store_true", help="only write the priors file for existing region files")
    a = p.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    if a.priors_only:
        write_priors(a.out_dir, a.priors)
        return

    parts = []
    for src, f in LOCI.items():
        d = pd.read_csv(f, sep="\t")
        d["source"] = src
        parts.append(d[["CHR", "start", "end", "lead_SNP", "source"]])
        print(f"{src}: {len(d)} loci")
    L = pd.concat(parts).sort_values(["CHR", "start"])
    L["s"] = (L["start"] - a.flank).clip(lower=1)
    L["e"] = L["end"] + a.flank
    rows = []
    for c, g in L.groupby("CHR", sort=True):
        cur = None
        for _, r in g.iterrows():
            if cur is not None and r["s"] <= cur["end"]:
                cur["end"] = max(cur["end"], r["e"])
                cur["sources"].add(r["source"])
                cur["leads"].add(r["lead_SNP"])
            else:
                if cur is not None:
                    rows.append(cur)
                cur = {"chr": int(c), "start": int(r["s"]), "end": int(r["e"]), "sources": {r["source"]},
                       "leads": {r["lead_SNP"]}}
        rows.append(cur)
    R = pd.DataFrame(rows)
    R["region_id"] = [f"R{i + 1:03d}_chr{c}_{s}" for i, (c, s) in enumerate(zip(R["chr"], R["start"]))]
    R["start_pad"] = (R["start"] - a.pad).clip(lower=1)
    R["end_pad"] = R["end"] + a.pad
    R["length_kb"] = ((R["end"] - R["start"]) / 1000).round(1)
    R["sources"] = R["sources"].map(lambda s: ",".join(sorted(s)))
    R["leads"] = R["leads"].map(lambda s: ",".join(sorted(s)))
    R = R[["region_id", "chr", "start", "end", "start_pad", "end_pad", "length_kb", "sources", "leads"]]
    out = os.path.join(a.out_dir, "finemap_regions_hg38.tsv")
    R.to_csv(out, sep="\t", index=False)
    print(f"{len(R)} regions on {R['chr'].nunique()} chromosomes; window length median {R['length_kb'].median()} kb, "
          f"max {R['length_kb'].max()} kb; padded total {((R['end_pad'] - R['start_pad']).sum() / 1e6):.0f} Mb -> {out}")

    for anc, f in METAS.items():
        keep = []
        for ch in pd.read_csv(f, sep="\t", usecols=KEEP_COLS, chunksize=2_000_000,
                              dtype={"CHR_hg38": str, "Direction": str}):
            ch = ch[pd.to_numeric(ch["CHR_hg38"], errors="coerce").notna()]
            ch["CHR_hg38"] = ch["CHR_hg38"].astype(int)
            m = pd.Series(False, index=ch.index)
            for _, r in R.iterrows():
                m |= (ch["CHR_hg38"] == r["chr"]) & ch["POS_hg38"].between(r["start_pad"], r["end_pad"])
            keep.append(ch[m])
        d = pd.concat(keep)
        o = os.path.join(a.out_dir, f"meta_{anc}_regions.tsv.gz")
        d.to_csv(o, sep="\t", index=False)
        print(f"{anc}: {len(d):,} meta variants in the padded regions ({(d['N_STUDIES'] >= 2).sum():,} in both "
              f"studies) -> {o} ({os.path.getsize(o) / 1e6:.1f} MB)")
    if a.priors:
        write_priors(a.out_dir, a.priors)


def allele_key(chrom, pos, x1, x2):
    x1, x2 = x1.astype(str).str.upper(), x2.astype(str).str.upper()
    lo, hi = x1.where(x1 < x2, x2), x2.where(x1 < x2, x1)
    return chrom.astype(int).astype(str) + ":" + pos.astype(int).astype(str) + ":" + lo + ":" + hi


def write_priors(out_dir, priors):
    if not priors:
        raise SystemExit("--priors is required")
    m = pd.concat([pd.read_csv(os.path.join(out_dir, f"meta_{anc}_regions.tsv.gz"), sep="\t",
                               usecols=["MarkerName", "Allele1", "Allele2", "CHR", "POS"], dtype={"CHR": str})
                   for anc in METAS])
    m["CHR"] = pd.to_numeric(m["CHR"], errors="coerce")       # hg19 X etc.: no PolyFun prior (autosomes only)
    m = m.dropna(subset=["CHR", "POS"]).drop_duplicates("MarkerName")
    m["key"] = allele_key(m["CHR"], m["POS"], m["Allele1"], m["Allele2"])
    chrs = set(m["CHR"].astype(int))
    parts = []
    for ch in pd.read_csv(priors, sep="\t", usecols=["CHR", "BP", "A1", "A2", "SNPVAR"], chunksize=2_000_000):
        ch = ch[ch["CHR"].isin(chrs)]
        ch["key"] = allele_key(ch["CHR"], ch["BP"], ch["A1"], ch["A2"])
        parts.append(ch.loc[ch["key"].isin(set(m["key"])), ["key", "SNPVAR"]])
    pr = pd.concat(parts).drop_duplicates("key").set_index("key")["SNPVAR"]
    m["SNPVAR"] = m["key"].map(pr)
    o = os.path.join(out_dir, "polyfun_priors_regions.tsv.gz")
    m.loc[m["SNPVAR"].notna(), ["MarkerName", "SNPVAR"]].to_csv(o, sep="\t", index=False, float_format="%.4g")
    print(f"PolyFun priors: {int(m['SNPVAR'].notna().sum()):,} of {len(m):,} meta variants in the regions have a prior "
          f"(the rest get their region median in the fine-mapping) -> {o} ({os.path.getsize(o) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
