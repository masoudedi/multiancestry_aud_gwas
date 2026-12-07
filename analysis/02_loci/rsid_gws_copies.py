"""rsID-keyed copies of the GWS rows of the per-ancestry and cross-ancestry meta-analyses, for independent_loci.py and
loci_vs_pau2.py, which match on MarkerName = rsID (the meta-analyses are keyed on hg19 position + alleles).
MarkerName becomes the RSID and the original key is kept as KEY; an rsID on two keys keeps the smaller P.
<name>.rsid.metal.tsv.gz has only the METAL columns.
Usage (from results/): python ../analysis/02_loci/rsid_gws_copies.py independent/per_ancestry/inputs [PHENO]
PHENO = AUD (default) or AUD_inout."""
import sys, pandas as pd

M = "meta/per_ancestry"
outdir = sys.argv[1]
PH = sys.argv[2] if len(sys.argv) > 2 else "AUD"
NAMES = [f"{PH}_AoU_PAU2_eur_QCed_hetstd", f"{PH}_AoU_PAU2_afr_QCed_hetstd", f"{PH}_AoU_PAU2_eas_QCed_hetstd",
         f"{PH}_AoU_PAU2_cross_ancestry_QCed_hetstd", f"{PH}_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd",
         f"{PH}_AoU_cross_ancestry_QCed"]  # the AoU-only STDERR meta has no _hetstd version (het_retest.py: SAMPLESIZE only)
METAL = ["MarkerName", "Allele1", "Allele2", "Freq1", "FreqSE", "MinFreq", "MaxFreq", "Weight", "Zscore", "P-value",
         "Direction", "HetISq", "HetChiSq", "HetDf", "HetPVal"]
for n in NAMES:
    d = pd.read_csv(f"{M}/{n}.gws.tsv.gz", sep="\t", dtype={"CHR": str, "CHR_hg38": str})
    n0 = len(d)
    d = d.rename(columns={"MarkerName": "KEY"})
    d.insert(0, "MarkerName", d["RSID"])
    no_rs = d.MarkerName.isna().sum()
    d = d.dropna(subset=["MarkerName"]).sort_values("P-value")
    dup = d.MarkerName.duplicated().sum()
    d = d.drop_duplicates("MarkerName")
    d.to_csv(f"{outdir}/{n}.rsid.gws.tsv.gz", sep="\t", index=False)
    if "Zscore" in d:
        d[[c for c in METAL if c in d]].to_csv(f"{outdir}/{n}.rsid.metal.tsv.gz", sep="\t", index=False)
    print(f"{n}: GWS rows {n0:,}; no rsID {no_rs}; duplicate rsID dropped {dup}; written {len(d):,}")
