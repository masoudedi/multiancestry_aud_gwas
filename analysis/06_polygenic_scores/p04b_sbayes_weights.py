#!/usr/bin/env python3
"""
SBayesR / SBayesRC .snpRes -> PRS weight files keyed by AoU ID.

All SNPs in the .snpRes are scored, including those GCTB imputed (--impute-summary). This matters here: the N_eff >= 0.8
x max filter keeps only ~0.49 M of the 1.15 M HapMap3 SNPs, because the public PAU2 AUD EUR file has MVP for only about
half of HapMap3 (bimodal N_eff), so GCTB imputes the rest from the LD reference (the GCTB-recommended practice).
A1Effect is divided by --scale (p04_sbayes.sh multiplies b and se by 1000 so that GCTB's 6-decimal output keeps
precision; the scale is irrelevant for the standardised PGS but kept so weights are on the N_eff-standardised scale).
SNPs are mapped by rsID to the AoU variant map (RSID = dbSNP 156); p05 checks the alleles (non-matching -> dropped).
AoU map SNPs are biallelic, non-ambiguous SNVs, so strand-ambiguous HapMap3 SNPs are not scored.
Usage: python -I p04b_sbayes_weights.py --map aou_snv_map.tsv.gz --train EUR --dir sbayes/
"""
import argparse
import os

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True)
    ap.add_argument("--train", required=True)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--scale", type=float, default=1000.0, help="p04_sbayes.sh SCALE")
    a = ap.parse_args()
    m = pd.read_csv(a.map, sep="\t", usecols=["ID", "RSID"])
    m = m[m["RSID"].notna() & (m["RSID"] != ".")]
    m = m[~m["RSID"].duplicated(keep=False)]
    for meth in ("SBayesR", "SBayesRC"):
        f = os.path.join(a.dir, f"{a.train}_{meth}.snpRes")
        r = pd.read_csv(f, sep=r"\s+", usecols=["Name", "A1", "A1Effect"])
        w = r.merge(m, left_on="Name", right_on="RSID")
        w = w[["ID", "A1"]].assign(**{f"{a.train}_{meth}": w["A1Effect"].values / a.scale}).rename(columns={"A1": "EA"})
        w.to_csv(os.path.join(a.dir, f"{a.train}_{meth}.weights.tsv.gz"), sep="\t", index=False,
                 compression="gzip", float_format="%.5g")
        msg = (f"{a.train}_{meth}: {len(r):,} SNPs in snpRes ({(r['A1Effect'] == 0).sum():,} with A1Effect printed as 0); "
               f"{len(w):,} mapped to an AoU SNV by rsID; A1Effect / {a.scale:g}")
        print(msg)
        open(os.path.join(a.dir, f"{a.train}_{meth}.weights.log"), "w").write(msg + "\n")


if __name__ == "__main__":
    main()
