#!/usr/bin/env python3
"""
Harmonise a PRS training GWAS to the AoU srWGS variant IDs (p01 map) and add the PGC-MDD 2025 SNP filters as flags.

Training sets (leave-AoU-out = our meta-analysis without AoU, i.e. PAU2 public summary statistics only):
  EUR    PAU2 AUD EUR (AUD_EUR_Aug2023; N_eff max 352,373; no UKB AUDIT-P)          "European-ancestry training"
  MULTI  PAU2 AUD EUR + AFR + EAS, METAL SAMPLESIZE (our cross-ancestry scheme)      "multi-ancestry training"

Join: hg19 chromosome + position + unordered allele pair (biallelic, non-ambiguous SNVs only; no strand flips).
Effect sizes: per-allele effects on the standardised (N_eff) scale from Z, EAF and N:
  BETA = Z / sqrt(2p(1-p)(N + Z^2)),  SE = BETA / Z
(the scale PAU2 used to back-calculate Effect/SE, and the one SBayesR/RC and PRS-CS expect for N_eff-weighted metas).

Flags (PGC-MDD 2025, STAR Methods "Out of sample prediction" / "PGS association in participants with non-European
ancestry"):
  N80    N_eff >= 0.8 x max(N_eff)                                         (both arms)
  MAF05  training MAF > 0.05                                               (EUR arm)
  MAF10  training MAF > 0.10                                               (cross-ancestry arm)
  INFO filters do not apply: AoU target genotypes are WGS calls; PAU2 sumstats carry no INFO.

Usage:
  python -I p02_training.py --name EUR --pau2 AUD_EUR_Aug2023.txt --map aou_snv_map.tsv.gz --out EUR.harmonised.tsv.gz
  python -I p02_training.py --name MULTI --metal PAU2_AUD_multi1.tbl --pos AUD_EUR_Aug2023.txt AUD_AFR_Aug2023.txt \
        AUD_EAS_2023Aug_rsids.txt --map aou_snv_map.tsv.gz --out MULTI.harmonised.tsv.gz
"""
import argparse

import numpy as np
import pandas as pd
from scipy.stats import norm

AUTOS = [str(c) for c in range(1, 23)]


def key(chr_, pos, a, b):
    s = pd.Series(np.where(a.values < b.values, a.values + b.values, b.values + a.values), index=a.index)
    return chr_.astype(str) + ":" + pos.astype("int64").astype(str) + ":" + s


def read_pau2(path):
    d = pd.read_csv(path, sep="\t", usecols=["SNP_ID", "Chrosome", "Position", "Allele1", "Allele2", "EAF",
                                              "SampleSize", "Effect", "SE", "PValue"],
                    dtype={"Chrosome": str})
    d = d.rename(columns={"SNP_ID": "SNP", "Chrosome": "CHR_hg19", "Position": "POS_hg19", "Allele1": "EA",
                          "Allele2": "OA", "EAF": "EAF", "SampleSize": "N", "PValue": "P"})
    d["Z"] = np.sign(d["Effect"]) * np.abs(norm.isf(d["P"].clip(lower=1e-300) / 2))
    return d.drop(columns=["Effect", "SE"])


def read_metal(path, pos_files):
    d = pd.read_csv(path, sep="\t", usecols=["MarkerName", "Allele1", "Allele2", "Freq1", "Weight", "Zscore",
                                              "P-value", "Direction"])
    d = d.rename(columns={"MarkerName": "SNP", "Allele1": "EA", "Allele2": "OA", "Freq1": "EAF", "Weight": "N",
                          "Zscore": "Z", "P-value": "P"})
    d["EA"], d["OA"] = d["EA"].str.upper(), d["OA"].str.upper()
    pos = pd.concat([pd.read_csv(f, sep="\t", usecols=["SNP_ID", "Chrosome", "Position"], dtype={"Chrosome": str})
                     for f in pos_files]).drop_duplicates("SNP_ID")
    pos = pos.rename(columns={"SNP_ID": "SNP", "Chrosome": "CHR_hg19", "Position": "POS_hg19"})
    return d.merge(pos, on="SNP", how="inner")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--name", required=True)
    ap.add_argument("--pau2")
    ap.add_argument("--metal")
    ap.add_argument("--pos", nargs="+")
    ap.add_argument("--map", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    d = read_pau2(a.pau2) if a.pau2 else read_metal(a.metal, a.pos)
    n0 = len(d)
    log = [f"[{a.name}] training rows: {n0:,}"]
    d = d[d["CHR_hg19"].isin(AUTOS)]
    d = d[(d["EA"].str.len() == 1) & (d["OA"].str.len() == 1)]
    amb = ((d["EA"] + d["OA"]).isin(["AT", "TA", "CG", "GC"]))
    d = d[~amb].drop_duplicates("SNP")
    log.append(f"  autosomal biallelic non-ambiguous SNVs (unique rsID): {len(d):,}")
    d["KEY"] = key(d["CHR_hg19"], d["POS_hg19"], d["EA"], d["OA"])
    d = d[~d["KEY"].duplicated(keep=False)]

    m = pd.read_csv(a.map, sep="\t", dtype={"CHR_hg19": str, "CHR": str})
    m["KEY"] = key(m["CHR_hg19"], m["POS_hg19"], m["A0"], m["A1"])
    d = d.merge(m.drop(columns=["CHR_hg19", "POS_hg19"]), on="KEY", how="inner")
    log.append(f"  matched to an AoU QC-passed SNV (hg19 position + alleles): {len(d):,}")

    p = d["EAF"].clip(1e-6, 1 - 1e-6)
    d["BETA"] = d["Z"] / np.sqrt(2 * p * (1 - p) * (d["N"] + d["Z"] ** 2))
    d["SE"] = np.where(d["Z"] != 0, d["BETA"] / d["Z"], 1 / np.sqrt(2 * p * (1 - p) * d["N"]))
    maf = np.minimum(p, 1 - p)
    nmax = d["N"].max()
    d["N80"] = (d["N"] >= 0.8 * nmax).astype(int)
    d["MAF05"] = (maf > 0.05).astype(int)
    d["MAF10"] = (maf > 0.10).astype(int)
    log.append(f"  max N_eff {nmax:,.1f}; N80 {d['N80'].sum():,}; N80 & MAF>0.05 {(d['N80'] & d['MAF05']).sum():,}; "
               f"N80 & MAF>0.10 {(d['N80'] & d['MAF10']).sum():,}")
    cols = ["ID", "SNP", "RSID", "CHR", "POS", "CHR_hg19", "POS_hg19", "EA", "OA", "EAF", "N", "Z", "P", "BETA", "SE",
            "N80", "MAF05", "MAF10", "AF_eur", "AF_afr", "AF_amr", "AF_eas"]
    d = d.sort_values(["CHR_hg19", "POS_hg19"], key=lambda s: s.astype(int) if s.name == "CHR_hg19" else s)
    d[cols].to_csv(a.out, sep="\t", index=False, na_rep="NA", compression="gzip")
    log.append(f"  wrote {a.out}")
    print("\n".join(log))
    open(a.out.replace(".tsv.gz", ".log"), "w").write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
