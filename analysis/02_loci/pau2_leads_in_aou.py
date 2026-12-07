#!/usr/bin/env python3
"""
Look-up of the PAU2 independent lead variants (Zhou et al. 2023, Supplementary Table 1;
resources/published/pau2/S01_independent_variants.tsv) in All of Us alone: sign test, nominal P < 0.05 and Bonferroni
over the leads tested.
  EUR_PAU (85)             -> AoU EUR GWAS (REGENIE, log-OR)
  CROSS_ANCESTRY_PAU (100) -> AoU-only cross-ancestry meta-analysis without SAS (STDERR, log-OR)
  AFR_AUD, EAS_AUD, LA_AUD -> AoU AFR, EAS, AMR GWAS
Matching on rsID (AoU RSID column, dbSNP 156) with the alleles checked in either orientation; the AoU effect is
oriented to the PAU2 effect allele. Leads absent from AoU are listed (no proxies).
Usage (repo root): python analysis/02_loci/pau2_leads_in_aou.py --pheno AUD --out results/comparison/pau2_leads_in_aou/AUD
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm

G = "results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24_{anc}_Ancestry_3SD_ALL_{ph}_annotated.regenie.gz"
X = os.path.expanduser("work/metal/cross/{ph}_AoU_cross_noSAS_QCed.tsv.gz")
TARGET = {"EUR_PAU": "eur", "AFR_AUD": "afr", "EAS_AUD": "eas", "LA_AUD": "amr", "CROSS_ANCESTRY_PAU": "cross"}


def read_aou(path, rsids, cross):
    cols = (["RSID", "Allele1", "Allele2", "Effect", "StdErr", "P-value", "Direction", "TotalN"] if cross else
            ["RSID", "ALLELE0", "ALLELE1", "A1FREQ", "BETA", "SE", "LOG10P", "N_EFF"])
    sep = "\t" if cross else " "
    out = []
    for ch in pd.read_csv(path, sep=sep, usecols=cols, chunksize=2_000_000, dtype={"RSID": str}):
        out.append(ch[ch.RSID.isin(rsids)])
    d = pd.concat(out)
    if cross:
        d = d.rename(columns={"Allele1": "a1", "Allele2": "a0", "Effect": "beta", "StdErr": "se", "TotalN": "neff"})
        d["p"] = d["P-value"]
        d["a1"], d["a0"] = d.a1.str.upper(), d.a0.str.upper()
    else:
        d = d.rename(columns={"ALLELE1": "a1", "ALLELE0": "a0", "BETA": "beta", "SE": "se", "N_EFF": "neff"})
        d["p"] = 10 ** -d.LOG10P
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pheno", default="AUD")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    s01 = pd.read_csv("resources/published/pau2/S01_independent_variants.tsv", sep="\t")
    rows = []
    for analysis, t in s01.groupby("analysis"):
        anc = TARGET.get(analysis)
        if anc is None:
            continue
        cross = anc == "cross"
        path = X.format(ph=a.pheno) if cross else G.format(anc=anc, ph=a.pheno)
        if not os.path.exists(path):
            print(f"{analysis}: {path} missing, skipped"); continue
        d = read_aou(path, set(t.rsID), cross)
        for _, r in t.iterrows():
            ea, oa = str(r.effect_allele).upper(), str(r.non_effect_allele).upper()
            m = d[d.RSID == r.rsID]
            m = m[((m.a1 == ea) & (m.a0 == oa)) | ((m.a1 == oa) & (m.a0 == ea))]
            row = dict(analysis=analysis, aou_dataset=f"AoU {'cross-ancestry meta (no SAS)' if cross else anc.upper()} {a.pheno}",
                       rsID=r.rsID, chr_hg19=r.Chr, pos_hg19=r.Pos, nearest_gene=r.nearestGene, pau2_EA=ea, pau2_OA=oa,
                       pau2_Z=r.Zscore, pau2_P=r.Pvalue)
            if len(m) == 0:
                rows.append({**row, "in_aou": False}); continue
            m = m.sort_values("p").iloc[0]
            sign = 1 if m.a1 == ea else -1
            b = sign * m.beta
            rows.append({**row, "in_aou": True, "aou_beta_logOR": b, "aou_se": m.se, "aou_OR": np.exp(b),
                         "aou_P": m.p, "aou_neff": m.neff, "aou_direction_string": m.get("Direction", ""),
                         "same_direction": bool(np.sign(b) == np.sign(r.Zscore))})
    res = pd.DataFrame(rows)
    res.to_csv(f"{a.out}_pau2_leads_in_aou.tsv", sep="\t", index=False)
    lines = []
    for analysis, t in res.groupby("analysis", sort=False):
        f = t[t.in_aou]
        n, k = len(f), int(f.same_direction.sum()) if len(f) else 0
        bonf = 0.05 / max(n, 1)
        bt = binomtest(k, n, 0.5, alternative="greater").pvalue if n else np.nan
        lines.append(f"{analysis} -> {t.aou_dataset.iloc[0]}: {len(t)} leads; in AoU {n}; same direction {k} ({k / max(n, 1):.0%}), "
                     f"sign-test P {bt:.2g}; P < 0.05 same direction {int(((f.aou_P < 0.05) & f.same_direction).sum())}; "
                     f"Bonferroni (P < {bonf:.1e}) same direction {int(((f.aou_P < bonf) & f.same_direction).sum())}")
        # expected number of nominal replications is not computed here (needs winner's-curse-corrected PAU2 effects)
    print("\n".join(lines))
    with open(f"{a.out}_summary.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
