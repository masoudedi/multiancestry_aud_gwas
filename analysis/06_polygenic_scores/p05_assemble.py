#!/usr/bin/env python3
"""
Assemble every PRS weight set into one plink2 --score file per AoU target group.

Weight sets (columns): P+T (p03, arms EUR and CROSS), SBayesR / SBayesRC (p04), COJO bJ (independent_loci.py on the
training data; GWS index SNPs, weights = joint effects bJ, as PGC-MDD's COJO score). For each training set: EUR, MULTI.

All weights are re-oriented to the AoU allele A1 of the variant map (weight negated when the training effect allele is
A0), so one allele column serves every score. Each target group's file keeps only variants that passed that group's
QC (AF_<anc> not NA); a weight is 0 where a variant is not in that score.

Outputs (<outdir>/): prs_weights_<anc>.tsv.gz  (ID A1 <score columns>), prs_extract_ids.txt (union of IDs, for the
first --extract), prs_weights_summary.tsv (non-zero SNPs per score and group).
Usage: python -I p05_assemble.py --map aou_snv_map.tsv.gz --weights pt/*.weights.tsv.gz sbayes/*.weights.tsv.gz \
          --cojo EUR=cojo/EUR.cojo.tsv MULTI=cojo/MULTI.cojo.tsv --harmonised EUR=train/EUR.harmonised.tsv.gz \
          MULTI=train/MULTI.harmonised.tsv.gz --outdir upload/
"""
import argparse
import os

import numpy as np
import pandas as pd

ANCS = ["eur", "afr", "amr", "eas"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True)
    ap.add_argument("--weights", nargs="+", required=True)
    ap.add_argument("--cojo", nargs="*", default=[])
    ap.add_argument("--harmonised", nargs="*", default=[])
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    m = pd.read_csv(a.map, sep="\t", usecols=["ID", "A0", "A1"] + [f"AF_{x}" for x in ANCS]).set_index("ID")
    sets = [pd.read_csv(f, sep="\t") for f in a.weights]

    harm = dict(x.split("=", 1) for x in a.harmonised)
    for spec in a.cojo:
        train, path = spec.split("=", 1)
        c = pd.read_csv(path, sep="\t", usecols=["SNP", "refA", "bJ"])
        h = pd.read_csv(harm[train], sep="\t", usecols=["ID", "SNP"])
        c = c.merge(h, on="SNP")
        sets.append(c[["ID", "refA"]].rename(columns={"refA": "EA"}).assign(**{f"{train}_COJO": c["bJ"].values}))
        print(f"{train}_COJO: {len(c)} COJO SNPs mapped to AoU")

    w = None
    for s in sets:
        s = s.drop_duplicates("ID").set_index("ID")
        a1 = m.loc[m.index.intersection(s.index), "A1"]
        s = s.loc[a1.index]
        sign = np.where(s["EA"].values == a1.values, 1.0, np.where(s["EA"].values == m.loc[a1.index, "A0"].values,
                                                                    -1.0, np.nan))
        bad = np.isnan(sign).sum()
        if bad:
            print(f"  {bad} variants with alleles not matching the map dropped")
        s = s.drop(columns="EA").mul(sign, axis=0)[~np.isnan(sign)]
        w = s if w is None else w.join(s, how="outer")
    w = w.fillna(0.0)
    w = w.loc[:, sorted(w.columns)]
    w.insert(0, "A1", m.loc[w.index, "A1"])

    summ = []
    for anc in ANCS:
        wa = w[m.loc[w.index, f"AF_{anc}"].notna().values]
        wa = wa[(wa.drop(columns="A1") != 0).any(axis=1)]
        wa.reset_index().to_csv(os.path.join(a.outdir, f"prs_weights_{anc}.tsv.gz"), sep="\t", index=False,
                                compression="gzip", float_format="%.6g")
        nz = (wa.drop(columns="A1") != 0).sum()
        summ.append(nz.rename(anc))
        print(f"{anc}: {len(wa):,} variants, {wa.shape[1] - 1} scores")
    pd.Series(w.index).to_csv(os.path.join(a.outdir, "prs_extract_ids.txt"), index=False, header=False)
    full = (w.drop(columns="A1") != 0).sum().rename("all_targets")
    pd.concat([full] + summ, axis=1).rename_axis("score").to_csv(os.path.join(a.outdir, "prs_weights_summary.tsv"),
                                                                 sep="\t")
    print(f"union: {len(w):,} variants -> {a.outdir}")


if __name__ == "__main__":
    main()
