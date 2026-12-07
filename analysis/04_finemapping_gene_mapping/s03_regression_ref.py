#!/usr/bin/env python3
"""
S3 helper: a per-run copy of PolyFun's baselineLF2.2.UKB reference whose LD-score and weight files hold only a
random subset of regression SNPs, so that polyfun.py --compute-h2-L2 fits in 24 GB of memory.

Why: PolyFun reads the LD scores of all ~19.4 M UKB SNPs x 187 annotations (float64, ~29 GB) and keeps every
sumstats SNP that is also in its weights (18.3 M SNPs) as a regression SNP; on PAU2 EUR (9.0 M SNPs) the process
grew past 55 GB. S-LDSC's annotation coefficients (taus) are unbiased with any subset of regression SNPs (the LD
scores are still computed from all reference SNPs); only their precision drops a little, and the dropped SNPs are
mostly in LD with kept ones. The subset is random (seeded) over all MAFs, not HapMap3, so the low-frequency
annotations of baseline-LF keep low-frequency regression SNPs.

What changes: <out>/baselineLF2.2.UKB.<chr>.l2.ldscore.parquet and weights.UKB.<chr>.l2.ldscore.parquet keep the
regression SNPs only (sumstats SNPs found in UKB, at most --max-snps, sampled in proportion per chromosome).
What does not: the .annot.parquet and .l2.M / .l2.M_5_50 files are symlinks to the full reference, so per-SNP
heritabilities (the priors) are computed for every UKB SNP with the full annotation matrix and M.

  python s03_regression_ref.py --ref <POLYFUN_LD prefix> --sumstats <munged.parquet> --out <dir> [--max-snps 3e6]
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq


def key(df):
    lo = np.minimum(df["A1"].astype(str), df["A2"].astype(str))
    hi = np.maximum(df["A1"].astype(str), df["A2"].astype(str))
    return df["BP"].astype(np.int64).astype(str) + ":" + lo + ":" + hi


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ref", required=True, help="PolyFun prefix, e.g. .../baselineLF2.2.UKB/baselineLF2.2.UKB")
    p.add_argument("--sumstats", required=True, help="munged parquet (CHR BP A1 A2 ...)")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--max-snps", type=float, default=3e6)
    p.add_argument("--seed", type=int, default=2026)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    refdir, base = os.path.dirname(a.ref), os.path.basename(a.ref)
    ss = pd.read_parquet(a.sumstats, columns=["CHR", "BP", "A1", "A2"])
    # pass 1: which sumstats SNPs are in the UKB LD scores, per chromosome
    found = {}
    for c in range(1, 23):
        f = f"{a.ref}.{c}.l2.ldscore.parquet"
        ids = pq.read_table(f, columns=["BP", "A1", "A2"]).to_pandas()
        s = ss[ss["CHR"] == c]
        found[c] = np.flatnonzero(key(ids).isin(set(key(s))).to_numpy())
    total = sum(len(v) for v in found.values())
    frac = min(1.0, a.max_snps / total)
    rng = np.random.default_rng(a.seed)
    print(f"sumstats SNPs: {len(ss):,}; in the UKB LD scores: {total:,}; regression SNPs kept: "
          f"{min(total, int(a.max_snps)):,} ({frac:.1%}, seed {a.seed})")
    n_kept = 0
    for c in range(1, 23):
        keep = np.sort(rng.choice(found[c], size=int(round(len(found[c]) * frac)), replace=False))
        ld = pq.read_table(f"{a.ref}.{c}.l2.ldscore.parquet").take(pa.array(keep))
        pq.write_table(ld, f"{a.out}/{base}.{c}.l2.ldscore.parquet")
        ids = ld.select(["CHR", "BP", "A1", "A2"]).to_pandas()
        w = pq.read_table(f"{refdir}/weights.UKB.{c}.l2.ldscore.parquet")
        wk = key(w.select(["BP", "A1", "A2"]).to_pandas()).isin(set(key(ids))).to_numpy()
        pq.write_table(w.filter(pa.array(wk)), f"{a.out}/weights.UKB.{c}.l2.ldscore.parquet")
        for suf in ("annot.parquet", "l2.M", "l2.M_5_50"):
            src = f"{a.ref}.{c}.{suf}"
            dst = f"{a.out}/{base}.{c}.{suf}"
            if os.path.exists(src) and not os.path.lexists(dst):
                os.symlink(src, dst)
        n_kept += len(keep)
        print(f"  chr{c}: {len(keep):,} regression SNPs, {int(wk.sum()):,} with weights")
    print(f"done: {n_kept:,} regression SNPs in {a.out}")


if __name__ == "__main__":
    main()
