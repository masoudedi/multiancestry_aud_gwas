#!/usr/bin/env python3
"""
P-value clumping and thresholding (P+T) weights, as in PGC-MDD 2025 (Cell 188:640):

  arm EUR    (their "out of sample prediction" in European cohorts): SNPs with N_eff >= 0.8 max and MAF > 0.05;
             clump r2 0.1, 500 kb; 10 P thresholds 5e-8, 1e-6, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2, 0.5, 1 (Table S6).
  arm CROSS  (their cross-ancestry PGS in PRSice-2): SNPs with MAF > 0.10, no ambiguous SNPs (and N_eff >= 0.8 max, the
             PGS SNP set); clump r2 0.1 with PRSice-2's default 250 kb window; 11 thresholds 5e-8, 5e-7, 5e-6, 5e-5,
             5e-4, 5e-3, 0.01, 0.05, 0.1, 0.5, 1 (the paper lists 0.005 twice; 0.01 is taken as the 11th).
LD: 1000 Genomes EUR, matched to the European-dominated training data, as in the paper. PLINK 2 --clump with
--clump-p1 1 --clump-p2 1 (every SNP can index a clump, PRSice-2 behaviour).

Reference and training are matched by hg38 chr:pos + sorted alleles (rsID-independent).
Output: <out>.weights.tsv.gz  ID EA then one weight column per threshold: <train>_PT<arm>_<pt> = BETA if P <= pt else 0
        (index SNPs only), and <out>.log with SNP counts per threshold.

Usage: python -I p03_pt.py --harmonised EUR.harmonised.tsv.gz --train EUR --arm EUR \
          --bfile resources/1000g_ref/1kg_hg38_EUR_maf005 --plink2 plink2 --work work/ --out pt/EUR_EUR
"""
import argparse
import os
import subprocess

import numpy as np
import pandas as pd

ARMS = {
    "EUR": dict(maf="MAF05", kb=500, pts=[5e-8, 1e-6, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0]),
    "CROSS": dict(maf="MAF10", kb=250, pts=[5e-8, 5e-7, 5e-6, 5e-5, 5e-4, 5e-3, 0.01, 0.05, 0.1, 0.5, 1.0]),
}


def poskey_ref(bfile, work):
    """Copy of the reference .bim with IDs = chr:pos:sorted alleles (SNVs; others get a unique dummy ID)."""
    out = os.path.join(work, os.path.basename(bfile) + "_poskey")
    if os.path.exists(out + ".bim"):
        return out
    b = pd.read_csv(bfile + ".bim", sep="\t", header=None, names=["c", "id", "cm", "pos", "a1", "a2"],
                    dtype={"c": str})
    snv = (b["a1"].str.len() == 1) & (b["a2"].str.len() == 1)
    al = np.where(b["a1"] < b["a2"], b["a1"] + b["a2"], b["a2"] + b["a1"])
    k = b["c"] + ":" + b["pos"].astype(str) + ":" + al
    dup = k.duplicated(keep=False)
    b["id"] = np.where(snv & ~dup, k, "x" + pd.Series(range(len(b))).astype(str))
    b.to_csv(out + ".bim", sep="\t", header=False, index=False)
    for ext in ("bed", "fam"):
        if not os.path.exists(f"{out}.{ext}"):
            os.symlink(os.path.abspath(f"{bfile}.{ext}"), f"{out}.{ext}")
    return out


def fmt(pt):
    return f"{pt:g}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--harmonised", required=True)
    ap.add_argument("--train", required=True)
    ap.add_argument("--arm", required=True, choices=ARMS)
    ap.add_argument("--bfile", required=True)
    ap.add_argument("--plink2", default="plink2")
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", default="8")
    a = ap.parse_args()
    arm = ARMS[a.arm]
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)

    d = pd.read_csv(a.harmonised, sep="\t", dtype={"CHR": str})
    log = [f"[{a.train} / arm {a.arm}] harmonised SNVs: {len(d):,}"]
    d = d[(d["N80"] == 1) & (d[arm["maf"]] == 1)].copy()
    log.append(f"  after N_eff >= 0.8 max and {arm['maf']}: {len(d):,}")
    al = np.where(d["EA"] < d["OA"], d["EA"] + d["OA"], d["OA"] + d["EA"])
    d["K"] = d["CHR"] + ":" + d["POS"].astype(str) + ":" + al
    ref = poskey_ref(a.bfile, a.work)
    pre = os.path.join(a.work, f"{a.train}_{a.arm}")
    d[["K", "P"]].rename(columns={"K": "ID"}).to_csv(pre + ".clumpin.tsv", sep="\t", index=False)
    subprocess.run([a.plink2, "--bfile", ref, "--clump", pre + ".clumpin.tsv", "--clump-p1", "1", "--clump-p2", "1",
                    "--clump-r2", "0.1", "--clump-kb", str(arm["kb"]), "--clump-id-field", "ID",
                    "--clump-p-field", "P", "--threads", a.threads, "--out", pre], check=True,
                   stdout=subprocess.DEVNULL)
    cl = pd.read_csv(pre + ".clumps", sep="\t")
    idx = set(cl["ID"])
    inref = d["K"].isin(set(pd.read_csv(ref + ".bim", sep="\t", header=None, usecols=[1])[1]))
    log.append(f"  in the LD reference: {int(inref.sum()):,}; clump index SNPs: {len(idx):,} "
               f"(SNPs absent from the reference are dropped, as in PRSice-2)")
    d = d[d["K"].isin(idx)]
    w = d[["ID", "EA"]].copy()
    for pt in arm["pts"]:
        col = f"{a.train}_PT{a.arm}_{fmt(pt)}"
        w[col] = np.where(d["P"] <= pt, d["BETA"], 0.0)
        log.append(f"  {col}: {int((w[col] != 0).sum()):,} SNPs")
    w.to_csv(a.out + ".weights.tsv.gz", sep="\t", index=False, compression="gzip", float_format="%.6g")
    print("\n".join(log))
    open(a.out + ".log", "w").write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
