#!/usr/bin/env python3
"""
Independent variants and loci from GWAS / meta-analysis summary statistics, following PAU2
(Zhou et al. 2023, Nat Med):

  1. Lead variants:        PLINK clumping, P < 5e-8, 500 kb window, r2 0.1 (--clump-p2 sets which
                           SNPs define each clumped region; default 0.01, the PLINK default).
  2. Independent variants: GCTA-COJO --cojo-slct (--cojo-p 5e-8, --maf 0.01) on the clump lead variants,
                           as PAU2 did (--cojo-mode leads, default). --cojo-mode region runs it on all SNPs
                           within --region-kb of a P < 5e-8 SNP instead; with a ~500-person reference
                           (1000 Genomes) that gives spurious signals at very strong loci such as ADH1B.
  3. Loci:                 independent variants < 1 Mb apart whose clumped regions overlap are one
                           locus (a variant outside every clump uses its own position).

LD reference: PLINK bed/bim/fam with rsIDs as variant IDs (e.g. 1000 Genomes hg38, as PAU2 used
1000 Genomes phase 3; or an AoU in-sample subset). Summary statistics and reference are matched by
SNP ID, so their builds don't need to agree; positions in the outputs are those of the reference.

Input formats (found from the header; .gz or plain):
  post_meta_qc.py output  RSID Allele1 Allele2 Freq1 BETA_std SE_std P-value Weight (SAMPLESIZE);
                          STDERR runs have Effect StdErr (log-OR) instead of BETA_std SE_std
  PAU2                    SNP_ID Allele1 Allele2 EAF Effect SE PValue SampleSize
  REGENIE                 ID (or rsid) ALLELE1 ALLELE0 A1FREQ BETA SE LOG10P N

Outputs (<out> prefix):
  <out>.clumps.tsv        lead variants (clump index SNPs) with their clumped region
  <out>.cojo.tsv          independent variants (GCTA .jma.cojo, all chromosomes) with their locus
  <out>.loci.tsv          one row per locus: lead (smallest P), region, independent variants
  <out>.log               counts, including GWS SNPs missing from the reference
Work files (inputs, PLINK/GCTA logs) go to <out>_work/.

Example (PAU2 EUR PAU, to compare with PAU2 Supp. Table 1: 85 variants, 75 loci):
  python independent_loci.py --sumstats PAU_EUR_Aug2023.txt.gz \\
      --bfile resources/1000g_ref/1kg_hg38_EUR_maf005 --out results/independent/PAU2_PAU_EUR \\
      --plink2 plink2 --gcta gcta

Needs: pandas; plink2 and gcta (GCTA >= 1.92) on the PATH or given with --plink2 / --gcta.
"""
import argparse
import gzip
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd

GWS = 5e-8

FORMATS = {  # our name: candidate column names, in order of preference
    "SNP": ["RSID", "MarkerName", "SNP_ID", "rsid", "ID", "SNP"],
    "A1": ["Allele1", "ALLELE1", "A1", "EA"],
    "A2": ["Allele2", "ALLELE0", "A2", "NEA"],
    "freq": ["Freq1", "EAF", "A1FREQ", "freq"],
    "b": ["BETA_std", "Effect", "BETA", "b"],
    "se": ["SE_std", "StdErr", "SE", "se"],
    "p": ["P-value", "PValue", "P", "p"],
    "log10p": ["LOG10P"],
    "N": ["Weight", "SampleSize", "N"],
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sumstats", required=True, help="summary statistics (see formats above)")
    p.add_argument("--bfile", required=True, help="LD reference PLINK prefix (variant IDs = rsIDs)")
    p.add_argument("--out", required=True, help="output prefix")
    p.add_argument("--plink2", default="plink2")
    p.add_argument("--gcta", default="gcta64")
    p.add_argument("--p1", type=float, default=GWS, help="clump index P (default 5e-8)")
    p.add_argument("--p2", type=float, default=0.01, help="P for SNPs that define a clumped region (default 0.01)")
    p.add_argument("--r2", type=float, default=0.1, help="clump r2 (default 0.1)")
    p.add_argument("--kb", type=int, default=500, help="clump window in kb (default 500)")
    p.add_argument("--cojo-mode", choices=["leads", "region"], default="leads",
                   help="COJO on the clump leads (PAU2, default) or on all SNPs near GWS SNPs")
    p.add_argument("--cojo-p", type=float, default=GWS)
    p.add_argument("--cojo-maf", type=float, default=0.01)
    p.add_argument("--cojo-collinear", type=float, default=0.9)
    p.add_argument("--region-kb", type=int, default=2000, help="SNPs within this distance of a GWS SNP go to COJO")
    p.add_argument("--merge-kb", type=int, default=1000, help="locus merge distance (default 1 Mb)")
    p.add_argument("--threads", type=int, default=8)
    return p.parse_args()


def run(cmd, log):
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"ERROR running {' '.join(cmd[:3])} ...\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}\nSee {log}")
    return time.time() - t0


def pick(cols, names):
    for n in names:
        if n in cols:
            return n
    return None


def read_sumstats(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        header = f.readline().split()
    cols = {k: pick(header, v) for k, v in FORMATS.items()}
    if cols["SNP"] is None or (cols["p"] is None and cols["log10p"] is None):
        sys.exit(f"ERROR: no SNP or P column in {path}. Header: {' '.join(header)}")
    use = [c for c in cols.values() if c]
    d = pd.read_csv(path, sep=r"\s+", usecols=use, dtype=str)
    d = d.rename(columns={v: k for k, v in cols.items() if v})
    for c in ["freq", "b", "se", "p", "log10p", "N"]:
        if c in d:
            d[c] = pd.to_numeric(d[c], errors="coerce")
    if "p" not in d:
        d["p"] = 10 ** -d["log10p"]
    d["p"] = d["p"].clip(lower=1e-300)  # PLINK/GCTA read doubles; keep P > 0
    missing = [c for c in ["A1", "A2", "freq", "b", "se", "N"] if c not in d]
    return d, cols, missing


def main():
    a = parse_args()
    work = f"{a.out}_work"
    os.makedirs(work, exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    log = []

    def say(msg):
        print(msg, flush=True)
        log.append(msg)

    # --- 1. inputs ----------------------------------------------------------------
    t0 = time.time()
    d, cols, missing = read_sumstats(a.sumstats)
    say(f"Summary statistics: {a.sumstats}")
    say(f"  columns used: {', '.join(f'{k}={v}' for k, v in cols.items() if v)}")
    if missing:
        sys.exit(f"ERROR: COJO needs {missing}; not found in the header")
    d = d.dropna(subset=["SNP", "p", "b", "se", "freq", "N"])
    d = d[d["SNP"].str.startswith("rs")].drop_duplicates("SNP", keep=False)
    d["A1"], d["A2"] = d["A1"].str.upper(), d["A2"].str.upper()
    gws = d["p"] < a.p1
    say(f"  variants with rsID (unique): {len(d):,}; GWS (P < {a.p1:g}): {gws.sum():,}  [{time.time() - t0:.0f} s]")

    bim = pd.read_csv(f"{a.bfile}.bim", sep="\t", header=None, usecols=[0, 1, 3], names=["CHR", "SNP", "BP"],
                      dtype={"CHR": str, "SNP": str, "BP": np.int64})
    bim = bim[bim["SNP"].str.startswith("rs")].drop_duplicates("SNP", keep=False)
    d = d.merge(bim, on="SNP", how="left")
    gws = d["p"] < a.p1  # recomputed: merge resets the index
    in_ref = d["BP"].notna()
    say(f"  in the LD reference ({a.bfile}): {in_ref.sum():,} of {len(d):,}; "
        f"GWS missing from the reference: {(gws & ~in_ref).sum():,} of {gws.sum():,}")
    d.loc[gws & ~in_ref, ["SNP", "p"]].sort_values("p").to_csv(f"{a.out}.gws_not_in_reference.tsv", sep="\t", index=False)
    d = d[in_ref].copy()
    d["BP"] = d["BP"].astype(np.int64)
    d[["SNP", "p"]].rename(columns={"p": "P"}).to_csv(f"{work}/clump_input.tsv", sep="\t", index=False)
    d[["SNP", "A1", "A2", "freq", "b", "se", "p", "N"]].to_csv(f"{work}/cojo_input.ma", sep=" ", index=False)

    # --- 2. clumping ----------------------------------------------------------------
    secs = run([a.plink2, "--bfile", a.bfile, "--clump", f"{work}/clump_input.tsv", "--clump-id-field", "SNP",
                "--clump-p-field", "P", "--clump-p1", str(a.p1), "--clump-p2", str(a.p2), "--clump-r2", str(a.r2),
                "--clump-kb", str(a.kb), "--clump-unphased", "--threads", str(a.threads), "--out", f"{work}/clump"],
               f"{work}/clump.log")
    cl = pd.read_csv(f"{work}/clump.clumps", sep="\t")
    cl = cl.rename(columns={"#CHROM": "CHR", "POS": "BP", "ID": "SNP"})
    pos = dict(zip(d["SNP"], d["BP"]))
    members = cl["SP2"].fillna(".").str.split(",")
    cl["start"] = [min([b] + [pos[s.split("(")[0]] for s in m if s != "." and s.split("(")[0] in pos]) for b, m in zip(cl["BP"], members)]
    cl["end"] = [max([b] + [pos[s.split("(")[0]] for s in m if s != "." and s.split("(")[0] in pos]) for b, m in zip(cl["BP"], members)]
    cl["CHR"] = cl["CHR"].astype(str)
    say(f"Clumping (P < {a.p1:g}, {a.kb} kb, r2 {a.r2}, region SNPs P < {a.p2:g}): {len(cl):,} lead variants  [{secs:.0f} s]")
    cl[["CHR", "BP", "SNP", "P", "TOTAL", "start", "end"]].to_csv(f"{a.out}.clumps.tsv", sep="\t", index=False)
    clump_of = {}
    for i, (idx, m) in enumerate(zip(cl["SNP"], members)):
        for s in [idx] + [x.split("(")[0] for x in m if x != "."]:
            clump_of.setdefault(s, i)

    # --- 3. COJO ----------------------------------------------------------------------------
    # leads (default, PAU2): conditional selection among the clump lead variants only.
    # region: all SNPs within --region-kb of a GWS SNP, per chromosome. With a small reference
    #         (1000 Genomes, ~500 people) this gives spurious signals at very strong loci (ADH1B).
    g = d[d["p"] < a.cojo_p]
    jma = []
    t0 = time.time()
    if a.cojo_mode == "leads":
        cl["SNP"].to_csv(f"{work}/cojo_leads.snps", index=False, header=False)
        run([a.gcta, "--bfile", a.bfile, "--extract", f"{work}/cojo_leads.snps",
             "--cojo-file", f"{work}/cojo_input.ma", "--cojo-slct", "--cojo-p", str(a.cojo_p),
             "--cojo-collinear", str(a.cojo_collinear), "--maf", str(a.cojo_maf), "--thread-num", str(a.threads),
             "--out", f"{work}/cojo_leads"], f"{work}/cojo_leads.log")
        j = f"{work}/cojo_leads.jma.cojo"
        if os.path.exists(j) and os.path.getsize(j) > 0:
            jma.append(pd.read_csv(j, sep="\t", dtype={"Chr": str}))
    for chrom in (sorted(g["CHR"].unique(), key=lambda c: int(c) if c.isdigit() else 99) if a.cojo_mode == "region" else []):
        bps = np.sort(g.loc[g["CHR"] == chrom, "BP"].to_numpy())
        dc = d[d["CHR"] == chrom]
        near = np.searchsorted(bps, dc["BP"].to_numpy())
        lo = np.abs(dc["BP"].to_numpy() - bps[np.clip(near - 1, 0, len(bps) - 1)])
        hi = np.abs(bps[np.clip(near, 0, len(bps) - 1)] - dc["BP"].to_numpy())
        keep = dc[np.minimum(lo, hi) <= a.region_kb * 1000]["SNP"]
        keep.to_csv(f"{work}/cojo_chr{chrom}.snps", index=False, header=False)
        run([a.gcta, "--bfile", a.bfile, "--chr", chrom, "--extract", f"{work}/cojo_chr{chrom}.snps",
             "--cojo-file", f"{work}/cojo_input.ma", "--cojo-slct", "--cojo-p", str(a.cojo_p),
             "--cojo-collinear", str(a.cojo_collinear), "--maf", str(a.cojo_maf), "--thread-num", str(a.threads),
             "--out", f"{work}/cojo_chr{chrom}"], f"{work}/cojo_chr{chrom}.log")
        j = f"{work}/cojo_chr{chrom}.jma.cojo"
        if os.path.exists(j) and os.path.getsize(j) > 0:
            jma.append(pd.read_csv(j, sep="\t", dtype={"Chr": str}))
    cojo = pd.concat(jma, ignore_index=True) if jma else pd.DataFrame(columns=["Chr", "SNP", "bp", "p", "pJ"])
    cojo = cojo.rename(columns={"Chr": "CHR", "bp": "BP"})
    cojo["CHR"] = cojo["CHR"].astype(str)
    say(f"COJO (--cojo-slct on {'the clump lead variants' if a.cojo_mode == 'leads' else 'all SNPs near GWS SNPs'}, "
        f"P < {a.cojo_p:g}, MAF > {a.cojo_maf}): {len(cojo):,} independent variants on "
        f"{cojo['CHR'].nunique()} chromosomes  [{time.time() - t0:.0f} s]")

    # --- 4. loci: < merge-kb apart and overlapping clumped regions --------------------------
    cojo = cojo.sort_values(["CHR", "BP"]).reset_index(drop=True)
    reg = []
    for s, c, b in zip(cojo["SNP"], cojo["CHR"], cojo["BP"]):
        i = clump_of.get(s)
        reg.append((cl.at[i, "start"], cl.at[i, "end"], cl.at[i, "SNP"]) if i is not None else (b, b, "."))
    cojo["clump_lead"] = [r[2] for r in reg]
    cojo["reg_start"], cojo["reg_end"] = [r[0] for r in reg], [r[1] for r in reg]
    parent = list(range(len(cojo)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(len(cojo)):
        for j in range(i + 1, len(cojo)):
            if cojo.at[j, "CHR"] != cojo.at[i, "CHR"] or cojo.at[j, "BP"] - cojo.at[i, "BP"] >= a.merge_kb * 1000:
                break
            overlap = cojo.at[i, "reg_start"] <= cojo.at[j, "reg_end"] and cojo.at[j, "reg_start"] <= cojo.at[i, "reg_end"]
            if overlap:
                parent[root(j)] = root(i)
    roots = [root(i) for i in range(len(cojo))]
    order = {r: k + 1 for k, r in enumerate(dict.fromkeys(roots))}
    cojo["locus"] = [order[r] for r in roots]
    cojo.to_csv(f"{a.out}.cojo.tsv", sep="\t", index=False)

    loci = []
    for k, grp in cojo.groupby("locus", sort=True):
        lead = grp.loc[grp["p"].idxmin()]
        loci.append({"locus": k, "CHR": lead["CHR"], "start": int(min(grp["reg_start"].min(), grp["BP"].min())),
                     "end": int(max(grp["reg_end"].max(), grp["BP"].max())), "lead_SNP": lead["SNP"], "lead_BP": int(lead["BP"]),
                     "lead_p": lead["p"], "n_independent": len(grp), "independent_SNPs": ",".join(grp["SNP"])})
    loci = pd.DataFrame(loci)
    loci.to_csv(f"{a.out}.loci.tsv", sep="\t", index=False)
    say(f"Loci (independent variants < {a.merge_kb} kb apart with overlapping clumped regions merged): {len(loci):,}")
    say(f"Wrote {a.out}.clumps.tsv, {a.out}.cojo.tsv, {a.out}.loci.tsv, {a.out}.gws_not_in_reference.tsv, {a.out}.log")
    with open(f"{a.out}.log", "w") as f:
        f.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
