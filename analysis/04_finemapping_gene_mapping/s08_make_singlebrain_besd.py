#!/usr/bin/env python3
"""Build an SMR BESD panel and a coloc extract from one SingleBrain single-nucleus eQTL file.

SingleBrain (Zenodo 14908182; github.com/RajLabMSSM/SingleBrain): mmQTL meta-analysis of four human brain
single-nucleus cohorts (Fujita 2024, Mathys 2023, Gabitto 2024 / SEA-AD, Bryois 2022), 983 European-ancestry
samples from 757 unique donors, prefrontal cortex mostly; 7 major cell types (Ast, End, Ext, IN, MG, OD, OPC) and
28 subtypes. Full associations: <celltype>_eqtl_full_assoc.tsv.gz, one row per gene x cis variant, hg38, rsIDs.

Statistics used. The cohorts share donors (983 samples / 757 donors). mmQTL's random-effects model is the authors'
primary test (their qval is built on Random_P), so z = sign(fixed_beta) * |Random_Z| (Random_Z is reported without
sign), p = Random_P, b = fixed_beta and se = |b / z|. Rows with fixed_sd <= 0, b = 0 or z = 0 (variant missing in all
cohorts) are dropped. Phenotypes are scaled and quantile-normalised, so b is in SD units of expression.

Variants are kept if the rsID is in the 1000G phase 3 EUR reference (S-LDSC .frq files; the same individuals as
MAGMA's g1000_eur used for HEIDI) with matching alleles; Freq = 1000G EUR frequency of the effect allele.

Outputs:
  <out>.besd/.esi/.epi  SMR panel (smr --qfile --make-besd). To keep it small: genes whose best variant has
                        p < 5e-8 (SMR's --peqtl-smr), and of those only variants with p < 1.57e-3 (the HEIDI
                        threshold). SMR then gives the same result as with the full file.
  <out>.coloc.tsv.gz    every row (any p) for variants inside the GWAS fine-mapping windows (--windows,
                        hg38 start/end), for coloc.
  <out>.summary.tsv     row counts.

  python -I s08_make_singlebrain_besd.py <full_assoc.tsv.gz> <frq dir> <gencode gtf> <windows,...> <out prefix> <smr>
"""
import gzip
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.csv as pcsv

P_SMR, P_HEIDI = 5e-8, 1.57e-3


def gencode(path):
    rows = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "gene":
                continue
            gid = re.sub(r"\..*$", "", re.search(r'gene_id "([^"]+)"', p[8]).group(1))
            sym = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
            tss = int(p[3]) if p[6] == "+" else int(p[4])
            rows.append((gid, p[0].replace("chr", ""), tss, sym, p[6]))
    g = pd.DataFrame(rows, columns=["gene", "chr", "tss", "symbol", "strand"]).drop_duplicates("gene")
    return g.set_index("gene")


def main():
    src, frqdir, gtf, windows, out, smr = sys.argv[1:7]
    frq = pd.concat([pd.read_csv(f"{frqdir}/1000G.EUR.QC.{c}.frq", sep=r"\s+", usecols=["SNP", "A1", "A2", "MAF"])
                     for c in range(1, 23)]).drop_duplicates("SNP", keep=False).set_index("SNP")
    win = pd.concat([pd.read_csv(w, sep="\t", usecols=["CHR", "start_hg38", "end_hg38"]) for w in windows.split(",")])
    win["CHR"] = win["CHR"].astype(str)
    genes = gencode(gtf)

    cols = ["feature", "variant_id", "chr", "pos", "ref", "alt", "Allele", "fixed_beta", "fixed_sd", "Random_Z",
            "Random_P"]
    ropt = pcsv.ReadOptions(block_size=1 << 26)
    copt = pcsv.ConvertOptions(include_columns=cols, null_values=["NA", "nan", ""],
                               column_types={"feature": pa.string(), "variant_id": pa.string(), "chr": pa.string(),
                                             "pos": pa.int64(), "ref": pa.string(), "alt": pa.string(),
                                             "Allele": pa.string(), "fixed_beta": pa.float64(),
                                             "fixed_sd": pa.float64(), "Random_Z": pa.float64(),
                                             "Random_P": pa.float64()})
    reader = pcsv.open_csv(src, read_options=ropt, parse_options=pcsv.ParseOptions(delimiter="\t"),
                           convert_options=copt)
    n = {"rows": 0, "valid_stats": 0, "in_1000G_EUR_alleles_ok": 0}
    heidi, coloc = [], []
    for batch in reader:
        d = batch.to_pandas()
        n["rows"] += len(d)
        d = d[(d["fixed_sd"] > 0) & (d["fixed_beta"] != 0) & (d["Random_Z"].abs() > 0) & d["Random_P"].notna()]
        n["valid_stats"] += len(d)
        d = d[d["variant_id"].isin(frq.index)]
        f = frq.reindex(d["variant_id"])
        other = np.where(d["Allele"].values == d["alt"].values, d["ref"].values, d["alt"].values)
        a1, a2 = f["A1"].values, f["A2"].values
        same = (d["Allele"].values == a1) & (other == a2)
        flip = (d["Allele"].values == a2) & (other == a1)
        keep = same | flip
        d = d[keep].copy()
        d["A2"] = other[keep]
        d["Freq"] = np.where(same[keep], f["MAF"].values[keep], 1 - f["MAF"].values[keep])
        n["in_1000G_EUR_alleles_ok"] += len(d)
        d["z"] = np.sign(d["fixed_beta"]) * d["Random_Z"].abs()
        d["se"] = (d["fixed_beta"] / d["z"]).abs()
        d["chr"] = d["chr"].str.replace("chr", "")
        heidi.append(d[d["Random_P"] < P_HEIDI])
        # rows inside any GWAS window (same chromosome, start <= pos <= end)
        m = np.zeros(len(d), dtype=bool)
        for c, w in win.groupby("CHR"):
            ii = np.where(d["chr"].values == c)[0]
            if len(ii) == 0:
                continue
            pos = d["pos"].values[ii]
            hit = np.zeros(len(ii), dtype=bool)
            for s, e in zip(w["start_hg38"].values, w["end_hg38"].values):
                hit |= (pos >= s) & (pos <= e)
            m[ii[hit]] = True
        coloc.append(d[m])
    h = pd.concat(heidi)
    h["gene"] = h["feature"].str.replace(r"\..*$", "", regex=True)
    top = h.groupby("gene")["Random_P"].min()
    h = h[h["gene"].isin(top[top < P_SMR].index) & h["gene"].isin(genes.index)]
    g = genes.reindex(h["gene"])
    q = pd.DataFrame({"SNP": h["variant_id"].values, "Chr": h["chr"].values, "BP": h["pos"].values,
                      "A1": h["Allele"].values, "A2": h["A2"].values, "Freq": h["Freq"].round(4).values,
                      "Probe": h["gene"].values, "Probe_Chr": g["chr"].values, "Probe_bp": g["tss"].values,
                      "Gene": g["symbol"].values, "Orientation": g["strand"].values,
                      "b": h["fixed_beta"].values, "se": h["se"].values, "p": h["Random_P"].values})
    q = q[q["Chr"] == q["Probe_Chr"]]
    q.to_csv(f"{out}.qfile", sep="\t", index=False, float_format="%.6g")
    r = subprocess.run([smr, "--qfile", f"{out}.qfile", "--make-besd", "--out", out], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"smr --make-besd failed: {r.stdout[-2000:]} {r.stderr[-2000:]}")
    subprocess.run(["gzip", "-f", f"{out}.qfile"])
    c = pd.concat(coloc)
    c["gene"] = c["feature"].str.replace(r"\..*$", "", regex=True)
    c["symbol"] = c["gene"].map(genes["symbol"])
    c = c.rename(columns={"variant_id": "SNP", "chr": "CHR", "pos": "POS_hg38", "Allele": "A1", "fixed_beta": "b",
                          "Random_P": "p"})
    c[["gene", "symbol", "SNP", "CHR", "POS_hg38", "A1", "A2", "Freq", "b", "se", "z", "p"]].to_csv(
        f"{out}.coloc.tsv.gz", sep="\t", index=False, float_format="%.6g", compression="gzip")
    n.update({"rows_p_lt_heidi": len(h), "probes_p_lt_5e-8": q["Probe"].nunique(), "qfile_rows": len(q),
              "coloc_rows": len(c), "coloc_genes": c["gene"].nunique()})
    pd.Series(n).to_csv(f"{out}.summary.tsv", sep="\t", header=False)
    print(" ".join(f"{k}={v:,}" for k, v in n.items()), flush=True)


if __name__ == "__main__":
    main()
