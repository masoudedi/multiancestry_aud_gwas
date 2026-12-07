"""E04. From the top-10 % gene lists (E03) build
  (a) S-LDSC thin annotations: SNPs of the 1000G phase 3 EUR plink files (hg19) within 100 kb of any top-10 % gene
      (gene body from GENCODE v47lift37), one binary column per tissue / cell type, rows in .bim order;
  (b) MAGMA gene-set file: top-10 % genes as Entrez IDs (HGNC map) restricted to genes in the MAGMA gene locations.
Type names are coded (T001, ...) because LDSC and MAGMA need names without spaces; the code book is codes.tsv.

  python -I e04_annotations.py <resources> <work> <dataset> [<dataset> ...]
Outputs: $EN_WORK/annot/<dataset>/<dataset>.c<chunk>.<chr>.annot.gz (<= 80 columns per chunk), codes.tsv, magma_sets.txt, annot_summary.tsv
"""
import gzip, os, re, sys
from pathlib import Path
import numpy as np
import pandas as pd

RES, WORK = Path(sys.argv[1]), Path(sys.argv[2])
DATASETS = sys.argv[3:]
GM = RES / "gene_maps"
PLINK = RES / "sldsc_zenodo10515792" / "x" / "1000G_EUR_Phase3_plink" / "1000G.EUR.QC"
MAGMA_LOC = Path(os.environ.get("FM_RES", "resources/finemapping")) / "magma/NCBI37.3/NCBI37.3.gene.loc"
WIN = 100_000
CHUNK = 80


def lift37():
    rows = []
    with gzip.open(GM / "gencode.v47lift37.basic.annotation.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1)
            rows.append((re.sub(r"[._].*$", "", gid), p[0].replace("chr", ""), int(p[3]), int(p[4])))
    d = pd.DataFrame(rows, columns=["ensembl", "chr", "start", "end"])
    d = d[d["chr"].isin([str(i) for i in range(1, 23)])]
    return d.drop_duplicates("ensembl", keep=False).set_index("ensembl")


coords = lift37()
hg = pd.read_csv(GM / "hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["ensembl_gene_id", "entrez_id"]).dropna()
hg = hg[~hg["ensembl_gene_id"].duplicated(keep=False)].set_index("ensembl_gene_id")["entrez_id"]
magma_ids = set(pd.read_csv(MAGMA_LOC, sep=r"\s+", header=None, usecols=[0], dtype=str)[0])
bims = {c: pd.read_csv(f"{PLINK}.{c}.bim", sep="\t", header=None, usecols=[0, 1, 3], names=["CHR", "SNP", "BP"])
        for c in range(1, 23)}
n_snp_total = sum(len(b) for b in bims.values())

for ds in DATASETS:
    top = pd.read_csv(WORK / "spec" / ds / "top10.tsv", sep="\t")
    types = pd.read_csv(WORK / "spec" / ds / "types.tsv", sep="\t")
    out = WORK / "annot" / ds
    out.mkdir(parents=True, exist_ok=True)
    types["code"] = [f"T{i + 1:03d}" for i in range(len(types))]
    code = dict(zip(types["type"], types["code"]))
    top["code"] = top["type"].map(code)
    # (b) MAGMA sets
    top["entrez"] = top["ensembl"].map(hg)
    with open(out / "magma_sets.txt", "w") as f:
        for t, g in top.groupby("code", sort=True):
            ids = sorted(set(g["entrez"].dropna()) & magma_ids)
            f.write(t + " " + " ".join(ids) + "\n")
    n_magma = top.dropna(subset=["entrez"]).query("entrez in @magma_ids").groupby("code").size()
    # (a) S-LDSC annotations
    top = top.join(coords, on="ensembl", how="left")
    n_coord = top.dropna(subset=["chr"]).groupby("code").size()
    frac = {c: 0 for c in types["code"]}
    for chrom, bim in bims.items():
        bp = bim["BP"].to_numpy()
        cols = {}
        g_chr = top[top["chr"] == str(chrom)]
        for c in types["code"]:
            g = g_chr[g_chr["code"] == c]
            a = np.zeros(len(bp), dtype=np.int8)
            if len(g):
                # union of [start - WIN, end + WIN] intervals via a difference array over sorted positions
                lo = np.searchsorted(bp, (g["start"] - WIN).to_numpy(), side="left")
                hi = np.searchsorted(bp, (g["end"] + WIN).to_numpy(), side="right")
                diff = np.zeros(len(bp) + 1, dtype=np.int32)
                np.add.at(diff, lo, 1)
                np.add.at(diff, hi, -1)
                a = (np.cumsum(diff[:-1]) > 0).astype(np.int8)
            cols[c] = a
            frac[c] += int(a.sum())
        # chunks of <= CHUNK columns keep the LD-score step's memory low (chr1: SNPs x columns x 8 bytes, twice)
        codes = list(types["code"])
        for k in range(0, len(codes), CHUNK):
            sub = codes[k:k + CHUNK]
            pd.DataFrame({c: cols[c] for c in sub}).to_csv(out / f"{ds}.c{k // CHUNK + 1}.{chrom}.annot.gz", sep="\t",
                                                          index=False, compression="gzip")
    types["n_top10_genes"] = types["code"].map(top.groupby("code").size())
    types["n_genes_with_hg19_coords"] = types["code"].map(n_coord)
    types["n_genes_in_magma_set"] = types["code"].map(n_magma)
    types["prop_snps_annotated"] = types["code"].map(lambda c: frac[c] / n_snp_total)
    types.to_csv(out / "codes.tsv", sep="\t", index=False)
    print(f"[{ds}] {len(types)} types; median genes with coords {types['n_genes_with_hg19_coords'].median():.0f}, "
          f"in MAGMA {types['n_genes_in_magma_set'].median():.0f}; median proportion of SNPs annotated "
          f"{types['prop_snps_annotated'].median():.3f}", flush=True)
