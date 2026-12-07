#!/usr/bin/env python3
"""
S21: enhancer-gene links of fine-mapped variants (the fetch step provides the ENCODE-rE2G elements used by
s17w_positional.py).

1. fetch: ENCODE-rE2G predictions (Gschwind et al.; ENCODE4) for brain, neural, astrocyte and liver/hepatocyte
   biosamples. For each annotation (ENCODE "element gene regulatory interaction predictions") whose biosample term
   matches --terms, the "thresholded element gene links" bed files (GRCh38) are downloaded; at most --max-donors
   annotations per tissue term (sorted by accession, reproducible). A manifest records accession, term, file.
2. overlap: each credible-set variant (hg38, exact positions from S1) is intersected with every element; per
   (window, gene, biosample class) the PIP mass of the window's variants in elements linked to the gene and the max
   rE2G score are reported. Classes: brain_tissue, neural_cell, astrocyte, liver.
Also adds brain Hi-C links from the H-MAGMA annotations (variant -> gene; adult and fetal brain, neurons,
astrocytes, midbrain DA) when --hmagma-dir is given.

  python s21_e2g.py fetch --out-dir resources/finemapping/encode_re2g
  python s21_e2g.py overlap --e2g-dir ... --pip .../s04/X.polyfun.pip.tsv.gz --std .../s01/X.std.tsv.gz
      [--hmagma-dir ...] --out .../v2/X.e2g
"""
import argparse
import glob
import gzip
import json
import os
import re
import sys
import urllib.request
from collections import defaultdict

import numpy as np
import pandas as pd

ENC = "https://www.encodeproject.org"
TERMS = {  # biosample term -> class
    "head of caudate nucleus": "brain_tissue", "caudate nucleus": "brain_tissue", "putamen": "brain_tissue",
    "dorsolateral prefrontal cortex": "brain_tissue", "frontal cortex": "brain_tissue",
    "middle frontal gyrus": "brain_tissue", "posterior cingulate gyrus": "brain_tissue",
    "superior temporal gyrus": "brain_tissue", "inferior parietal cortex": "brain_tissue",
    "midbrain": "brain_tissue", "cerebellum": "brain_tissue", "cerebellar cortex": "brain_tissue",
    "brain": "brain_tissue",
    "bipolar neuron": "neural_cell", "glutamatergic neuron": "neural_cell", "neural progenitor cell": "neural_cell",
    "neuronal stem cell": "neural_cell", "ecto neural progenitor cell": "neural_cell",
    "astrocyte": "astrocyte", "astrocyte of the cerebellum": "astrocyte", "astrocyte of the spinal cord": "astrocyte",
    "astrocyte of the hippocampus": "astrocyte",
    "liver": "liver", "right lobe of liver": "liver", "left lobe of liver": "liver", "HepG2": "liver",
    "hepatocyte": "liver",
}


def get_json(url):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.loads(r.read())


def fetch(a):
    os.makedirs(a.out_dir, exist_ok=True)
    g = get_json(f"{ENC}/search/?type=Annotation&annotation_type=element+gene+regulatory+interaction+predictions"
                 f"&status=released&limit=all&field=accession&field=biosample_ontology.term_name&field=description")
    ann = [x for x in g["@graph"] if "rE2G" in x.get("description", "")
           and x.get("biosample_ontology", {}).get("term_name") in TERMS]
    by_term = defaultdict(list)
    for x in sorted(ann, key=lambda x: x["accession"]):
        by_term[x["biosample_ontology"]["term_name"]].append(x)
    rows = []
    for term, xs in sorted(by_term.items()):
        for x in xs[: a.max_donors]:
            d = get_json(f"{ENC}/annotations/{x['accession']}/")
            for f in d.get("files", []):
                if not isinstance(f, dict) or f.get("output_type") != "thresholded element gene links" \
                        or f.get("file_format") != "bed" or f.get("status") != "released":
                    continue
                dest = os.path.join(a.out_dir, f"{f['accession']}.bed.gz")
                if not os.path.exists(dest):
                    urllib.request.urlretrieve(ENC + f["href"], dest + ".part")
                    os.rename(dest + ".part", dest)
                rows.append({"annotation": x["accession"], "term": term, "class": TERMS[term],
                             "file": os.path.basename(dest), "description": x.get("description", "")})
                print(f"{term}: {x['accession']} {f['accession']}", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(a.out_dir, "manifest.tsv"), sep="\t", index=False)
    print(f"{len(rows)} files from {len({r['annotation'] for r in rows})} annotations")


def overlap(a):
    man = pd.read_csv(os.path.join(a.e2g_dir, "manifest.tsv"), sep="\t")
    P = pd.read_csv(a.pip, sep="\t", usecols=["window", "SNP", "CHR", "POS", "A1", "A2", "PIP", "in_CS"])
    P = P[(P["in_CS"].astype(str) == "True") | (P["PIP"] >= 0.001)].copy()
    # exact hg38 positions from S1
    want = set(zip(P["CHR"], P["POS"]))
    parts = []
    for ch in pd.read_csv(a.std, sep="\t", usecols=["CHR", "POS", "POS_hg38", "A1", "A2"], chunksize=2_000_000):
        parts.append(ch[[(c, p) in want for c, p in zip(ch["CHR"], ch["POS"])]])
    S = pd.concat(parts).drop_duplicates(["CHR", "POS", "A1", "A2"])
    P = P.merge(S, on=["CHR", "POS", "A1", "A2"], how="left").dropna(subset=["POS_hg38"])
    P["POS_hg38"] = P["POS_hg38"].astype(np.int64)
    by_chr = {c: d.sort_values("POS_hg38") for c, d in P.groupby("CHR")}
    rows = []
    for r in man.itertuples():
        E = pd.read_csv(os.path.join(a.e2g_dir, r.file), sep="\t", usecols=[0, 1, 2, 5, 6, 18],
                        names=["chr", "start", "end", "gene", "gene_id", "score"], header=0, compression="gzip")
        E["chr"] = E["chr"].str.replace("chr", "", regex=False)
        E = E[E["chr"].isin([str(c) for c in by_chr])]
        for c, d in by_chr.items():
            e = E[E["chr"] == str(c)]
            if e.empty:
                continue
            pos = d["POS_hg38"].to_numpy()
            # bed is 0-based half-open: variant at 1-based pos p is inside if start < p <= end
            lo = np.searchsorted(pos, e["start"].to_numpy(), side="right")
            hi = np.searchsorted(pos, e["end"].to_numpy(), side="right")
            for k in np.nonzero(hi > lo)[0]:
                for j in range(lo[k], hi[k]):
                    v = d.iloc[j]
                    rows.append({"window": v["window"], "SNP": v["SNP"], "PIP": v["PIP"],
                                 "gene_id": str(e["gene_id"].iloc[k]).split(".")[0], "gene": e["gene"].iloc[k],
                                 "score": e["score"].iloc[k], "class": r._3, "term": r.term,
                                 "annotation": r.annotation})
        print(f"  {r.term} {r.annotation}: {len(rows)} links so far", flush=True)
    L = pd.DataFrame(rows)
    if a.hmagma_dir:
        hm = []
        for f in sorted(glob.glob(os.path.join(a.hmagma_dir, "*.genes.annot"))):
            lab = os.path.basename(f).split(".")[0]
            for line in open(f):
                if line.startswith("#"):
                    continue
                t = line.split()
                gid = t[0]
                for snp in t[2:]:
                    if snp in set_snps(P):
                        hm.append((snp, gid, lab))
        H = pd.DataFrame(hm, columns=["SNP", "gene_id", "term"]).merge(P[["window", "SNP", "PIP"]], on="SNP")
        H["class"], H["score"], H["gene"], H["annotation"] = "brain_HiC", np.nan, "", H["term"]
        L = pd.concat([L, H], ignore_index=True)
    L.to_csv(a.out + ".links.tsv.gz", sep="\t", index=False, compression="gzip")
    # per window x gene x class: PIP mass in linked elements (each variant counted once per gene and class)
    u = L.drop_duplicates(["window", "SNP", "gene_id", "class"])
    G = u.groupby(["window", "gene_id", "class"]).agg(pip_mass=("PIP", "sum"), n_variants=("SNP", "size")).reset_index()
    sc = L.groupby(["window", "gene_id", "class"]).agg(max_score=("score", "max"),
                                                         n_biosamples=("annotation", "nunique")).reset_index()
    G = G.merge(sc, on=["window", "gene_id", "class"])
    G.to_csv(a.out + ".tsv", sep="\t", index=False)
    print(f"{len(L)} variant-element-gene links; {G[['window', 'gene_id']].drop_duplicates().shape[0]} window x gene pairs")


_snps = None


def set_snps(P):
    global _snps
    if _snps is None:
        _snps = set(P["SNP"])
    return _snps


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch")
    f.add_argument("--out-dir", required=True)
    f.add_argument("--max-donors", type=int, default=3)
    o = sub.add_parser("overlap")
    o.add_argument("--e2g-dir", required=True)
    o.add_argument("--pip", required=True)
    o.add_argument("--std", required=True)
    o.add_argument("--hmagma-dir", default=None)
    o.add_argument("--out", required=True)
    a = p.parse_args()
    fetch(a) if a.cmd == "fetch" else overlap(a)


if __name__ == "__main__":
    main()
