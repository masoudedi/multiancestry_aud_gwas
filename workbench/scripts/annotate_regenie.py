#!/usr/bin/env python3
"""
Add the variant map (build_variant_map.py) to REGENIE step 2 results: METAL key, dbSNP 156 rsID, hg19 position,
and the per-variant effective sample size.

Appends these columns at the end of every row, keeping all REGENIE columns, their order and their text (works
with or without --af-cc, so column numbers used elsewhere don't move):
  KEY       the METAL key from the map (hg19; SNVs chr:pos:A:B sorted, indels chr:pos:REF:ALT; b38:... if the
            variant doesn't lift to hg19)
  RSID      dbSNP 156 rsID (lowest number if several)
  CHR_hg19  POS_hg19
  N_EFF     4 / (1/N_CASES + 1/N_CONTROLS), this variant's own case and control counts (needs REGENIE --af-cc;
            omitted for files without N_CASES/N_CONTROLS, e.g. quantitative traits)
NA if the ID is not in the map (N_EFF is computed for every row). GENPOS stays the hg38 position.
Matching: REGENIE ID (chr:pos:ref:alt, hg38) = one of the map's AOU_IDs. Uses the per-chromosome maps
(WORKDIR/map/chr<c>.tsv.gz from build_variant_map.sh), one chromosome in memory at a time.

Usage:
  python annotate_regenie.py --map-dir variant_map/map \
      --in gwas_..._eur_..._AUD.regenie.gz --out gwas_..._eur_..._AUD_annotated.regenie.gz
  Several files: --in a.regenie.gz b.regenie.gz --out-dir annotated/ (adds _annotated before .regenie).
The log (<out>.log) gives the number of rows, how many were found in the map and how many have an rsID.
"""
import argparse
import gzip
import os
import sys

import pandas as pd

CHUNK = 500_000
NUM_TO_CHR = {"23": "X", "24": "Y", "25": "MT"}  # REGENIE writes chrX as 23


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--map-dir", required=True, help="per-chromosome maps: WORKDIR/map from build_variant_map.sh")
    p.add_argument("--in", dest="inp", nargs="+", required=True, help="REGENIE result files (.regenie or .regenie.gz)")
    p.add_argument("--out", default=None, help="output file (one --in)")
    p.add_argument("--out-dir", default=None, help="output folder (several --in)")
    return p.parse_args()


def load_map(map_dir, chrom):
    """AoU ID -> KEY, RSID, CHR_hg19, POS_hg19 for one hg38 chromosome."""
    path = os.path.join(map_dir, f"chr{NUM_TO_CHR.get(chrom, chrom)}.tsv.gz")
    cols = ["KEY", "RSID", "CHR_hg19", "POS_hg19"]
    if not os.path.exists(path):
        return pd.DataFrame(columns=cols).rename_axis("ID")
    m = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=["SNP", "CHR", "POS", "RSID", "AOU_ID"])
    m = m[m["AOU_ID"] != "NA"]
    m = m.assign(AOU_ID=m["AOU_ID"].str.split(",")).explode("AOU_ID")
    m = m.rename(columns={"SNP": "KEY", "CHR": "CHR_hg19", "POS": "POS_hg19", "AOU_ID": "ID"})
    return m.drop_duplicates("ID").set_index("ID")[cols]


def annotate(inp, out, map_dir):
    maps, n, n_found, n_rs, missing = {}, 0, 0, 0, []
    with gzip.open(out, "wt", compresslevel=6) as fh:
        first = True
        header = pd.read_csv(inp, sep=r"\s+", nrows=0).columns
        has_cc = {"N_CASES", "N_CONTROLS"} <= set(header)
        if not has_cc:
            print(f"  NOTE: {inp} has no N_CASES/N_CONTROLS (REGENIE --af-cc), so no N_EFF column", file=sys.stderr)
        for ch in pd.read_csv(inp, sep=r"\s+", dtype=str, keep_default_na=False, chunksize=CHUNK):
            ch = ch[ch["CHROM"] != "CHROM"]  # header lines repeated when per-chromosome files were concatenated
            chroms = ch["CHROM"].unique().tolist()
            for c in chroms:
                if c not in maps:
                    maps[c] = load_map(map_dir, c)
            for c in [c for c in maps if c not in chroms]:  # keep only the chromosomes of this chunk in memory
                del maps[c]
            ann = ch.join(pd.concat([maps[c] for c in chroms]), on="ID")
            if has_cc:
                nca = pd.to_numeric(ann["N_CASES"], errors="coerce")
                nco = pd.to_numeric(ann["N_CONTROLS"], errors="coerce")
                neff = 4 / (1 / nca.where(nca > 0) + 1 / nco.where(nco > 0))
                ann["N_EFF"] = neff.map(lambda x: f"{x:.1f}", na_action="ignore")
            found = ann["KEY"].notna()
            n, n_found = n + len(ann), n_found + int(found.sum())
            n_rs += int((ann["RSID"].notna() & (ann["RSID"] != "NA")).sum())
            if len(missing) < 5:
                missing += ann.loc[~found, "ID"].head(5 - len(missing)).tolist()
            ann.to_csv(fh, sep=" ", index=False, header=first, na_rep="NA")
            first = False
    msg = (f"{inp}\n  rows {n:,}; found in the map {n_found:,} ({n_found / max(n, 1):.2%}); with rsID {n_rs:,}; "
           f"not in the map {n - n_found:,}" + (f" (e.g. {', '.join(missing)})" if missing else ""))
    print(msg)
    with open(out.removesuffix(".gz") + ".log", "w") as fh:
        fh.write(msg + "\n")
    if n and n_found < n:
        print("  NOTE: IDs not in the map were not in the ID lists given to build_variant_map.sh "
              "(e.g. trans-only variants). Add their list and rebuild those chromosomes if they matter.", file=sys.stderr)


def main():
    a = parse_args()
    if len(a.inp) > 1 or a.out_dir:
        if not a.out_dir:
            sys.exit("ERROR: several --in files need --out-dir")
        os.makedirs(a.out_dir, exist_ok=True)
        for f in a.inp:
            base = os.path.basename(f).removesuffix(".gz").removesuffix(".regenie")
            annotate(f, os.path.join(a.out_dir, base + "_annotated.regenie.gz"), a.map_dir)
    else:
        if not a.out:
            sys.exit("ERROR: give --out (or --out-dir)")
        annotate(a.inp[0], a.out, a.map_dir)


if __name__ == "__main__":
    main()
