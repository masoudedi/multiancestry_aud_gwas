#!/usr/bin/env python3
"""
Positions file for post_meta_qc.py --pos-file from annotated AoU REGENIE files (annotate_regenie.py: KEY, RSID,
CHR_hg19, POS_hg19 appended), for the post-meta QC of the meta-analyses run outside the Workbench, where the AoU + PAU2
variant map is not available. Output columns: SNP (= KEY, the METAL MarkerName) CHR POS (hg19) CHR_hg38 POS_hg38 RSID.
Rows without KEY are skipped; a key in several input files is written each time (post_meta_qc.py keeps the first).
PAU2-only variants: pau2_metal_input_nomap.py --pos-out (hg19 + rsID; post_meta_qc.py --chain lifts them to hg38).
Usage: python aou_pos_file.py --in gwas_..._eur_..._AUD_annotated.regenie.gz [more] --out aou_eur.pos.tsv.gz
"""
import argparse
import gzip

import pandas as pd

CHUNK = 1_000_000


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cols = ["CHROM", "GENPOS", "KEY", "RSID", "CHR_hg19", "POS_hg19"]
    n_in = n_out = 0
    with gzip.open(a.out, "wt") as fh:
        fh.write("SNP\tCHR\tPOS\tCHR_hg38\tPOS_hg38\tRSID\n")
        for f in a.inp:
            for ch in pd.read_csv(f, sep=" ", usecols=cols, dtype=str, chunksize=CHUNK):
                n_in += len(ch)
                ch = ch[ch["KEY"].notna() & (ch["KEY"] != "NA")]
                ch[["KEY", "CHR_hg19", "POS_hg19", "CHROM", "GENPOS", "RSID"]].to_csv(fh, sep="\t", index=False, header=False,
                                                                                   na_rep="NA")
                n_out += len(ch)
    print(f"{', '.join(a.inp)}: rows {n_in:,}; written (with KEY) {n_out:,} -> {a.out}")


if __name__ == "__main__":
    main()
