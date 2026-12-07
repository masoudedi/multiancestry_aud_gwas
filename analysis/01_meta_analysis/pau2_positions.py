#!/usr/bin/env python3
"""Position table (hg19 + hg38) for every PAU2 AUD marker, for adding positions to METAL output.

Reads the PAU2 AUD EUR, AFR and EAS files (EAS = the rsID version made by add_rsids_pau2_eas.py),
keeps one row per marker ID (first file wins: EUR, AFR, EAS) and lifts hg19 -> hg38.

Output columns: SNP CHR POS A1 A2 CHR_hg38 POS_hg38 SOURCE
  SNP = PAU2 SNP_ID (rsID or PAU2-style ID such as chr1:762855 / 1:795177_CCT_C),
  CHR/POS = hg19 (as in PAU2), A1/A2 = PAU2 Allele1/Allele2 (A1 = effect allele, not REF),
  CHR_hg38/POS_hg38 = liftover (NA if it fails), SOURCE = file the row came from.
Use with post_meta_qc.py --pos-file (it reads SNP, CHR, POS and, if present, CHR_hg38/POS_hg38).
IDs found in more than one file at different positions or alleles go to <out>.conflicts.tsv.

Needs: python `liftover` package.

Example:
  python analysis/01_meta_analysis/pau2_positions.py \\
      --pau2-dir results/external/PAU2/full \\
      --chain resources/liftover_chains/hg19ToHg38.over.chain.gz \\
      --out results/external/PAU2/full/PAU2_AUD_positions_hg19_hg38.tsv.gz
"""
import argparse
import gzip
import os
from collections import Counter

from liftover import ChainFile

FILES = [("EUR", "AUD_EUR_Aug2023.txt.gz"), ("AFR", "AUD_AFR_Aug2023.txt.gz"), ("EAS", "AUD_EAS_2023Aug_rsids.txt.gz")]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pau2-dir", required=True)
    p.add_argument("--chain", required=True, help="hg19ToHg38.over.chain.gz")
    p.add_argument("--out", required=True, help="output .tsv.gz")
    a = p.parse_args()

    conv = ChainFile(a.chain, one_based=True)
    rows = {}          # SNP -> "CHR\tPOS\tA1\tA2\tSOURCE"
    cnt = Counter()
    prefix = a.out[:-7] if a.out.endswith(".tsv.gz") else a.out
    with open(f"{prefix}.conflicts.tsv", "w") as cf:
        cf.write("SNP\tCHR\tPOS\tA1\tA2\tSOURCE\tCHR_other\tPOS_other\tA1_other\tA2_other\tSOURCE_other\n")
        for src, name in FILES:
            path = os.path.join(a.pau2_dir, name)
            with gzip.open(path, "rt") as f:
                header = next(f).split("\t")[:5]
                if header != ["SNP_ID", "Chrosome", "Position", "Allele1", "Allele2"]:
                    raise SystemExit(f"unexpected header in {path}: {header}")
                for line in f:
                    snp, c, pos, a1, a2 = line.split("\t", 5)[:5]
                    cnt[f"{src} rows"] += 1
                    val = f"{c}\t{pos}\t{a1}\t{a2}"
                    old = rows.get(snp)
                    if old is None:
                        rows[snp] = f"{val}\t{src}"
                        cnt[f"{src} new IDs"] += 1
                    elif old.rsplit("\t", 1)[0] != val:
                        oc, op, oa1, oa2 = old.split("\t")[:4]
                        same = oc == c and op == pos and {oa1, oa2} == {a1, a2}
                        if not same:
                            cnt["IDs with another position/alleles (first kept)"] += 1
                            cf.write(f"{snp}\t{old}\t{val}\t{src}\n")
            print(f"{src}: {cnt[f'{src} rows']:,} rows, {cnt[f'{src} new IDs']:,} new IDs", flush=True)

    lifted = failed = other_chr = 0
    with gzip.open(a.out, "wt") as out:
        out.write("SNP\tCHR\tPOS\tA1\tA2\tCHR_hg38\tPOS_hg38\tSOURCE\n")
        for snp, v in rows.items():
            c, pos, a1, a2, src = v.split("\t")
            hit = conv[c][int(pos)]
            if hit:
                c38, p38 = hit[0][0].removeprefix("chr"), hit[0][1]
                lifted += 1
                other_chr += c38 != c
            else:
                c38, p38 = "NA", "NA"
                failed += 1
            out.write(f"{snp}\t{c}\t{pos}\t{a1}\t{a2}\t{c38}\t{p38}\t{src}\n")

    n = len(rows)
    print(f"Markers: {n:,} | hg38 lifted: {lifted:,} | liftover failed: {failed:,} | "
          f"to another chromosome/contig: {other_chr:,}")
    print(f"IDs with another position/alleles in a later file (first kept): "
          f"{cnt['IDs with another position/alleles (first kept)']:,} -> {prefix}.conflicts.tsv")
    print(f"Output: {a.out}")


if __name__ == "__main__":
    main()
