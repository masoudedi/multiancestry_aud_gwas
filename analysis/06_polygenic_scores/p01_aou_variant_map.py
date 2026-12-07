#!/usr/bin/env python3
"""
AoU srWGS (ACAF) variant map for the PRS scoring files.

One row per AoU variant ID that passed the per-ancestry step-2 variant QC (MAF >= 1 %, geno <= 10 %, HWE) in at least
one of the target groups, restricted to what the PRS uses: autosomal biallelic SNVs that are not strand-ambiguous
(A/T, C/G) and have an hg19 position (needed to join the hg19 PAU2 training statistics).

Source: the annotated REGENIE outputs of the AoU GWAS (ID, ALLELE0, ALLELE1, A1FREQ, RSID, CHR_hg19, POS_hg19),
which list exactly the variants that passed QC in each ancestry group.

Output columns: ID CHR POS RSID CHR_hg19 POS_hg19 A0 A1, then per target group <anc> in {eur, afr, amr, eas}: AF_<anc>
(frequency of A1 in that group; NA = not QC-passed there).

Usage: python -I p01_aou_variant_map.py --gwas-prefix results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24 \
          --out work/prs/aou_snv_map.tsv.gz
"""
import argparse

import pandas as pd

ANCS = ["eur", "afr", "amr", "eas"]
AMBIG = {frozenset("AT"), frozenset("CG")}
COLS = ["CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "RSID", "CHR_hg19", "POS_hg19"]


def read_anc(path):
    keep = []
    for ch in pd.read_csv(path, sep=" ", usecols=COLS, dtype={"CHR_hg19": str, "CHROM": str}, chunksize=2_000_000):
        snv = (ch["ALLELE0"].str.len() == 1) & (ch["ALLELE1"].str.len() == 1)
        ch = ch[snv & ch["POS_hg19"].notna() & ch["CHR_hg19"].isin([str(c) for c in range(1, 23)])]
        amb = [frozenset((a, b)) in AMBIG for a, b in zip(ch["ALLELE0"], ch["ALLELE1"])]
        ch = ch[[not x for x in amb]]
        keep.append(ch)
    d = pd.concat(keep, ignore_index=True)
    d["POS_hg19"] = d["POS_hg19"].astype("int64")
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gwas-prefix", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    base, afs = None, []
    for anc in ANCS:
        d = read_anc(f"{a.gwas_prefix}_{anc}_Ancestry_3SD_ALL_AUD_annotated.regenie.gz")
        print(f"{anc}: {len(d):,} biallelic non-ambiguous autosomal SNVs with hg19 position", flush=True)
        info = d[["ID", "CHROM", "GENPOS", "RSID", "CHR_hg19", "POS_hg19", "ALLELE0", "ALLELE1"]]
        base = info if base is None else pd.concat([base, info]).drop_duplicates("ID")
        afs.append(d[["ID", "A1FREQ"]].rename(columns={"A1FREQ": f"AF_{anc}"}).set_index("ID"))
    out = base.rename(columns={"CHROM": "CHR", "GENPOS": "POS", "ALLELE0": "A0", "ALLELE1": "A1"}).set_index("ID")
    out = out.join(afs, how="left").reset_index()
    # one hg19 position + allele pair should map to one AoU ID; drop the (rare) collisions
    key = out["CHR_hg19"] + ":" + out["POS_hg19"].astype(str) + ":" + [
        "".join(sorted((x, y))) for x, y in zip(out["A0"], out["A1"])]
    dup = key.duplicated(keep=False)
    print(f"union: {len(out):,} IDs; dropped {int(dup.sum()):,} with a shared hg19 position + allele pair")
    out = out[~dup]
    out.to_csv(a.out, sep="\t", index=False, na_rep="NA", compression="gzip")
    print(f"wrote {a.out}: {len(out):,} rows")


if __name__ == "__main__":
    main()
