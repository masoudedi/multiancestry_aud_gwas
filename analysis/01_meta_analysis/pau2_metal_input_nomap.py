#!/usr/bin/env python3
"""
PAU2 METAL input without the AoU + PAU2 variant map (which is built on the Workbench), for the meta-analyses run
outside the Workbench. Same output as `make_metal_inputs.py pau2`: SNP A1 A2 EAF Beta SE P N.

Key (hg19, as build_variant_map.py): alleles trimmed of shared bases (suffix, then prefix); SNVs "chr:pos:A:B" with
sorted alleles; indels "chr:pos:REF:ALT", oriented by the AoU METAL input(s) given with --aou-keys: the orientation
that AoU has (exactly one). An indel that AoU does not have in exactly one orientation gets "amb:chr:pos:A:B" (sorted),
as the map's 'amb' class. Differences from the map: PAU2-only indels the map oriented by dbSNP get an amb: key here;
they have no AoU partner, so their meta-analysis result is the PAU2 result either way. Rows whose rsID is used twice
keep the first (as the map).
Usage: python pau2_metal_input_nomap.py --in AUD_EUR_Aug2023.txt.gz --aou-keys aou_AUD_eur.metal_input --out pau2_AUD_eur.metal_input
--pos-out (optional): positions of the written keys for post_meta_qc.py --pos-file (SNP CHR POS RSID; hg19 Position
and SNP_ID of the PAU2 row), as the variant map supplies them on the Workbench.
"""
import argparse
import gzip

import numpy as np
import pandas as pd

CHUNK = 500_000
OUT_COLS = ["SNP", "A1", "A2", "EAF", "Beta", "SE", "P", "N"]


def trim(pos, a, b):
    while len(a) > 1 and len(b) > 1 and a[-1] == b[-1]:
        a, b = a[:-1], b[:-1]
    while len(a) > 1 and len(b) > 1 and a[0] == b[0]:
        a, b, pos = a[1:], b[1:], pos + 1
    return pos, a, b


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--aou-keys", nargs="+", required=True, help="AoU METAL input(s) (make_metal_inputs.py aou)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--pos-out", help="optional positions file (SNP CHR POS RSID) of the written keys")
    a = ap.parse_args()
    keys = set()
    for f in a.aou_keys:
        for ch in pd.read_csv(f, sep="\t", usecols=["SNP"], dtype=str, chunksize=2_000_000):
            keys.update(ch.SNP[~ch.SNP.str.startswith("b38:")])
    n = dict(rows=0, snv=0, indel_aou=0, indel_amb=0, no_stat=0, dup=0, written=0)
    seen = set()
    op = gzip.open if a.out.endswith(".gz") else open
    pos_fh = None
    if a.pos_out:
        pos_fh = (gzip.open if a.pos_out.endswith(".gz") else open)(a.pos_out, "wt")
        pos_fh.write("SNP\tCHR\tPOS\tRSID\n")
    with op(a.out, "wt") as fh:
        fh.write("\t".join(OUT_COLS) + "\n")
        for ch in pd.read_csv(a.inp, sep=r"\s+", dtype=str, keep_default_na=False, chunksize=CHUNK):
            n["rows"] += len(ch)
            out = []
            for c, p, x, y in zip(ch["Chrosome"], ch["Position"], ch["Allele1"], ch["Allele2"]):
                tp, tx, ty = trim(int(p), x.upper(), y.upper())
                if len(tx) == 1 and len(ty) == 1:
                    k = f"{c}:{tp}:{min(tx, ty)}:{max(tx, ty)}"
                    n["snv"] += 1
                else:
                    k1, k2 = f"{c}:{tp}:{tx}:{ty}", f"{c}:{tp}:{ty}:{tx}"
                    h1, h2 = k1 in keys, k2 in keys
                    if h1 != h2:
                        k = k1 if h1 else k2
                        n["indel_aou"] += 1
                    else:
                        s1, s2 = sorted((tx, ty))
                        k = f"amb:{c}:{tp}:{s1}:{s2}"
                        n["indel_amb"] += 1
                out.append((k, tx, ty))
            o = np.array(out, dtype=object)
            stat = ((ch["PValue"] != "NA") & (ch["Effect"] != "NA") & (ch["SE"] != "NA") & (ch["SampleSize"] != "NA")).values
            n["no_stat"] += int((~stat).sum())
            d = pd.DataFrame({"SNP": o[stat, 0], "A1": o[stat, 1], "A2": o[stat, 2], "EAF": ch["EAF"].values[stat],
                              "Beta": ch["Effect"].values[stat], "SE": ch["SE"].values[stat], "P": ch["PValue"].values[stat],
                              "N": ch["SampleSize"].values[stat]})
            pos = pd.DataFrame({"SNP": d["SNP"].values, "CHR": ch["Chrosome"].values[stat], "POS": ch["Position"].values[stat],
                                "RSID": ch["SNP_ID"].values[stat]})
            dup = d["SNP"].duplicated() | d["SNP"].isin(seen)
            n["dup"] += int(dup.sum())
            d = d[~dup]
            if pos_fh:
                pos[~dup.values].to_csv(pos_fh, sep="\t", index=False, header=False)
            seen.update(d["SNP"])
            d.to_csv(fh, sep="\t", index=False, header=False)
            n["written"] += len(d)
    if pos_fh:
        pos_fh.close()
    msg = (f"{a.inp}: rows {n['rows']:,}; SNVs {n['snv']:,}; indels oriented by AoU {n['indel_aou']:,}; indels amb: "
           f"{n['indel_amb']:,}; missing statistics {n['no_stat']:,}; duplicate keys dropped {n['dup']:,}; written {n['written']:,}")
    print(msg)
    open(a.out.removesuffix(".gz") + ".log", "w").write(msg + "\n")


if __name__ == "__main__":
    main()
