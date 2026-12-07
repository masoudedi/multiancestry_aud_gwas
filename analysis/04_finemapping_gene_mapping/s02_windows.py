#!/usr/bin/env python3
"""
S2. Fine-mapping windows from a loci table: each locus's clumped region + --flank on each side, overlapping windows
merged (PGC-MDD), MHC windows dropped.

Input loci (found from the header):
  independent_loci.py <out>.loci.tsv   locus CHR start end lead_SNP lead_BP lead_p n_independent independent_SNPs
  independent_loci.py <out>.clumps.tsv CHR BP SNP P TOTAL start end
Positions are those of the LD reference used for the loci (hg38; --loci-build hg19 otherwise).

The S1 standard table (<name>.std.tsv.gz, POS = hg19, POS_hg38) gives each window's span in the other build, from the
variants inside it, and the number of variants.

Output (tab-separated): window CHR start_hg38 end_hg38 start_hg19 end_hg19 lead_SNP lead_P loci n_independent
independent_SNPs n_variants. MHC = chr6:25-34 Mb (hg19, or hg38 when only hg38 is known).

Example:
  python s02_windows.py --loci results/independent/per_ancestry/AUD_AoU_PAU2_EUR.loci.tsv \
      --std $FM_WORK/AoU_PAU2_AUD_EUR/s01/AoU_PAU2_AUD_EUR.std.tsv.gz --out results/finemapping/AoU_PAU2_AUD_EUR/windows.tsv
"""
import argparse

import numpy as np
import pandas as pd

MHC = (6, 25_000_000, 34_000_000)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--loci", required=True)
    p.add_argument("--std", required=True, help="S1 standard table")
    p.add_argument("--out", required=True)
    p.add_argument("--flank", type=int, default=50_000, help="bp added on each side (default 50 kb, PGC)")
    p.add_argument("--loci-build", choices=["hg38", "hg19"], default="hg38")
    return p.parse_args()


def read_loci(path):
    d = pd.read_csv(path, sep="\t")
    if "locus" in d:
        d = d.rename(columns={"lead_SNP": "SNP", "lead_p": "P"})
        d["loci"] = d["locus"].astype(str)
        d["indep"] = d["independent_SNPs"].astype(str)
        d["n_indep"] = d["n_independent"]
    elif {"SNP", "P", "start", "end"} <= set(d.columns):
        d["loci"] = d["SNP"]
        d["indep"] = d["SNP"]
        d["n_indep"] = 1
    else:
        raise SystemExit(f"ERROR: {path} is neither a loci nor a clumps table")
    return d[["CHR", "start", "end", "SNP", "P", "loci", "indep", "n_indep"]]


def merge(d, flank):
    d = d.assign(ws=(d["start"] - flank).clip(lower=1), we=d["end"] + flank).sort_values(["CHR", "ws"])
    out = []
    for chrom, g in d.groupby("CHR", sort=True):
        cur = None
        for _, r in g.iterrows():
            if cur is not None and r["ws"] <= cur["we"]:
                cur["we"] = max(cur["we"], r["we"])
                cur["rows"].append(r)
            else:
                if cur is not None:
                    out.append(cur)
                cur = {"CHR": chrom, "ws": r["ws"], "we": r["we"], "rows": [r]}
        out.append(cur)
    rows = []
    for w in out:
        g = pd.DataFrame(w["rows"])
        lead = g.loc[g["P"].idxmin()]
        rows.append({"CHR": int(w["CHR"]), "start": int(w["ws"]), "end": int(w["we"]), "lead_SNP": lead["SNP"],
                     "lead_P": lead["P"], "loci": ",".join(g["loci"]), "n_independent": int(g["n_indep"].sum()),
                     "independent_SNPs": ",".join(g["indep"])})
    return pd.DataFrame(rows)


def main():
    a = parse_args()
    loci = read_loci(a.loci)
    w = merge(loci, a.flank)
    print(f"{len(loci)} loci -> {len(w)} windows after +/- {a.flank // 1000} kb and merging")
    std = pd.read_csv(a.std, sep="\t", usecols=["CHR", "POS", "POS_hg38"])
    here, other = ("POS_hg38", "POS") if a.loci_build == "hg38" else ("POS", "POS_hg38")
    spans = []
    for _, r in w.iterrows():
        v = std[(std["CHR"] == r["CHR"]) & std[here].between(r["start"], r["end"])]
        o = v[other].dropna()
        spans.append((int(o.min()) if len(o) else np.nan, int(o.max()) if len(o) else np.nan, len(v)))
    w["o_start"], w["o_end"], w["n_variants"] = zip(*spans)
    b38, b19 = (("start", "end"), ("o_start", "o_end")) if a.loci_build == "hg38" else \
        (("o_start", "o_end"), ("start", "end"))
    w = w.rename(columns={b38[0]: "start_hg38", b38[1]: "end_hg38", b19[0]: "start_hg19", b19[1]: "end_hg19"})
    # a window whose span in the other build is much longer than in its own build crosses a rearrangement
    ratio = (w["end_hg19"] - w["start_hg19"]) / (w["end_hg38"] - w["start_hg38"])
    for _, r in w[(ratio > 1.5) | (ratio < 0.67)].iterrows():
        print(f"  WARNING: {r['CHR']}:{r['start_hg38']}-{r['end_hg38']} (hg38) spans "
              f"{r['start_hg19']}-{r['end_hg19']} in hg19; check the liftover")
    s19 = w["start_hg19"].fillna(w["start_hg38"])
    e19 = w["end_hg19"].fillna(w["end_hg38"])
    mhc = (w["CHR"] == MHC[0]) & (e19 >= MHC[1]) & (s19 <= MHC[2])
    for _, r in w[mhc].iterrows():
        print(f"  MHC window dropped: chr6:{r['start_hg38']}-{r['end_hg38']} (hg38), lead {r['lead_SNP']}")
    w = w[~mhc].reset_index(drop=True)
    w.insert(0, "window", [f"W{i + 1:03d}_chr{c}_{s}" for i, (c, s) in enumerate(zip(w["CHR"], w["start_hg38"]))])
    for c in ("start_hg19", "end_hg19"):
        w[c] = w[c].astype("Int64")
    cols = ["window", "CHR", "start_hg38", "end_hg38", "start_hg19", "end_hg19", "lead_SNP", "lead_P", "loci",
            "n_independent", "independent_SNPs", "n_variants"]
    w[cols].to_csv(a.out, sep="\t", index=False, na_rep="NA")
    print(f"{len(w)} windows written to {a.out}; variants per window: median {w['n_variants'].median():.0f}, "
          f"max {w['n_variants'].max()}; windows with >= 2 independent variants: {(w['n_independent'] >= 2).sum()}")


if __name__ == "__main__":
    main()
