#!/usr/bin/env python3
"""
Cross-ancestry loci without AoU SAS (primary) compared with the same meta-analyses including AoU SAS (AUD, AUD-R and
PAU), locus by locus: regions overlapping within +/- 500 kb (hg38) are the same locus. For loci found in one version
only, the lead's P in the other version is looked up in its full QCed file (RSID column).
Writes <out>.tsv (one row per locus of either version) and prints a summary per meta-analysis.
Usage (repo root): python analysis/02_loci/cross_nosas_compare.py --out results/comparison/cross/nosas_vs_5anc
"""
import argparse
import os

import pandas as pd

W = 500_000
NEW_L = "results/independent/cross"
NEW_F = os.path.expanduser("work/metal/cross")
OLD_F = "results/meta/per_ancestry/full"
PAIRS = [  # name, new loci, old loci, new full file, old full file
    ("AUD AoU+PAU2", f"{NEW_L}/AUD_AoU_PAU2_cross_noSAS_EURref", "results/independent/per_ancestry/AUD_AoU_PAU2_cross_EURref",
     f"{NEW_F}/AUD_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz", f"{OLD_F}/AUD_AoU_PAU2_cross_ancestry_QCed_hetstd.tsv.gz"),
    ("AUD-R AoU+PAU2", f"{NEW_L}/AUD_inout_AoU_PAU2_cross_noSAS_EURref", "results/independent/per_ancestry/AUD_inout_AoU_PAU2_cross_EURref",
     f"{NEW_F}/AUD_inout_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz", f"{OLD_F}/AUD_inout_AoU_PAU2_cross_ancestry_QCed_hetstd.tsv.gz"),
    ("PAU AoU+PAU2", f"{NEW_L}/PAU_AoU_PAU2_cross_noSAS_EURref", "results/independent/pau/PAU_AoU_PAU2_cross_EURref",
     f"{NEW_F}/PAU_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz", os.path.expanduser("work/metal/pau/PAU_AoU_PAU2_cross_ancestry_QCed_hetstd.tsv.gz")),
    ("AUD AoU alone", f"{NEW_L}/AUD_AoU_cross_noSAS_EURref", "results/independent/per_ancestry/AUD_AoU_cross_EURref",
     f"{NEW_F}/AUD_AoU_cross_noSAS_QCed.tsv.gz", f"{OLD_F}/AUD_AoU_cross_ancestry_QCed.tsv.gz"),
    ("AUD-R AoU alone", f"{NEW_L}/AUD_inout_AoU_cross_noSAS_EURref", "results/independent/per_ancestry/AUD_inout_AoU_cross_EURref",
     f"{NEW_F}/AUD_inout_AoU_cross_noSAS_QCed.tsv.gz", f"{OLD_F}/AUD_inout_AoU_cross_ancestry_QCed.tsv.gz"),
]


def lookup(path, rsids):
    """P-value and Direction of the given rsIDs in a full QCed file (chunked; only the needed columns)."""
    if not rsids or not os.path.exists(path):
        return pd.DataFrame(columns=["RSID", "P-value", "Direction"])
    out = []
    for ch in pd.read_csv(path, sep="\t", usecols=["RSID", "P-value", "Direction"], chunksize=2_000_000,
                          dtype={"RSID": str, "Direction": str}):
        out.append(ch[ch.RSID.isin(rsids)])
    return pd.concat(out).sort_values("P-value").drop_duplicates("RSID")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    rows = []
    for name, nl, ol, nf, of in PAIRS:
        if not os.path.exists(f"{nl}.loci.tsv"):
            print(f"{name}: no loci file {nl}.loci.tsv"); continue
        new = pd.read_csv(f"{nl}.loci.tsv", sep="\t", dtype={"CHR": str})
        old = pd.read_csv(f"{ol}.loci.tsv", sep="\t", dtype={"CHR": str})
        ov = lambda r, t: t[(t.CHR == r.CHR) & (t.end >= r.start - W) & (t.start <= r.end + W)]
        k0 = len(rows)
        for ver, t, other in [("noSAS", new, old), ("withSAS", old, new)]:
            for _, r in t.iterrows():
                m = ov(r, other)
                rows.append(dict(meta=name, version=ver, CHR=r.CHR, start=r.start, end=r.end, lead=r.lead_SNP,
                                 lead_BP=r.lead_BP, lead_p=r.lead_p, n_independent=r.n_independent,
                                 matched=";".join(m.lead_SNP) if len(m) else "",
                                 matched_p=";".join(f"{x:.2e}" for x in m.lead_p) if len(m) else ""))
        d = pd.DataFrame(rows[k0:], index=range(k0, len(rows)))
        only_new = d[(d.version == "noSAS") & (d.matched == "")]
        only_old = d[(d.version == "withSAS") & (d.matched == "")]
        p_old = lookup(of, set(only_new.lead))
        p_new = lookup(nf, set(only_old.lead))
        for idx, r in only_new.iterrows():
            x = p_old[p_old.RSID == r.lead]
            rows[idx]["lead_p_other_version"] = x["P-value"].iloc[0] if len(x) else float("nan")
            rows[idx]["direction_other_version"] = x["Direction"].iloc[0] if len(x) else ""
        for idx, r in only_old.iterrows():
            x = p_new[p_new.RSID == r.lead]
            rows[idx]["lead_p_other_version"] = x["P-value"].iloc[0] if len(x) else float("nan")
            rows[idx]["direction_other_version"] = x["Direction"].iloc[0] if len(x) else ""
        shared = (d[d.version == "noSAS"].matched != "").sum()
        print(f"\n== {name}: without SAS {len(new)} loci, with SAS {len(old)}; shared {shared}; "
              f"only without SAS {len(only_new)}; only with SAS {len(only_old)}")
        for lab, t in [("only without SAS", only_new), ("only with SAS", only_old)]:
            for idx, r in t.iterrows():
                po = rows[idx].get("lead_p_other_version")
                print(f"   {lab:17s} {r.lead:14s} chr{r.CHR}:{r.lead_BP} P {r.lead_p:.2e}; other version P {po} "
                      f"{rows[idx].get('direction_other_version', '')}")
    pd.DataFrame(rows).to_csv(f"{a.out}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
