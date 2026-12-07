#!/usr/bin/env python3
"""
Cross-ancestry loci with AoU AMR (primary: EUR, AFR, EAS meta-analyses + AoU AMR, no SAS) compared with the
meta-analysis without AoU AMR (EUR, AFR, EAS only), locus by locus, for AUD and AUD-R. Same rules as
cross_nosas_compare.py: regions overlapping within +/- 500 kb (hg38) are the same locus; for loci found in one version
only, the lead's P in the other version is looked up in that version's full QCed file (RSID column).
Usage (repo root): python analysis/02_loci/cross_noamr_compare.py --out results/comparison/cross/withamr_vs_noamr
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cross_nosas_compare import W, lookup  # noqa: E402

NEW_L = "results/independent/cross"
OLD_L = "results/independent/per_ancestry"
NEW_F = os.path.expanduser("work/metal/cross")
OLD_F = "results/meta/per_ancestry/full"
PAIRS = [  # name, loci with AMR (primary), loci without AMR, full file with AMR, full file without AMR
    ("AUD AoU+PAU2", f"{NEW_L}/AUD_AoU_PAU2_cross_noSAS_EURref", f"{OLD_L}/AUD_AoU_PAU2_cross_noAMR_SAS_EURref",
     f"{NEW_F}/AUD_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz", f"{OLD_F}/AUD_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd.tsv.gz"),
    ("AUD-R AoU+PAU2", f"{NEW_L}/AUD_inout_AoU_PAU2_cross_noSAS_EURref", f"{OLD_L}/AUD_inout_AoU_PAU2_cross_noAMR_SAS_EURref",
     f"{NEW_F}/AUD_inout_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz",
     f"{OLD_F}/AUD_inout_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd.tsv.gz"),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for name, nl, ol, nf, of in PAIRS:
        new = pd.read_csv(f"{nl}.loci.tsv", sep="\t", dtype={"CHR": str})
        old = pd.read_csv(f"{ol}.loci.tsv", sep="\t", dtype={"CHR": str})
        ov = lambda r, t: t[(t.CHR == r.CHR) & (t.end >= r.start - W) & (t.start <= r.end + W)]
        k0 = len(rows)
        for ver, t, other in [("withAMR", new, old), ("noAMR", old, new)]:
            for _, r in t.iterrows():
                m = ov(r, other)
                rows.append(dict(meta=name, version=ver, CHR=r.CHR, start=r.start, end=r.end, lead=r.lead_SNP,
                                 lead_BP=r.lead_BP, lead_p=r.lead_p, n_independent=r.n_independent,
                                 matched=";".join(m.lead_SNP) if len(m) else "",
                                 matched_p=";".join(f"{x:.2e}" for x in m.lead_p) if len(m) else ""))
        d = pd.DataFrame(rows[k0:], index=range(k0, len(rows)))
        only_new = d[(d.version == "withAMR") & (d.matched == "")]
        only_old = d[(d.version == "noAMR") & (d.matched == "")]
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
        shared = (d[d.version == "withAMR"].matched != "").sum()
        print(f"\n== {name}: with AMR {len(new)} loci, without AMR {len(old)}; shared {shared}; "
              f"only with AMR {len(only_new)}; only without AMR {len(only_old)}")
        for lab, t in [("only with AMR", only_new), ("only without AMR", only_old)]:
            for idx, r in t.iterrows():
                print(f"   {lab:16s} {r.lead:14s} chr{r.CHR}:{r.lead_BP} P {r.lead_p:.2e}; other version P "
                      f"{rows[idx].get('lead_p_other_version')} {rows[idx].get('direction_other_version', '')}")
    pd.DataFrame(rows).to_csv(f"{a.out}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
