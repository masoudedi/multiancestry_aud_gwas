#!/usr/bin/env python3
"""
AUD vs AUD-R (AUD_inout): the COJO loci of each analysis (independent_loci.py) matched between the two phenotypes, and
the lead P of every unmatched locus looked up in the other phenotype's full file.

Match: same chromosome and the loci's clumped regions (hg38) within --window-kb of each other (default 500, as
loci_vs_pau2.py). Status against PAU2 from the comparison tables (per-ancestry: independent_loci_vs_pau2.tsv;
cross-ancestry and AoU alone: cross_and_aou_loci_vs_pau2.tsv).
Look-up: the unmatched lead's rsID in the other phenotype's full summary statistics (meta: results/meta/per_ancestry/full
<name>_QCed_hetstd.tsv.gz, or _QCed for the AoU-only STDERR meta; AoU: results/gwas_aou/full): P, direction,
N_eff (Weight / N_EFF). AUD-R cases and controls are subsets of the AUD cases and controls, so the two phenotypes are
not independent.
Output: results/comparison/vs_pau2/AUD_inout/AUD_vs_AUD_inout_loci.tsv (+ _summary.txt)
Usage (repo root): python analysis/02_loci/loci_aud_vs_aud_inout.py
"""
import argparse
import os

import numpy as np
import pandas as pd

I = "results/independent/per_ancestry"
C = "results/comparison/vs_pau2"
M = "results/meta/per_ancestry/full"
G = "results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24"
NS = os.path.expanduser("work/metal/cross")
RUNS = [  # label, loci prefix template, full file template, status source
    ("AoU + PAU2 EUR", "{p}_AoU_PAU2_EUR", M + "/{p}_AoU_PAU2_eur_QCed_hetstd.tsv.gz", "eur"),
    ("AoU + PAU2 AFR", "{p}_AoU_PAU2_AFR", M + "/{p}_AoU_PAU2_afr_QCed_hetstd.tsv.gz", "afr"),
    ("AoU + PAU2 EAS", "{p}_AoU_PAU2_EAS", M + "/{p}_AoU_PAU2_eas_QCed_hetstd.tsv.gz", "eas"),
    ("AoU+PAU2 cross (5 anc)", "{p}_AoU_PAU2_cross_EURref", M + "/{p}_AoU_PAU2_cross_ancestry_QCed_hetstd.tsv.gz", "cross"),
    ("AoU+PAU2 cross (no AMR/SAS)", "{p}_AoU_PAU2_cross_noAMR_SAS_EURref",
     M + "/{p}_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd.tsv.gz", "cross"),
    ("AoU cross (STDERR)", "{p}_AoU_cross_EURref", M + "/{p}_AoU_cross_ancestry_QCed.tsv.gz", "cross"),
    ("AoU EUR", "AoU_{p}_EUR", G + "_eur_Ancestry_3SD_ALL_{p}_annotated.regenie.gz", "cross"),
    ("AoU AFR", "AoU_{p}_AFR", G + "_afr_Ancestry_3SD_ALL_{p}_annotated.regenie.gz", "cross"),
    ("AoU AMR", "AoU_{p}_AMR", G + "_amr_Ancestry_3SD_ALL_{p}_annotated.regenie.gz", "cross"),
    ("AoU trans (pooled GWAS)", "AoU_{p}_trans_EURref", G + "_trans_Ancestry_3SD_ALL_{p}_annotated.regenie.gz", "cross"),
    # primary cross-ancestry meta-analyses (without AoU SAS)
    ("AoU+PAU2 cross (EUR, AFR, EAS, AMR)", "results/independent/cross/{p}_AoU_PAU2_cross_noSAS_EURref",
     NS + "/{p}_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz", "nosas"),
    ("AoU cross (STDERR; EUR, AFR, AMR, EAS)", "results/independent/cross/{p}_AoU_cross_noSAS_EURref",
     NS + "/{p}_AoU_cross_noSAS_QCed.tsv.gz", "nosas"),
]


def status_map(ph, src, label):
    comp = C if ph == "AUD" else f"{C}/AUD_inout"
    if src == "nosas":
        t = pd.read_csv(f"results/comparison/cross/{ph}/cross_and_aou_loci_vs_pau2.tsv", sep="\t")
        t = t[t.run == label]
        return dict(zip(t.lead, t.status)), dict(zip(t.lead, t.gene))
    if src == "cross":
        t = pd.read_csv(f"{comp}/cross/cross_and_aou_loci_vs_pau2.tsv", sep="\t")
        t = t[t.run == label]
        return dict(zip(t.lead, t.status)), dict(zip(t.lead, t.gene))
    t = pd.read_csv(f"{comp}/{src}/independent_loci_vs_pau2.tsv", sep="\t")
    return dict(zip(t.lead_SNP, t.status)), dict(zip(t.lead_SNP, t.nearest_gene))


def lookup(f, rsids):
    """P, direction/effect sign and N for rsIDs in a full file (read in chunks)."""
    if not rsids:
        return {}
    sep = "\t" if f.endswith(".tsv.gz") else " "
    out = {}
    for ch in pd.read_csv(f, sep=sep, dtype=str, chunksize=2_000_000, keep_default_na=False):
        if "RSID" not in ch:
            break
        x = ch[ch.RSID.isin(rsids)]
        for _, r in x.iterrows():
            if "LOG10P" in r:
                p, eff, n = 10 ** -float(r.LOG10P), r.BETA, r.N_EFF
            else:
                p, eff, n = float(r["P-value"]), r.get("Zscore", r.get("Effect", "")), r.Weight
            if r.RSID not in out or p < out[r.RSID][0]:
                out[r.RSID] = (p, eff, n)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--window-kb", type=int, default=500)
    a = ap.parse_args()
    W = a.window_kb * 1000
    rows, summ = [], []
    for label, pref, full, src in RUNS:
        base = pref if "/" in pref else f"{I}/{pref}"
        loci = {p: pd.read_csv(f"{base.format(p=p)}.loci.tsv", sep="\t", dtype={"CHR": str}) for p in ["AUD", "AUD_inout"]}
        st = {p: status_map(p, src, label) for p in ["AUD", "AUD_inout"]}
        match = {}
        for p, q in [("AUD", "AUD_inout"), ("AUD_inout", "AUD")]:
            A, B = loci[p], loci[q]
            match[p] = []
            for _, L in A.iterrows():
                hit = B[(B.CHR == L.CHR) & (B.start - W <= L.end) & (B.end + W >= L.start)]
                match[p].append(",".join(hit.lead_SNP) if len(hit) else "")
        need = {"AUD": set(), "AUD_inout": set()}  # rsIDs to look up in that phenotype's file
        for p, q in [("AUD", "AUD_inout"), ("AUD_inout", "AUD")]:
            for (_, L), m in zip(loci[p].iterrows(), match[p]):
                if not m:
                    need[q].add(L.lead_SNP)
        found = {q: lookup(full.format(p=q), need[q]) for q in need}
        for p, q in [("AUD", "AUD_inout"), ("AUD_inout", "AUD")]:
            for (_, L), m in zip(loci[p].iterrows(), match[p]):
                lk = found[q].get(L.lead_SNP) if not m else None
                rows.append(dict(run=label, phenotype=p, locus=L.locus, CHR=L.CHR, start_hg38=L.start, end_hg38=L.end,
                                 lead_SNP=L.lead_SNP, lead_P=L.lead_p, n_independent=L.n_independent,
                                 nearest_gene=st[p][1].get(L.lead_SNP, "."), status_vs_pau2=st[p][0].get(L.lead_SNP, "."),
                                 matched_locus_other_phenotype=m or "none",
                                 category="both phenotypes" if m else f"{p} only",
                                 lead_P_other_phenotype=lk[0] if lk else (np.nan if not m else ""),
                                 lead_effect_other_phenotype=lk[1] if lk else "", lead_N_other_phenotype=lk[2] if lk else ""))
        n_aud, n_in = len(loci["AUD"]), len(loci["AUD_inout"])
        both = sum(1 for m in match["AUD_inout"] if m)
        summ.append(f"{label}: AUD {n_aud} loci, AUD_inout {n_in}; AUD_inout loci matching an AUD locus {both}; "
                    f"AUD_inout only {n_in - both}; AUD only {sum(1 for m in match['AUD'] if not m)}")
    d = pd.DataFrame(rows)
    os.makedirs(f"{C}/AUD_inout", exist_ok=True)
    d.to_csv(f"{C}/AUD_inout/AUD_vs_AUD_inout_loci.tsv", sep="\t", index=False)
    only = d[d.category != "both phenotypes"].sort_values(["run", "phenotype", "lead_P"])
    lines = summ + ["", "Loci found in one phenotype only (lead P in the other phenotype's full file):"]
    for _, r in only.iterrows():
        po = r.lead_P_other_phenotype
        lines.append(f"  {r.run:28s} {r.category:15s} {r.lead_SNP:13s} chr{r.CHR}:{r.start_hg38} {str(r.nearest_gene):18s} "
                     f"P {r.lead_P:.1e}; other phenotype P {po if isinstance(po, str) else f'{po:.1e}'} [{r.status_vs_pau2}]")
    open(f"{C}/AUD_inout/AUD_vs_AUD_inout_loci_summary.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
