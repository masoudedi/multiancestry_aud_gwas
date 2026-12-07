"""GWS variants outside every COJO locus and clump (+/- 500 kb) of each independent_loci.py run: signals the LD
reference could not see (e.g. the EAS-only ALDH2 signal in a cross-ancestry run with the EUR reference).
Usage (repo root): python analysis/02_loci/gws_outside_loci.py IN_DIR OUT_DIR [PHENO] [SET]
  IN_DIR  rsID-keyed GWS files (rsid_gws_copies.py), e.g. results/independent/per_ancestry/inputs
  PHENO   AUD (default) or AUD_inout
  SET     per_ancestry (default) or nosas (cross-ancestry metas without AoU SAS; IN_DIR = results/meta/cross/inputs)"""
import os
import sys

import pandas as pd

IN, OUTD = sys.argv[1], sys.argv[2]; I = "results/independent/per_ancestry"
PH = sys.argv[3] if len(sys.argv) > 3 else "AUD"
SET = sys.argv[4] if len(sys.argv) > 4 else "per_ancestry"
os.makedirs(OUTD, exist_ok=True)
import os; os.makedirs(OUTD, exist_ok=True)
out = []
RUNS = [(f"{PH}_AoU_PAU2_cross_ancestry_QCed_hetstd", f"{PH}_AoU_PAU2_cross_EURref"), (f"{PH}_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd", f"{PH}_AoU_PAU2_cross_noAMR_SAS_EURref"),
                (f"{PH}_AoU_cross_ancestry_QCed", f"{PH}_AoU_cross_EURref"), (None, f"AoU_{PH}_trans_EURref"),
                (f"{PH}_AoU_PAU2_eur_QCed_hetstd", f"{PH}_AoU_PAU2_EUR"), (f"{PH}_AoU_PAU2_afr_QCed_hetstd", f"{PH}_AoU_PAU2_AFR"), (f"{PH}_AoU_PAU2_eas_QCed_hetstd", f"{PH}_AoU_PAU2_EAS")]
if SET == "nosas":
    I = "results/independent/cross"
    RUNS = [(f"{PH}_AoU_PAU2_cross_noSAS_QCed_hetstd", f"{PH}_AoU_PAU2_cross_noSAS_EURref"), (f"{PH}_AoU_cross_noSAS_QCed", f"{PH}_AoU_cross_noSAS_EURref")]
for f, pref in RUNS:
    if f:
        g = pd.read_csv(f"{IN}/{f}.rsid.gws.tsv.gz", sep="\t", dtype={"CHR_hg38": str}).rename(columns={"CHR_hg38": "c", "POS_hg38": "p", "MarkerName": "rs", "P-value": "P"})
    else:
        g = pd.read_csv(f"results/gwas_aou/gwas_AUD_AUD_inout_bt_2026-10-24_trans_Ancestry_3SD_ALL_{PH}_annotated.gws.tsv.gz", sep="\t", dtype={"CHROM": str}).rename(columns={"CHROM": "c", "GENPOS": "p", "RSID": "rs"})
        g["P"] = 10 ** -g.LOG10P; g["Direction"] = "."
    nopos = g.p.isna().sum(); g = g.dropna(subset=["p"])
    cl = pd.read_csv(f"{I}/{pref}.clumps.tsv", sep="\t", dtype={"CHR": str})
    lo = pd.read_csv(f"{I}/{pref}.loci.tsv", sep="\t", dtype={"CHR": str})
    def covered(c, p):
        return ((lo.CHR == c) & (lo.start - 5e5 <= p) & (lo.end + 5e5 >= p)).any() or ((cl.CHR == c) & (cl.start - 5e5 <= p) & (cl.end + 5e5 >= p)).any()
    un = g[[not covered(c, p) for c, p in zip(g.c, g.p)]].sort_values(["c", "p"]).copy()
    un["grp"] = ((un.c != un.c.shift()) | (un.p.diff() > 5e5)).cumsum()
    print(f"== {pref}: GWS without hg38 pos {nopos}; GWS outside every locus/clump (+/-500 kb): {len(un)} SNPs in {un.grp.nunique()} groups")
    for _, grp in un.groupby("grp"):
        x = grp.loc[grp.P.idxmin()]
        print(f"   {x.rs:14s} chr{x.c}:{int(x.p)} P {x.P:.1e} {x.Direction}  nGWS {len(grp)}")
        out.append(dict(run=pref, lead=x.rs, CHR=x.c, POS_hg38=int(x.p), P=x.P, Direction=x.Direction, n_gws=len(grp)))
pd.DataFrame(out).to_csv(f"{OUTD}/gws_outside_loci.tsv", sep="\t", index=False)
