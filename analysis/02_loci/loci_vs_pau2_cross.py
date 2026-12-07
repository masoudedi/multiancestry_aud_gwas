"""COJO loci of the cross-ancestry meta-analyses and of the AoU-alone GWAS compared with all six PAU2 files (and the
PAU2 lead variants), with the same windows as loci_vs_pau2.py (region +/- 500 kb, hg19 via the GWS variants).
Usage (repo root): python analysis/02_loci/loci_vs_pau2_cross.py OUT_DIR [PHENO] [SET]
  PHENO  AUD (default) or AUD_inout
  SET    per_ancestry (default: cross-ancestry metas with AoU SAS and without AoU AMR/SAS, AoU-only cross-ancestry meta
         and AoU-alone GWAS) or nosas (the primary cross-ancestry metas without AoU SAS)"""
import glob, os, sys
import numpy as np, pandas as pd

OUT = sys.argv[1]
PH = sys.argv[2] if len(sys.argv) > 2 else "AUD"
SET = sys.argv[3] if len(sys.argv) > 3 else "per_ancestry"
os.makedirs(OUT, exist_ok=True)
W = 500_000
P = "results/independent/per_ancestry/inputs"
I = "results/independent/per_ancestry"
G = "results/gwas_aou"
RUNS = [  # name, loci prefix, gws file, format
    ("AoU+PAU2 cross (5 anc)", f"{I}/{PH}_AoU_PAU2_cross_EURref", f"{P}/{PH}_AoU_PAU2_cross_ancestry_QCed_hetstd.rsid.gws.tsv.gz", "metal"),
    ("AoU+PAU2 cross (no AMR/SAS)", f"{I}/{PH}_AoU_PAU2_cross_noAMR_SAS_EURref", f"{P}/{PH}_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd.rsid.gws.tsv.gz", "metal"),
    ("AoU cross (STDERR)", f"{I}/{PH}_AoU_cross_EURref", f"{P}/{PH}_AoU_cross_ancestry_QCed.rsid.gws.tsv.gz", "metal"),
    ("AoU EUR", f"{I}/AoU_{PH}_EUR", f"{G}/gwas_AUD_AUD_inout_bt_2026-10-24_eur_Ancestry_3SD_ALL_{PH}_annotated.gws.tsv.gz", "regenie"),
    ("AoU AFR", f"{I}/AoU_{PH}_AFR", f"{G}/gwas_AUD_AUD_inout_bt_2026-10-24_afr_Ancestry_3SD_ALL_{PH}_annotated.gws.tsv.gz", "regenie"),
    ("AoU AMR", f"{I}/AoU_{PH}_AMR", f"{G}/gwas_AUD_AUD_inout_bt_2026-10-24_amr_Ancestry_3SD_ALL_{PH}_annotated.gws.tsv.gz", "regenie"),
    ("AoU trans (pooled GWAS)", f"{I}/AoU_{PH}_trans_EURref", f"{G}/gwas_AUD_AUD_inout_bt_2026-10-24_trans_Ancestry_3SD_ALL_{PH}_annotated.gws.tsv.gz", "regenie"),
]
if SET == "nosas":
    IN, PN = "results/independent/cross", "results/meta/cross/inputs"
    RUNS = [("AoU+PAU2 cross (EUR, AFR, EAS, AMR)", f"{IN}/{PH}_AoU_PAU2_cross_noSAS_EURref", f"{PN}/{PH}_AoU_PAU2_cross_noSAS_QCed_hetstd.rsid.gws.tsv.gz", "metal"),
            ("AoU cross (STDERR; EUR, AFR, AMR, EAS)", f"{IN}/{PH}_AoU_cross_noSAS_EURref", f"{PN}/{PH}_AoU_cross_noSAS_QCed.rsid.gws.tsv.gz", "metal")]
PAU2_FILES = ["AUD_EUR_Aug2023", "AUD_AFR_Aug2023", "AUD_EAS_2023Aug", "PAU_EUR_Aug2023", "PAU_SAS_Aug2023", "PAU_trans_ancestry_Aug2023"]
sig = {}
for n in PAU2_FILES:
    d = pd.read_csv(glob.glob(f"results/external/PAU2/significant/{n}_P5e-8.tsv.gz")[0], sep="\t", low_memory=False)
    d = d.rename(columns={"Chrosome": "CHR", "Position": "POS", "PValue": "P", "chr": "CHR", "pos": "POS", "Pvalue": "P"})
    d["CHR"] = d["CHR"].astype(str).str.removeprefix("chr")
    sig[n] = d[["CHR", "POS", "P"]]
s01 = pd.read_csv("resources/published/pau2/S01_independent_variants.tsv", sep="\t", dtype={"Chr": str})
g = pd.read_csv(os.path.expanduser("resources/gene_annotation/ncbiRefSeqSelect_hg38.txt.gz"), sep="\t", header=None, usecols=[1, 2, 4, 5, 12])
g.columns = ["acc", "chrom", "s", "e", "gene"]
g = g[g.acc.str.startswith("NM_") & ~g.chrom.str.contains("_")].assign(CHR=lambda x: x.chrom.str.removeprefix("chr"))

def nearest(c, p):
    t = g[g.CHR == str(c)]
    d = np.where((t.s <= p) & (t.e >= p), 0, np.minimum((t.s - p).abs(), (t.e - p).abs()))
    t = t.assign(d=d).sort_values("d")
    ins = t[t.d == 0].gene.unique()
    return "/".join(ins[:2]) if len(ins) else f"{t.iloc[0].gene} ({t.iloc[0].d/1000:.0f} kb)"

def load(f, fmt):
    d = pd.read_csv(f, sep="\t", low_memory=False)
    if fmt == "regenie":
        d = d.rename(columns={"CHROM": "c38", "GENPOS": "p38", "CHR_hg19": "c19", "POS_hg19": "p19", "RSID": "rs"})
        d["P"] = 10 ** -d.LOG10P
        d["Direction"] = "."
        d["I2"] = np.nan
    else:
        d = d.rename(columns={"CHR_hg38": "c38", "POS_hg38": "p38", "CHR": "c19", "POS": "p19", "MarkerName": "rs", "HetISq": "I2"})
        d["P"] = d["P-value"]
    for c in ["c38", "c19"]:
        d[c] = pd.to_numeric(d[c], errors="coerce").astype("Int64").astype(str)
    return d

# per-ancestry meta loci (is this cross-ancestry locus already a per-ancestry locus?)
anc_loci = {a: pd.read_csv(f"{I}/{PH}_AoU_PAU2_{a}.loci.tsv", sep="\t", dtype={"CHR": str}) for a in ["EUR", "AFR", "EAS"]}


allrows = []
for name, pref, f, fmt in RUNS:
    loci = pd.read_csv(f"{pref}.loci.tsv", sep="\t", dtype={"CHR": str})
    d = load(f, fmt)
    for _, L in loci.iterrows():
        c, st, en = L.CHR, L.start, L.end
        inreg = d[(d.c38 == c) & d.p38.between(st, en)]
        lead = d[d.rs == L.lead_SNP].iloc[0]
        lo19, hi19 = inreg.p19.min() - W, inreg.p19.max() + W
        c19 = str(lead.c19)
        files = {n: s.loc[(s.CHR == c19) & s.POS.between(lo19, hi19), "P"].min() for n, s in sig.items()}
        files = {n: x for n, x in files.items() if pd.notna(x)}
        ld = s01[(s01.Chr == c19) & s01.Pos.between(lo19, hi19)]
        aud = [n for n in files if n.startswith("AUD_")]
        status = "known_pau2_aud" if aud else "known_pau2_other" if (files or len(ld)) else "new_vs_pau2"
        inanc = [a for a, t in anc_loci.items() if ((t.CHR == c) & (t.start - W <= en) & (t.end + W >= st)).any()]
        allrows.append(dict(run=name, CHR=c, start_hg38=st, end_hg38=en, lead=L.lead_SNP, lead_POS_hg38=L.lead_BP,
                            P=lead.P, Direction=lead.Direction, I2=lead.I2, I2_std=lead.get("HetISq_std", np.nan),
                            low_neff=lead.get("FLAG_LOW_NEFF", np.nan), n_gws=len(inreg), n_indep=L.n_independent,
                            indep=L.independent_SNPs, gene=nearest(c, L.lead_BP), status=status,
                            pau2_files=";".join(f"{n}({x:.1e})" for n, x in sorted(files.items(), key=lambda t: t[1])) or ".",
                            pau2_leads=";".join(f"{r}({gn},{an})" for r, gn, an in zip(ld.rsID, ld.nearestGene, ld.analysis)) or ".",
                            per_anc_meta_locus=",".join(inanc) or "none"))
res = pd.DataFrame(allrows).sort_values(["run", "P"])
res.to_csv(f"{OUT}/cross_and_aou_loci_vs_pau2.tsv", sep="\t", index=False)
for name, t in res.groupby("run", sort=False):
    print(f"\n=== {name}: {len(t)} loci; {t.status.value_counts().to_dict()}; per-ancestry meta locus: {t.per_anc_meta_locus.value_counts().to_dict()}")
    show = t if len(t) <= 15 else t[(t.status == "new_vs_pau2") | (t.per_anc_meta_locus == "none")]
    for _, r in show.iterrows():
        print(f"  {r.lead:12s} chr{r.CHR}:{r.lead_POS_hg38} {r.gene:22s} P {r.P:.1e} {r.Direction:6s} I2 {r.I2} I2std {r.I2_std if pd.notna(r.I2_std) else '.'} "
              f"[{r.status}] perAnc={r.per_anc_meta_locus} nIndep={r.n_indep} PAU2={r.pau2_files[:60]}")
