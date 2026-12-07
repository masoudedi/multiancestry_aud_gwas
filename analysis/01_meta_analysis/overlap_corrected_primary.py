#!/usr/bin/env python3
"""
Meta-analyses corrected for the correlation between AoU and PAU2 test statistics (primary results).

Correction (Lin & Sullivan 2009):
  per-ancestry meta a (AoU + PAU2):  v_a = 1 + 2 c_a sqrt(n1 n2)/(n1 + n2), c_a = AoU-PAU2 LDSC cross-trait intercept
                                     (AoU LD scores; Pan-UKB where the AoU-LD estimate is missing), n = expected N_eff;
                                     v = 1 for variants present in one study only
  cross-ancestry meta:               Var(Z) = sum_a W_a v_a / sum_a W_a over the inputs present at the variant
                                     (W_a = per-variant METAL weight of each input; AoU-only inputs v = 1);
  corrected P = 2 Phi(-|Z| / sqrt(Var)).
Every AoU + PAU2 meta-analysis is corrected: EUR / AFR / EAS (AUD, AUD-R), cross-ancestry without SAS (primary), with
SAS and without AMR (sensitivity), and the PAU meta-analyses (AoU AUD + PAU2 PAU; c = AoU AUD vs PAU2 PAU). Loci are
defined on the uncorrected statistics (clumping + COJO); a locus is significant after correction when a genome-wide
significant variant inside its window keeps P < 5e-8. AoU-only analyses are unaffected.

Inputs: LDSC rg tables (ldsc_run.py / ldsc_summary.py, AoU LD and Pan-UKB), the GWS rows of every meta-analysis, the
METAL inputs of the cross-ancestry meta-analyses (run_meta_analyses.sh, $METAL_WORK), the table of loci of all
analyses (results/supplementary_tables/ST08_loci_all_analyses.tsv, i.e. Supplementary Table 4), the COJO and
comparison tables of analysis/02_loci, and the fine-mapping regions (make_aou_ld_upload.py).
Outputs (results/ldsc/aou_ld/corrected_primary/):
  loci_corrected.tsv            every locus of all AUD / AUD-R analyses + corrected P, best variant, flag
  cojo_corrected.tsv            conditionally independent variants of the EUR / cross-ancestry AUD meta-analyses
  separate_leads_corrected.tsv  EUR clump leads kept as separate loci, corrected P
  comparisons_corrected.tsv     loci with/without SAS, with/without AMR, AUD vs AUD-R and PAU, corrected
  gws_counts.tsv                GWS variants before / after correction per analysis
  finemap_regions_corrected.tsv fine-mapping regions with the loci they contain and whether any is kept
  summary.txt                   c, v and counts per analysis
Usage (repo root): python -I analysis/01_meta_analysis/overlap_corrected_primary.py
"""
import os
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import norm

A = "results/ldsc/aou_ld"
L = "results/ldsc/panukb"
O = f"{A}/corrected_primary"
ST = "results/supplementary_tables"
MN = MP = os.environ.get("METAL_WORK", "work/metal")  # METAL inputs and outputs of run_meta_analyses.sh
IN25 = "results/independent/per_ancestry/inputs"
INNS = "results/meta/cross/inputs"
C25 = "results/comparison/vs_pau2"
CNS = "results/comparison/cross"
GWSP = 5e-8
os.makedirs(O, exist_ok=True)

rga = pd.read_csv(f"{A}/ldsc_rg.tsv", sep="\t")
rgp = pd.read_csv(f"{L}/ldsc_rg.tsv", sep="\t")
reg = pd.read_csv(f"{L}/datasets.tsv", sep="\t").set_index("dataset_id")


def cint(a, b, tab):
    m = tab[((tab.trait1 == a) & (tab.trait2 == b)) | ((tab.trait1 == b) & (tab.trait2 == a))]
    return float(m["gcov_int"].iloc[0]) if len(m) else np.nan


def v_pair(a, b):
    """Null variance of a two-study meta (AoU dataset a, PAU2 dataset b); AoU LD intercept, else Pan-UKB."""
    c, src = cint(a, b, rga), "AoU LD"
    if np.isnan(c):
        c, src = cint(a, b, rgp), "Pan-UKB LD"
    if np.isnan(c):
        return 1.0, np.nan, "not estimable (v = 1)"
    n1, n2 = reg.loc[a, "neff_expected"], reg.loc[b, "neff_expected"]
    return 1 + 2 * np.sqrt(n1 * n2) * c / (n1 + n2), c, src


V = {  # (phenotype, ancestry meta) -> (v, c, source)
    ("AUD", "EUR"): v_pair("AoU_AUD_EUR", "PAU2_AUD_EUR"), ("AUD", "AFR"): v_pair("AoU_AUD_AFR", "PAU2_AUD_AFR"),
    ("AUD", "EAS"): v_pair("AoU_AUD_EAS", "PAU2_AUD_EAS"),
    ("AUDinout", "EUR"): v_pair("AoU_AUDinout_EUR", "PAU2_AUD_EUR"),
    ("AUDinout", "AFR"): v_pair("AoU_AUDinout_AFR", "PAU2_AUD_AFR"),
    ("AUDinout", "EAS"): v_pair("AoU_AUDinout_EAS", "PAU2_AUD_EAS"),
    ("PAU", "EUR"): v_pair("AoU_AUD_EUR", "PAU2_PAU_EUR"), ("PAU", "SAS"): v_pair("AoU_AUD_SAS", "PAU2_PAU_SAS"),
}
ONE = (1.0, 0.0, "AoU only")


def zabs(p):
    return norm.isf(np.clip(np.asarray(p, float), 1e-300, 1) / 2)


def pcorr(p, v):
    return 2 * norm.sf(zabs(p) / np.sqrt(v))


def read_gws(f):
    g = pd.read_csv(f, sep="\t", low_memory=False)
    if "KEY" not in g:
        g["KEY"] = g["MarkerName"]
    if "RSID" not in g:
        g["RSID"] = g["MarkerName"]
    g["CHRn"] = pd.to_numeric(g["CHR_hg38"], errors="coerce")
    return g


def read_inputs(need):
    """One awk pass per METAL input file over the union of keys of every analysis using it: weight (column 8) and, for
    the per-ancestry meta tables (.tbl), their Direction (column 11), to tell whether both AoU and PAU2 contribute."""
    out = {}
    with tempfile.TemporaryDirectory() as td:
        for f, keys in need.items():
            kf = f"{td}/keys.txt"
            pd.Series(sorted(keys)).to_csv(kf, index=False, header=False)
            col = "$11" if f.endswith(".tbl") else "\"x\""
            o = f"{td}/w.tsv"
            with open(o, "w") as fh:
                subprocess.run(["awk", "-F\t", f"NR==FNR{{k[$1];next}} ($1 in k){{print $1\"\\t\"$8\"\\t\"{col}}}", kf, f],
                               check=True, stdout=fh)
            out[f] = pd.read_csv(o, sep="\t", header=None, names=["key", "w", "dir"], index_col=0,
                                 dtype={"dir": str}).groupby(level=0).first()
            print(f"  read {os.path.basename(f)}: {len(out[f]):,} of {len(keys):,} keys", flush=True)
    return out


# analysis -> (GWS file, per-ancestry v or list of (input file, v) in Direction order)
CR = {
    ("AUD", "CROSS"): (f"{INNS}/AUD_AoU_PAU2_cross_noSAS_QCed_hetstd.rsid.gws.tsv.gz",
                       [(f"{MN}/AUD_AoU_PAU2_eur_ws.tbl", V[("AUD", "EUR")]), (f"{MN}/AUD_AoU_PAU2_afr_ws.tbl", V[("AUD", "AFR")]),
                        (f"{MN}/AUD_AoU_PAU2_eas_ws.tbl", V[("AUD", "EAS")]), (f"{MN}/aou_AUD_amr.metal_input", ONE)]),
    ("AUD", "CROSS5"): (f"{IN25}/AUD_AoU_PAU2_cross_ancestry_QCed_hetstd.rsid.gws.tsv.gz",
                        [(f"{MN}/AUD_AoU_PAU2_eur_ws.tbl", V[("AUD", "EUR")]), (f"{MN}/AUD_AoU_PAU2_afr_ws.tbl", V[("AUD", "AFR")]),
                         (f"{MN}/AUD_AoU_PAU2_eas_ws.tbl", V[("AUD", "EAS")]), (f"{MN}/aou_AUD_amr.metal_input", ONE),
                         (f"{MN}/aou_AUD_sas.metal_input", ONE)]),
    ("AUD", "CROSS3"): (f"{IN25}/AUD_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd.rsid.gws.tsv.gz",
                        [(f"{MN}/AUD_AoU_PAU2_eur_ws.tbl", V[("AUD", "EUR")]), (f"{MN}/AUD_AoU_PAU2_afr_ws.tbl", V[("AUD", "AFR")]),
                         (f"{MN}/AUD_AoU_PAU2_eas_ws.tbl", V[("AUD", "EAS")])]),
    ("AUDinout", "CROSS"): (f"{INNS}/AUD_inout_AoU_PAU2_cross_noSAS_QCed_hetstd.rsid.gws.tsv.gz",
                            [(f"{MN}/AUD_inout_AoU_PAU2_eur_ws.tbl", V[("AUDinout", "EUR")]),
                             (f"{MN}/AUD_inout_AoU_PAU2_afr_ws.tbl", V[("AUDinout", "AFR")]),
                             (f"{MN}/AUD_inout_AoU_PAU2_eas_ws.tbl", V[("AUDinout", "EAS")]),
                             (f"{MN}/aou_AUD_inout_amr.metal_input", ONE)]),
    ("AUDinout", "CROSS5"): (f"{IN25}/AUD_inout_AoU_PAU2_cross_ancestry_QCed_hetstd.rsid.gws.tsv.gz",
                             [(f"{MN}/AUD_inout_AoU_PAU2_eur_ws.tbl", V[("AUDinout", "EUR")]),
                              (f"{MN}/AUD_inout_AoU_PAU2_afr_ws.tbl", V[("AUDinout", "AFR")]),
                              (f"{MN}/AUD_inout_AoU_PAU2_eas_ws.tbl", V[("AUDinout", "EAS")]),
                              (f"{MN}/aou_AUD_inout_amr.metal_input", ONE), (f"{MN}/aou_AUD_inout_sas.metal_input", ONE)]),
    ("AUDinout", "CROSS3"): (f"{IN25}/AUD_inout_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd.rsid.gws.tsv.gz",
                             [(f"{MN}/AUD_inout_AoU_PAU2_eur_ws.tbl", V[("AUDinout", "EUR")]),
                              (f"{MN}/AUD_inout_AoU_PAU2_afr_ws.tbl", V[("AUDinout", "AFR")]),
                              (f"{MN}/AUD_inout_AoU_PAU2_eas_ws.tbl", V[("AUDinout", "EAS")])]),
    ("PAU", "CROSS"): (f"{INNS}/PAU_AoU_PAU2_cross_noSAS_QCed_hetstd.rsid.gws.tsv.gz",
                       [(f"{MP}/PAU_AoU_PAU2_eur1.tbl", V[("PAU", "EUR")]), (f"{MP}/AUD_AoU_PAU2_afr1.tbl", V[("AUD", "AFR")]),
                        (f"{MP}/AUD_AoU_PAU2_eas1.tbl", V[("AUD", "EAS")]), (f"{MN}/aou_AUD_amr.metal_input", ONE)]),
    ("PAU", "CROSS5"): ("results/meta/pau/PAU_AoU_PAU2_cross_ancestry_QCed_hetstd.gws.tsv.gz",
                        [(f"{MP}/PAU_AoU_PAU2_eur1.tbl", V[("PAU", "EUR")]), (f"{MP}/AUD_AoU_PAU2_afr1.tbl", V[("AUD", "AFR")]),
                         (f"{MP}/AUD_AoU_PAU2_eas1.tbl", V[("AUD", "EAS")]), (f"{MN}/aou_AUD_amr.metal_input", ONE),
                         (f"{MP}/PAU_AoU_PAU2_sas1.tbl", V[("PAU", "SAS")])]),
}
UNI = {
    ("AUD", "EUR"): f"{IN25}/AUD_AoU_PAU2_eur_QCed_hetstd.rsid.gws.tsv.gz",
    ("AUD", "AFR"): f"{IN25}/AUD_AoU_PAU2_afr_QCed_hetstd.rsid.gws.tsv.gz",
    ("AUD", "EAS"): f"{IN25}/AUD_AoU_PAU2_eas_QCed_hetstd.rsid.gws.tsv.gz",
    ("AUDinout", "EUR"): f"{IN25}/AUD_inout_AoU_PAU2_eur_QCed_hetstd.rsid.gws.tsv.gz",
    ("AUDinout", "AFR"): f"{IN25}/AUD_inout_AoU_PAU2_afr_QCed_hetstd.rsid.gws.tsv.gz",
    ("AUDinout", "EAS"): f"{IN25}/AUD_inout_AoU_PAU2_eas_QCed_hetstd.rsid.gws.tsv.gz",
    ("PAU", "EUR"): "results/meta/pau/PAU_AoU_PAU2_eur_QCed_hetstd.gws.tsv.gz",
}

summ, gcount, G = [], [], {}
CACHE = f"{O}/_corrected_gws_cache.pkl"  # delete to recompute
GW = {k: read_gws(f) for k, f in UNI.items()}
GW.update({k: read_gws(f) for k, (f, _) in CR.items()})
need = {}
for k, (_, ins) in CR.items():
    for f, _ in ins:
        if os.path.exists(f):
            need.setdefault(f, set()).update(GW[k].KEY)
INP = None if os.path.exists(CACHE) else read_inputs(need)


def both(d):
    """A two-study (PAU2, AoU) Direction with both studies present; v applies only then (w1 or w2 = 0 gives v = 1)."""
    s = str(d)
    return len(s) >= 2 and "?" not in s[:2]


CACHED = pd.read_pickle(CACHE) if os.path.exists(CACHE) else None
SUMM_K = {}
for k in list(UNI) + list(CR):
    g = GW[k]
    if CACHED is not None:
        g = CACHED[k][0]; summ.extend(CACHED[k][1]); G[k] = g
        gcount.append({"phenotype": k[0], "analysis": k[1], "GWS_uncorrected": len(g), "GWS_corrected": int((g.P_corrected < GWSP).sum())})
        continue
    s0 = len(summ)
    if k in UNI:
        vv, c, src = V[k]
        bothp = np.array([both(d) for d in g.Direction])
        g["var_inflation"] = np.where(bothp, vv, 1.0)
        summ.append(f"{k[0]} {k[1]}: c = {c:.4f} [{src}], Var(Z) x {vv:.4f} "
                    f"({int((~bothp).sum())} GWS variants in one study only: v = 1)")
    else:
        ins = CR[k][1]
        files = [x[0] for x in ins]
        nd = len(files)
        have = np.array([os.path.exists(x) for x in files])  # a missing AoU-only input (AUD-R SAS): weight = rest
        pres = np.array([[ch != "?" for ch in s[:nd]] for s in g.Direction.astype(str)])
        W = np.zeros((len(g), nd))
        VS = np.ones((len(g), nd))
        for j, (f, vtuple) in enumerate(ins):
            if not have[j]:
                continue
            t = INP[f].reindex(g.KEY.values)
            W[:, j] = np.nan_to_num(t.w.to_numpy(float))
            if f.endswith(".tbl"):  # per-ancestry AoU + PAU2 meta: inflation only where both studies contribute
                VS[:, j] = np.where([both(d) for d in t.dir], vtuple[0], 1.0)
            else:
                VS[:, j] = vtuple[0]
        W = W * pres
        for j in np.where(~have)[0]:
            W[:, j] = np.clip(g.Weight.to_numpy() - W.sum(1), 0, None) * pres[:, j]
            summ.append(f"{k[0]} {k[1]}: input {os.path.basename(files[j])} not on disk; weight = METAL Weight - other inputs")
        g["var_inflation"] = (W * VS).sum(1) / W.sum(1)
        ratio = W.sum(1) / g.Weight.to_numpy()
        summ.append(f"{k[0]} {k[1]}: sum of input weights / METAL Weight median {np.median(ratio):.4f} "
                    f"(5th-95th pct {np.percentile(ratio, 5):.4f}-{np.percentile(ratio, 95):.4f}); "
                    f"Var(Z) {g.var_inflation.min():.4f}-{g.var_inflation.max():.4f}")
    g["P_corrected"] = pcorr(g["P-value"], g["var_inflation"])
    G[k] = g
    SUMM_K[k] = summ[s0:]
    gcount.append({"phenotype": k[0], "analysis": k[1], "GWS_uncorrected": len(g),
                   "GWS_corrected": int((g.P_corrected < GWSP).sum())})
if CACHED is None:
    pd.to_pickle({k: (G[k], SUMM_K[k]) for k in G}, CACHE)
pd.DataFrame(gcount).to_csv(f"{O}/gws_counts.tsv", sep="\t", index=False)


def win(g, chr_, s, e):
    x = g[(g.CHRn == float(chr_)) & (g.POS_hg38 >= s) & (g.POS_hg38 <= e)]
    if not len(x):
        return np.nan, "", np.nan
    i = x.P_corrected.idxmin()
    return x.loc[i, "P_corrected"], x.loc[i, "RSID"], x.loc[i, "var_inflation"]


def lead_corr(g, rsid, p):
    x = g[g.RSID == rsid]
    if len(x):
        return float(x.P_corrected.iloc[0])
    return np.nan


# ---- loci of all AUD / AUD-R analyses (Supplementary Table 4) ---------------------------------------------------------
st8 = pd.read_csv(f"{ST}/ST08_loci_all_analyses.tsv", sep="\t", low_memory=False)
AN = {"AoU+PAU2 EUR": "EUR", "AoU+PAU2 AFR": "AFR", "AoU+PAU2 EAS": "EAS", "AoU+PAU2 cross (EUR, AFR, EAS, AMR)": "CROSS"}
rows = []
for _, r in st8.iterrows():
    ph = "AUD" if r.phenotype == "AUD" else "AUDinout"
    row = {"phenotype": r.phenotype, "analysis": r.analysis, "lead_SNP": r.lead_SNP, "CHR": r.CHR,
           "start_hg38": r.start_hg38, "end_hg38": r.end_hg38, "P_meta": r.P_meta, "status": r.status,
           "nearest_gene": r.nearest_gene}
    if r.analysis in AN:
        g = G[(ph, AN[r.analysis])]
        pc, rs, vi = win(g, r.CHR, r.start_hg38, r.end_hg38)
        row.update(var_inflation=vi, P_lead_corrected=lead_corr(g, r.lead_SNP, r.P_meta), P_corrected=pc,
                   best_variant_after_correction=rs, GWS_after_correction=bool(pc < GWSP))
    else:  # AoU-only analyses: no PAU2 data, nothing to correct
        row.update(var_inflation=1.0, P_lead_corrected=r.P_meta, P_corrected=r.P_meta,
                   best_variant_after_correction=r.lead_SNP, GWS_after_correction=True)
    rows.append(row)
lc = pd.DataFrame(rows)
lc.to_csv(f"{O}/loci_corrected.tsv", sep="\t", index=False, float_format="%.6g")
for lab in ["AUD", "AUD-R"]:
    for an in AN:
        y = lc[(lc.phenotype == lab) & (lc.analysis == an)]
        lost = y[~y.GWS_after_correction]
        st = y[y.GWS_after_correction].status.value_counts().to_dict()
        summ.append(f"{lab} {an}: {int(y.GWS_after_correction.sum())} of {len(y)} loci GWS after correction {st}; "
                    f"not: " + ", ".join(f"{a} ({b}, {s}, {p:.2g})" for a, b, s, p in
                                         zip(lost.lead_SNP, lost.nearest_gene, lost.status, lost.P_corrected)))

# ---- conditionally independent variants (COJO pJ, corrected with the variant's own inflation) ----------------------
cj = []
for lab, an, f, key in [("AUD", "EUR", "results/independent/per_ancestry/AUD_AoU_PAU2_EUR.cojo.tsv", ("AUD", "EUR")),
                        ("AUD", "CROSS", "results/independent/cross/AUD_AoU_PAU2_cross_noSAS_EURref.cojo.tsv",
                         ("AUD", "CROSS"))]:
    c = pd.read_csv(f, sep="\t")
    g = G[key].set_index("RSID")
    vi = g.var_inflation.reindex(c.SNP).to_numpy()
    vi = np.where(np.isnan(vi), np.nanmedian(g.var_inflation), vi)
    c["var_inflation"] = vi
    c["pJ_corrected"] = pcorr(c.pJ, vi)
    c["p_corrected"] = pcorr(c.p, vi)
    c.insert(0, "analysis", an)
    cj.append(c)
cj = pd.concat(cj, ignore_index=True)
cj.to_csv(f"{O}/cojo_corrected.tsv", sep="\t", index=False, float_format="%.6g")
for an in ["EUR", "CROSS"]:
    y = cj[cj.analysis == an]
    summ.append(f"COJO independent variants {an}: {len(y)} uncorrected; pJ_corrected < 5e-8: {int((y.pJ_corrected < GWSP).sum())}")

# ---- EUR clump leads kept as separate loci -------------------------------------------------------------------------
sp = pd.read_csv(f"{C25}/eur/independent_loci_dropped_leads.tsv", sep="\t")
g = G[("AUD", "EUR")]
sp["P_corrected"] = [lead_corr(g, s, p) for s, p in zip(sp.lead_SNP, sp.P_meta)]
sp.to_csv(f"{O}/separate_leads_corrected.tsv", sep="\t", index=False, float_format="%.6g")

# ---- sensitivity comparison tables -------------------------------------------------------------------------------
cmp_rows = []
VER = {("AUD AoU+PAU2", "withAMR"): ("AUD", "CROSS"), ("AUD AoU+PAU2", "noAMR"): ("AUD", "CROSS3"),
       ("AUD-R AoU+PAU2", "withAMR"): ("AUDinout", "CROSS"), ("AUD-R AoU+PAU2", "noAMR"): ("AUDinout", "CROSS3"),
       ("AUD AoU+PAU2", "noSAS"): ("AUD", "CROSS"), ("AUD AoU+PAU2", "withSAS"): ("AUD", "CROSS5"),
       ("AUD-R AoU+PAU2", "noSAS"): ("AUDinout", "CROSS"), ("AUD-R AoU+PAU2", "withSAS"): ("AUDinout", "CROSS5"),
       ("PAU AoU+PAU2", "noSAS"): ("PAU", "CROSS"), ("PAU AoU+PAU2", "withSAS"): ("PAU", "CROSS5")}
for tab, f in [("withamr_vs_noamr", f"{CNS}/withamr_vs_noamr.tsv"), ("nosas_vs_5anc", f"{CNS}/nosas_vs_5anc.tsv")]:
    t = pd.read_csv(f, sep="\t")
    for _, r in t.iterrows():
        k = VER.get((r.meta, r.version))
        pc, rs = (win(G[k], r.CHR, r.start, r.end)[:2] if k else (r.lead_p, r.lead))
        cmp_rows.append({"table": tab, "meta": r.meta, "version": r.version, "CHR": r.CHR, "start": r.start, "end": r.end,
                         "lead": r.lead, "lead_p": r.lead_p, "matched": r.matched, "P_corrected": pc,
                         "best_variant_after_correction": rs, "GWS_after_correction": bool(pc < GWSP)})
for meta, f, k in [("PAU AoU+PAU2 EUR", "results/comparison/pau/PAU_EUR_loci_vs_pau2_and_aud.tsv", ("PAU", "EUR")),
                   ("PAU AoU+PAU2 cross (no SAS)", f"{CNS}/PAU_cross_loci_vs_pau2_and_aud.tsv", ("PAU", "CROSS"))]:
    t = pd.read_csv(f, sep="\t")
    for _, r in t.iterrows():
        pc, rs, _ = win(G[k], r.CHR, r.start_hg38, r.end_hg38)
        cmp_rows.append({"table": "pau_loci", "meta": meta, "version": "", "CHR": r.CHR, "start": r.start_hg38,
                         "end": r.end_hg38, "lead": r.lead_SNP, "lead_p": r.lead_p, "matched": r.get("aud_locus", ""),
                         "status": r.status, "P_corrected": pc, "best_variant_after_correction": rs,
                         "GWS_after_correction": bool(pc < GWSP)})
cm = pd.DataFrame(cmp_rows)
cm.to_csv(f"{O}/comparisons_corrected.tsv", sep="\t", index=False, float_format="%.6g")
for (tab, meta, ver), y in cm.groupby(["table", "meta", "version"]):
    summ.append(f"{tab} {meta} {ver}: {int(y.GWS_after_correction.sum())} of {len(y)} loci GWS after correction")

# ---- fine-mapping regions -------------------------------------------------------------------------------------------
fr = pd.read_csv(os.path.expanduser("work/finemapping/aou_upload/finemap_regions_hg38.tsv"), sep="\t")
aud = lc[lc.phenotype == "AUD"]
kept = {AN[a]: dict(zip(y.lead_SNP, y.GWS_after_correction)) for a, y in aud.groupby("analysis") if a in AN}
out = []
for _, r in fr.iterrows():
    leads = str(r.leads).split(",")
    src = str(r.sources).split(",")
    row = {"region_id": r.region_id, "sources": r.sources, "leads": r.leads}
    for anc in ["EUR", "AFR", "EAS", "CROSS"]:
        tag = {"EUR": "meta_EUR", "AFR": "meta_AFR", "EAS": "meta_EAS", "CROSS": "meta_cross_noSAS"}[anc]
        own = [s for s in leads if s in kept.get(anc, {})]
        row[f"in_{anc}"] = tag in src
        row[f"kept_{anc}"] = any(kept[anc][s] for s in own) if own else (np.nan if tag in src else np.nan)
    out.append(row)
frc = pd.DataFrame(out)
frc.to_csv(f"{O}/finemap_regions_corrected.tsv", sep="\t", index=False)
for anc in ["EUR", "AFR", "EAS"]:
    y = frc[frc[f"in_{anc}"]]
    summ.append(f"fine-mapping regions {anc}: {len(y)}; containing a locus GWS after correction: "
                f"{int((y[f'kept_{anc}'] == True).sum())}; lost: {list(y[y[f'kept_{anc}'] == False].region_id)}; "
                f"unmatched: {list(y[y[f'kept_{anc}'].isna()].region_id)}")

open(f"{O}/summary.txt", "w").write("\n".join(summ) + "\n")
print("\n".join(summ))
