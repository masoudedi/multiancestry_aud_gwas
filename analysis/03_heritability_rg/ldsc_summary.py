#!/usr/bin/env python3
"""
Tables from the LDSC run of ldsc_run.py (registry OUT/datasets.tsv; logs OUT/logs/{munge,h2,h2_liability,rg}):
  OUT/ldsc_inputs.tsv  per dataset: rows read, SNPs removed by each filter, SNPs written, median / max N used and the ratio
                       to the expected N_eff (registry: AoU REGENIE logs, PAU2 Table 1, METAL totals)
  OUT/ldsc_h2.tsv      per dataset: observed-scale h2 (N = N_eff, so the 50:50 case-control scale), SE, Z, P, intercept,
                       ratio, mean chi2, lambda_GC, lambda_1000 (AoU single cohorts), SNPs; liability-scale h2 where
                       allowed (below); status
  OUT/ldsc_rg.tsv      per pair: rg, SE, Z, P, both h2 (from the rg run), gcov, cross-trait intercept, SNPs, expected
                       sample overlap, status
Liability scale (Lee et al. 2011; Grotzinger et al. 2023 for meta-analyses: N = sum of cohort N_eff, P = 0.5):
  h2_liab = h2_obs * K^2 (1 - K)^2 / (P (1 - P) phi(t)^2), t = Phi^-1(1 - K), P = 0.5; the SE scales the same way.
  K: (a) NESARC-III lifetime DSM-5 AUD prevalence of the matching US group (Grant et al. 2015 JAMA Psychiatry 72:757,
  Table 2: White 0.326, Black 0.220, Hispanic 0.229, Asian/Pacific Islander 0.150; the values PAU2 used for EUR/AFR/LA),
  computed by LDSC itself (--samp-prev 0.5 --pop-prev K) and compared with the formula; (b) sensitivity K = 0.10, 0.20,
  0.30 and K = 0.103.
  Only for binary phenotypes in one ancestry with a valid h2 (not PAU: AUD/AD case-control + AUDIT-P quantitative; not
  the cross-ancestry or pooled datasets).
h2 status: "not estimable (N_eff < 5,000)" for AoU EAS/SAS and PAU2 PAU SAS (estimates computed, not to be interpreted);
  "approximate (multi-ancestry sample, EUR LD scores): do not interpret as h2" for the cross-ancestry metas, the pooled AoU
  GWAS and PAU2 PAU cross-ancestry; otherwise "valid" (with "h2 Z < 2" noted). AFR/AMR datasets carry an ld_caveat
  (admixed samples; Pan-UKB LD scores approximate).
rg status: "not interpretable" if rg is missing, either dataset is not estimable, or either h2 Z (from the rg run) < 2;
  "caution (h2 Z 2-4)" if the smaller h2 Z is below 4 (LDSC recommendation); "approximate (multi-ancestry LD)" if either
  dataset is cross-ancestry/pooled; otherwise "valid". |rg| > 1 is noted (sampling error).
Usage: python analysis/03_heritability_rg/ldsc_summary.py results/ldsc/panukb
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm

d = sys.argv[1]
KS = [0.10, 0.20, 0.30, 0.103]
MIN_NEFF = 5000
reg = pd.read_csv(f"{d}/datasets.tsv", sep="\t").set_index("dataset_id")
multi = reg.ld_match.str.startswith("approximate")


def grab(t, rx, cast=float):
    m = re.search(rx, t)
    return None if not m else (cast(m.group(1).replace(",", "")) if m.lastindex == 1 else
                               tuple(cast(x.replace(",", "")) for x in m.groups()))


def liab(h2, k, p=0.5):
    z = norm.pdf(norm.isf(k))
    return h2 * k ** 2 * (1 - k) ** 2 / (p * (1 - p) * z ** 2)


# ---- inputs
rows = []
for did, r in reg.iterrows():
    f = f"{d}/logs/munge/{did}.log"
    if not os.path.exists(f):
        rows.append(dict(dataset_id=did, munge="MISSING"))
        continue
    t = open(f).read()
    x = dict(dataset_id=did, input=grab(t, r"Input: (\S+)", str), rows=grab(t, r"rows: ([\d,]+)", int))
    for lab, rx in [("rm_missing", r"missing or non-finite[^:]*: ([\d,]+)"), ("rm_no_rsid", r"no rsID: ([\d,]+)"),
                    ("rm_info", r"INFO < [\d.]+: ([\d,]+)"), ("rm_maf", r"MAF < [\d.]+: ([\d,]+)"),
                    ("rm_not_snv", r"not a SNV: ([\d,]+)"), ("rm_ambiguous", r"strand-ambiguous[^:]*: ([\d,]+)"),
                    ("rm_not_in_ldscores", r"not in the LD scores: ([\d,]+)"),
                    ("rm_allele_mismatch", r"alleles differ from the LD-score reference[^:]*: ([\d,]+)"),
                    ("rm_dup", r"duplicated rsID[^:]*: ([\d,]+)"),
                    ("rm_low_n", r"N < 90th percentile / 1.5 = [\d,.]+: ([\d,]+)")]:
        x[lab] = grab(t, rx, int)
    x["n_min_threshold"] = grab(t, r"N < 90th percentile / 1.5 = ([\d,.]+):")
    x["snps_written"] = grab(t, r"SNPs written: ([\d,]+)", int)
    x["n_median"] = grab(t, r"N median ([\d,.]+)")
    x["n_max"] = grab(t, r"max ([\d,.]+);")
    x["neff_expected"] = r.neff_expected
    x["n_median_over_expected"] = round(x["n_median"] / r.neff_expected, 4) if x["n_median"] else None
    x["n_max_over_expected"] = round(x["n_max"] / r.neff_expected, 4) if x["n_max"] else None
    x["mean_chi2_munged"] = grab(t, r"mean chi2 ([\d.]+)")
    x["lambda_gc_munged"] = grab(t, r"lambda_GC ([\d.]+)")
    rows.append(x)
inp = pd.DataFrame(rows)
inp.insert(1, "ld_pop", inp.dataset_id.map(reg.ld_pop))
inp.to_csv(f"{d}/ldsc_inputs.tsv", sep="\t", index=False)

# ---- h2
rows = []
for did, r in reg.iterrows():
    f = f"{d}/logs/h2/{did}.log"
    x = dict(dataset_id=did, cohort=r.cohort, phenotype=r.phenotype, ancestry=r.ancestry, analysis=r.analysis,
             trait_type=r.trait_type, ld_pop=r.ld_pop, ld_match=r.ld_match, n_cases=r.n_cases, n_controls=r.n_controls,
             case_fraction=r.case_fraction, neff_expected=r.neff_expected)
    if not os.path.exists(f) or "Total Observed scale h2" not in open(f).read():
        x["h2_status"] = "FAILED (no estimate in log)"
        rows.append(x)
        continue
    t = open(f).read()
    x["snps_used"] = grab(t, r"After merging with regression SNP LD, ([\d,]+) SNPs remain", int)
    x["snps_chi2_filter_removed"] = grab(t, r"Removed ([\d,]+) SNPs with chi\^2 >", int)
    x["h2_obs"], x["h2_obs_se"] = grab(t, r"Total Observed scale h2: ([-\d.e]+) \(([\d.e-]+)\)")
    x["h2_z"] = x["h2_obs"] / x["h2_obs_se"]
    x["h2_p"] = 2 * norm.sf(abs(x["h2_z"]))
    x["intercept"], x["intercept_se"] = grab(t, r"Intercept: ([-\d.e]+) \(([\d.e-]+)\)")
    ra = grab(t, r"Ratio: ([-\d.e]+) \(([\d.e-]+)\)")
    x["ratio"], x["ratio_se"] = ra if ra else (None, None)
    x["ratio_note"] = "" if ra else (grab(t, r"(Ratio[^\n]*)", str) or "")
    x["mean_chi2"] = grab(t, r"Mean Chi\^2: ([\d.]+)")
    x["lambda_gc"] = grab(t, r"Lambda GC: ([\d.]+)")
    if r.cohort == "AoU" and pd.notna(r.n_cases) and r.analysis.startswith("GWAS"):
        x["lambda_1000"] = 1 + (x["lambda_gc"] - 1) * (1 / r.n_cases + 1 / r.n_controls) / (2 / 1000)
    small = r.neff_expected < MIN_NEFF
    if small:
        x["h2_status"] = f"not estimable (N_eff {r.neff_expected:,.0f} < {MIN_NEFF:,}): do not interpret"
    elif multi[did]:
        x["h2_status"] = "approximate (multi-ancestry sample, EUR LD scores): do not interpret as h2"
    else:
        x["h2_status"] = "valid" + ("; h2 Z < 2 (not distinguishable from 0)" if x["h2_z"] < 2 else "")
    aou_ld = str(getattr(r, "ld_scores", "")).startswith("AoU.")
    if r.ancestry in ("AFR", "AMR") and aou_ld:
        x["ld_caveat"] = (f"AoU in-sample LD scores ({r.ld_scores}); in-sample for AoU, approximate for PAU2 AFR (MVP-dominated)"
                          if "PAU2" in did or "META" in did else f"AoU in-sample LD scores ({r.ld_scores})")
    elif r.ancestry in ("AFR", "AMR"):
        x["ld_caveat"] = ("admixed sample (AoU AFR/AMR, MVP-dominated PAU2 AFR): Pan-UKB AFR/AMR LD scores only approximate its LD; "
                          "in-sample LD (cov-LDSC) would be preferred; a high ratio means the intercept absorbs much of the inflation")
    elif r.ancestry == "SAS":
        x["ld_caveat"] = "AoU SAS LD scores (4,093 participants)" if aou_ld else "Pan-UKB CSA LD scores used for AoU SAS"
    lib_ok = r.liability_allowed == "yes" and x["h2_status"].startswith("valid")
    x["liability_reported"] = "yes" if lib_ok else ("no: " + ("PAU is not a binary trait" if r.phenotype == "PAU"
                                                              else "multi-ancestry" if multi[did]
                                                              else "N_eff too small" if small else "h2 not valid"))
    if lib_ok:
        k = r.K_nesarc_lifetime
        x["K_nesarc"] = k
        x["h2_liab_Knesarc"], x["h2_liab_Knesarc_se"] = liab(x["h2_obs"], k), liab(x["h2_obs_se"], k)
        fl = f"{d}/logs/h2_liability/{did}.log"
        if os.path.exists(fl):
            lv = grab(open(fl).read(), r"Total Liability scale h2: ([-\d.e]+) \(([\d.e-]+)\)")
            if lv:
                x["h2_liab_Knesarc_ldsc"], x["h2_liab_Knesarc_ldsc_se"] = lv
                x["liab_formula_vs_ldsc_absdiff"] = abs(lv[0] - x["h2_liab_Knesarc"])
        for k in KS:
            x[f"h2_liab_K{k:g}"], x[f"h2_liab_K{k:g}_se"] = liab(x["h2_obs"], k), liab(x["h2_obs_se"], k)
    rows.append(x)
h2t = pd.DataFrame(rows)
h2t.to_csv(f"{d}/ldsc_h2.tsv", sep="\t", index=False, float_format="%.6g")
h2z = h2t.set_index("dataset_id")["h2_status"]


# ---- rg
def cohorts(did):
    """Contributing samples, for expected overlap."""
    r = reg.loc[did]
    ph = "AUD" if r.phenotype in ("AUD", "AUDinout") else "PAU"
    aou = set()
    if r.cohort in ("AoU", "AoU + PAU2"):
        if r.ancestry in ("TRANS", "CROSS", "CROSS5"):
            aou = {"EUR", "AFR", "AMR", "EAS", "SAS"}
        elif r.ancestry == "CROSS3":
            aou = {"EUR", "AFR", "EAS"}
        else:
            aou = {r.ancestry}
    pau2 = set()
    if r.cohort in ("PAU2", "AoU + PAU2"):
        pau2 = ({"EUR", "AFR", "EAS"} if r.ancestry.startswith("CROSS") else
                {"EUR", "AFR", "LA", "EAS", "SAS"} if r.ancestry == "TRANS" else {r.ancestry})
    return {f"AoU_{a}" for a in aou}, {f"PAU2_{a}" for a in pau2}


def overlap(a, b):
    a1, a2 = cohorts(a)
    b1, b2 = cohorts(b)
    s = []
    if a1 & b1:
        same = reg.loc[a, "phenotype"] == reg.loc[b, "phenotype"]
        s.append("AoU participants shared" + ("" if same else " (AUD_inout cases/controls are a subset of AUD's)"))
    if a2 & b2:
        s.append("PAU2 cohorts shared" + ("" if reg.loc[a, "phenotype"] == reg.loc[b, "phenotype"] else
                                          " (PAU contains the AUD cohorts)"))
    return "; ".join(s) if s else "none expected"


rows = []
for f in sorted(glob.glob(f"{d}/logs/rg/*.log")):
    t = open(f).read()
    blocks = t.split("Computing rg for phenotype")[1:]
    m = re.search(r"Summary of Genetic Correlation Results\n(.+)\n((?:.+\n)+?)\n", t)
    summ = {}
    if m:
        hdr = m.group(1).split()
        for ln in m.group(2).strip().split("\n"):
            v = dict(zip(hdr, ln.split()))
            summ[os.path.basename(v["p2"]).replace(".sumstats.gz", "")] = v
    p1 = os.path.basename(re.search(r"--rg (\S+)", t).group(1).split(",")[0]).replace(".sumstats.gz", "")
    m1 = re.search(r"Heritability of phenotype 1\n-+\nTotal Observed scale h2: ([-\d.e]+) \(([\d.e-]+)\)"
                   r"(?:\n.*?)*?\nIntercept: ([-\d.e]+) \(", t)
    h1 = tuple(map(float, m1.groups())) if m1 else None
    for blk in blocks:
        p2 = os.path.basename(re.search(r"/(\S+?)\.sumstats\.gz", blk.split("\n")[0] + blk).group(1)) if "sumstats" in blk else None
        mm = re.search(r"Reading summary statistics from (\S+)", blk)
        if mm:
            p2 = os.path.basename(mm.group(1)).replace(".sumstats.gz", "")
        x = dict(trait1=p1, trait2=p2, rg_log=os.path.relpath(f, d))
        x["snps"] = grab(blk, r"([\d,]+) SNPs with valid alleles", int)
        # trait 1's h2 is printed once, in the first block (LDSC computes it once per multi-trait run)
        if h1:
            x["h2_trait1"], x["h2_trait1_se"], x["h2_int_trait1"] = h1
        g = grab(blk, r"Genetic Covariance\n-+\nTotal Observed scale gencov: ([-\d.e]+) \(([\d.e-]+)\)")
        if g:
            x["gcov"], x["gcov_se"] = g
        s = summ.get(p2, {})
        num = lambda k: float(s[k]) if s.get(k, "NA") not in ("NA", "nan") else np.nan
        if s:  # trait 2's h2, its intercept and the cross-trait intercept from LDSC's summary table
            x["h2_trait2"], x["h2_trait2_se"], x["h2_int_trait2"] = num("h2_obs"), num("h2_obs_se"), num("h2_int")
            x["gcov_int"], x["gcov_int_se"] = num("gcov_int"), num("gcov_int_se")
        for k in ["rg", "se", "z", "p"]:
            try:
                x[k if k == "rg" else f"rg_{k}"] = float(s.get(k, "nan"))
            except ValueError:
                x[k if k == "rg" else f"rg_{k}"] = np.nan
        if "ERROR" in blk or "nan" in str(s.get("rg", "")).lower() and not s:
            x["note"] = "error in log"
        rows.append(x)
rgt = pd.DataFrame(rows)
if len(rgt):
    for side in ("1", "2"):
        rgt[f"cohort{side}"] = rgt[f"trait{side}"].map(reg.cohort)
        rgt[f"phenotype{side}"] = rgt[f"trait{side}"].map(reg.phenotype)
        rgt[f"ancestry{side}"] = rgt[f"trait{side}"].map(reg.ancestry)
        rgt[f"neff{side}"] = rgt[f"trait{side}"].map(reg.neff_expected)
        rgt[f"h2_z_trait{side}"] = rgt[f"h2_trait{side}"] / rgt[f"h2_trait{side}_se"]
    rgt["ld_pop"] = rgt.trait1.map(reg.ld_pop)
    rgt["expected_sample_overlap"] = [overlap(a, b) for a, b in zip(rgt.trait1, rgt.trait2)]

    def status(r):
        bad = [x for x in (r.trait1, r.trait2) if str(h2z.get(x, "")).startswith("not estimable")]
        zmin = np.nanmin([r.h2_z_trait1, r.h2_z_trait2]) if pd.notna(r.h2_z_trait1) and pd.notna(r.h2_z_trait2) else np.nan
        if pd.isna(r.rg) or bad or not (zmin >= 2):
            why = ("rg missing" if pd.isna(r.rg) else f"N_eff too small ({', '.join(bad)})" if bad else f"h2 Z {zmin:.1f} < 2")
            return f"not interpretable ({why})"
        notes = []
        if multi[r.trait1] or multi[r.trait2]:
            notes.append("approximate (multi-ancestry LD)")
        if zmin < 4:
            notes.append(f"caution (smaller h2 Z {zmin:.1f} < 4)")
        if abs(r.rg) > 1:
            notes.append("|rg| > 1 (sampling error)")
        return "; ".join(notes) if notes else "valid"
    rgt["rg_status"] = rgt.apply(status, axis=1)
    cols = ["trait1", "trait2", "cohort1", "phenotype1", "ancestry1", "neff1", "cohort2", "phenotype2", "ancestry2", "neff2",
            "ld_pop", "snps", "rg", "rg_se", "rg_z", "rg_p", "h2_trait1", "h2_trait1_se", "h2_z_trait1", "h2_trait2",
            "h2_trait2_se", "h2_z_trait2", "gcov", "gcov_se", "gcov_int", "gcov_int_se", "h2_int_trait1", "h2_int_trait2",
            "expected_sample_overlap", "rg_status", "rg_log"]
    rgt = rgt[[c for c in cols if c in rgt] + [c for c in rgt if c not in cols]]
rgt.to_csv(f"{d}/ldsc_rg.tsv", sep="\t", index=False, float_format="%.6g")

# ---- sensitivity: 1000G EUR LD scores (eur_w_ld_chr) and the PAU2 reproduction check
rows = []
for f in sorted(glob.glob(f"{d}/logs/h2_1000G/*.log")):
    did, t = os.path.basename(f)[:-4], open(f).read()
    h = grab(t, r"Total Observed scale h2: ([-\d.e]+) \(([\d.e-]+)\)")
    main = h2t.set_index("dataset_id")
    rows.append(dict(dataset_id=did, ld_scores="1000G EUR eur_w_ld_chr (HapMap3, M_5_50 1,247,656)",
                     snps_used=grab(t, r"After merging with regression SNP LD, ([\d,]+) SNPs remain", int),
                     h2_obs=h[0] if h else None, h2_obs_se=h[1] if h else None,
                     intercept=(grab(t, r"Intercept: ([-\d.e]+) \(") if h else None),
                     h2_obs_panukb=main.h2_obs.get(did), h2_obs_se_panukb=main.h2_obs_se.get(did),
                     h2_status_main=main.h2_status.get(did)))
if rows:
    s1 = pd.DataFrame(rows)
    s1["ratio_1000G_over_panukb"] = s1.h2_obs / s1.h2_obs_panukb
    s1.to_csv(f"{d}/ldsc_h2_sensitivity_1000G_EUR.tsv", sep="\t", index=False, float_format="%.6g")
rows = []
for f in sorted(glob.glob(f"{d}/logs/rg_1000G/*.log")):
    t = open(f).read()
    m = re.search(r"Summary of Genetic Correlation Results\n(.+)\n((?:.+\n)+?)\n", t)
    if not m:
        continue
    hdr = m.group(1).split()
    for ln in m.group(2).strip().split("\n"):
        v = dict(zip(hdr, ln.split()))
        a_, b_ = [os.path.basename(v[k]).replace(".sumstats.gz", "") for k in ("p1", "p2")]
        rows.append(dict(trait1=a_, trait2=b_, rg_1000G=float(v["rg"]), rg_se_1000G=float(v["se"]),
                         rg_p_1000G=float(v["p"]), gcov_int_1000G=float(v["gcov_int"])))
if rows and len(rgt):
    s2 = pd.DataFrame(rows).merge(rgt[["trait1", "trait2", "rg", "rg_se", "rg_status"]], on=["trait1", "trait2"], how="left")
    s2.to_csv(f"{d}/ldsc_rg_sensitivity_1000G_EUR.tsv", sep="\t", index=False, float_format="%.6g")
rows = []
for f in sorted(glob.glob(f"{d}/validation/logs/*.log")):
    t = open(f).read()
    h = grab(t, r"Total Observed scale h2: ([-\d.e]+) \(([\d.e-]+)\)")
    n = os.path.basename(f)[:-4]
    rows.append(dict(run=n, snps_used=grab(t, r"After merging with regression SNP LD, ([\d,]+) SNPs remain", int),
                     h2_obs=h[0], h2_obs_se=h[1], intercept=grab(t, r"Intercept: ([-\d.e]+) \("),
                     published_h2_obs="0.0853 (0.0034)" if n.startswith("PAU2_AUD_EUR") else "0.066 (0.0025)",
                     published_source="Zhou et al. 2023 Nat Med"))
if rows:
    pd.DataFrame(rows).to_csv(f"{d}/ldsc_validation_vs_pau2.tsv", sep="\t", index=False, float_format="%.6g")

pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200)
print(inp[["dataset_id", "rows", "snps_written", "rm_low_n", "n_median", "neff_expected", "n_median_over_expected"]].to_string(index=False))
print(h2t[["dataset_id", "snps_used", "mean_chi2", "lambda_gc", "intercept", "ratio", "h2_obs", "h2_obs_se", "h2_z",
           "h2_liab_Knesarc", "h2_liab_Knesarc_ldsc", "h2_status"]].to_string(index=False))
if len(rgt):
    print(rgt[["trait1", "trait2", "snps", "rg", "rg_se", "rg_p", "gcov_int", "rg_status"]].to_string(index=False))
