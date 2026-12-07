#!/usr/bin/env python3
"""
Step C (non-OpenGWAS sources) of the external genetic-correlation screen: convert the summary statistics of PAU2's
comparison traits that are not in OpenGWAS (PGC figshare, GSCAN 2022 at UMN, CTG, GWAS Catalog FTP) into the std
format of ldsc_prepare.py, then munge them against the panel's Pan-UKB LD scores.

Raw files live outside the repository (resources/external_sumstats/<source>/, untrusted downloads).
DATASETS below lists every file: dataset id, LD panel, file (and member if inside a zip/tar), the PAU2 trait it
stands for, and the sample size used where the file has no per-SNP N.

Columns are found from the header with the synonym lists below (case-insensitive); the mapping used is written to
<out>/logs/external/<id>.columns.txt. Effect size: BETA/SE if present, else log(OR)/SE, else Z. The effect allele is
the first allele column (A1, EFFECT_ALLELE, Allele1, ALT for GWAS-VCF), as documented by each source; frequency is
that of the effect allele (for PGC daner files, the control frequency FRQ_U_*). N: per-SNP N (or Nca + Nco), else
the study N. rg does not depend on the scale of N (a constant factor cancels between gcov and h2).
GWAS-VCF files (PGC-PTSD freeze 3) are read with bcftools query (ID, ALT = effect allele, REF, ES, SE, AF, SS).

Usage: python rgx_external.py <out> [dataset_id ...]   (all available datasets by default; existing outputs skipped)
"""
import gzip
import io
import os
import re
import subprocess
import sys
import tarfile
import zipfile

import numpy as np
import pandas as pd

RAW = os.path.expanduser("resources/external_sumstats")
LD = os.path.expanduser("resources/ld_reference/panukb/UKBB.ALL.ldscore/UKBB.{}.rsid.l2.ldscore.gz")
PY = os.path.expanduser("python")

# id: (panel, relative path, member or None, PAU2 trait, study N, note)
DATASETS = {
    # GSCAN 2022 (Saunders et al. 2022, PMID 36477530), ancestry-stratified, 23andMe removed
    **{f"GSCAN2022_{t}_{p}": (p, "gscan/{}_stratified.zip".format(p), f"GSCAN_{t}_2022_GWAS_SUMMARY_STATS_{p}.txt.gz",
                              lab, None, "GSCAN 2022 without 23andMe")
       for p in ("EUR", "AFR")
       for t, lab in (("DrnkWk", "Drinks per week"), ("SmkInit", "Smoking initiation"), ("SmkCes", "Smoking cessation"),
                      ("AgeSmk", "Age of smoking initiation"), ("CigDay", "Cigarettes per day"))},
    # PGC (figshare)
    "PGC_AlcDep_Walters2018_EUR": ("EUR", "pgc/pgc_alcdep.aug2018_release.tar.gz", "re:eur_unrelated", "Alcohol dependence",
                                   46568, "PGC-SUD 2018, unrelated EUR"),
    "PGC_AlcDep_Walters2018_AFR": ("AFR", "pgc/pgc_alcdep.aug2018_release.tar.gz", "re:aam_unrelated", "Alcohol dependence",
                                   6280, "PGC-SUD 2018, unrelated African American (not in PAU2's AFR panel)"),
    "PGC_CUD_Johnson2020_EUR": ("EUR", "pgc/CUD_EUR_full_public_11.14.2020.gz", None, "Cannabis use disorder", 374287,
                                "PGC-SUD 2020 public release (deCODE removed)"),
    "PGC_CUD_Johnson2020_AFR": ("AFR", "pgc/CUD_AFR_full_public_11.14.2020.gz", None, "Cannabis use disorder", 30000,
                                "PGC-SUD 2020 AFR (not in PAU2's AFR panel)"),
    "PGC_OD_Polimanti2020_EUR": ("EUR", "pgc/OD_cases_vs._opioid-unexposed_controls_in_European-ancestry_cohorts.gz", None,
                                 "Opioid use disorder", 4503 + 15306,
                                 "substitute for Kember 2022 (MVP, dbGaP only): PGC-SUD 2020 opioid dependence vs unexposed controls"),
    "PGC_OD_Polimanti2020_AFR": ("AFR", "pgc/OD_cases_vs._opioid-unexposed_controls_in_African-ancestry_cohorts.gz", None,
                                 "Opioid use disorder", 5000, "substitute for Kember 2022 (MVP)"),
    "PGC_TS_Yu2019_EUR": ("EUR", "pgc/TS_Oct2018.gz", None, "Tourette syndrome", 14307, "PGC-TS 2019"),
    "PGC_OCD_2018_EUR": ("EUR", "pgc/ocd_aug2017.gz", None, "Obsessive compulsive disorder", 9725, "IOCDF-GC/OCGAS 2018"),
    "PGC_ASD_Anney2017_EUR": ("EUR", "pgc/PGC.ASD.euro.all.25Mar2015.txt.gz", None, "Autism spectrum disorder", 15954,
                              "PGC-ASD 2017 (Anney et al.)"),
    "PGC_PTSD_F3_cc_EUR": ("EUR", "pgc/eur_ptsdcasecontrol_pcs_v4_aug3_2021.vcf.gz", None, "PTSD_Case_Control", None,
                           "substitute for Stein 2021 (MVP): PGC-PTSD freeze 3 case-control (Nievergelt 2024)"),
    "PGC_PTSD_F3_EUR": ("EUR", "pgc/eur_ptsd_pcs_v4_aug3_2021.vcf.gz", None, "PTSD_totalPCL", None,
                        "substitute for Stein 2021 (MVP): PGC-PTSD freeze 3 main GWAS (case-control + symptom scales)"),
    "PGC_PTSD_F3_AFR": ("AFR", "pgc/aam_ptsd_pcs_v5_jan4_2022.vcf.gz", None, "PTSD_Case_Control", None,
                        "substitute for Stein 2021 (MVP): PGC-PTSD freeze 3, African ancestry"),
    "PGC_MDD2025_EUR": ("EUR", "pgc/pgc-mdd2025_no23andMe_eur_v3-49-24-11_formatted.tsv.gz", None,
                        "Major depression disorder", None,
                        "substitute for Levey 2021 (MVP): PGC-MDD 2025 EUR without 23andMe (Adams et al. 2025)"),
    # CTG (Posthuma lab)
    "CTG_Neuroticism_Nagel2018_EUR": ("EUR", "ctg/sumstats_neuroticism_ctg_format.txt.gz", None, "Neuroticism",
                                      390278, "Nagel et al. 2018, UKB + GPC meta-analysis without 23andMe"),
    "CTG_Insomnia_Jansen2019_EUR": ("EUR", "ctg/Insomnia_sumstats_Jansenetal.txt.gz", None, "Insomnia",
                                    386533, "Jansen et al. 2019, UK Biobank part (23andMe not public)"),
    # GWAS Catalog FTP
    "GC_AD_Jansen2019_EUR": ("EUR", "gwascatalog/AD_sumstats_Jansenetal_2019sept.txt.gz", None, "Alzheimer's disease",
                             455258, "Jansen et al. 2019, AD + AD-by-proxy"),
    "GC_RiskTol_KarlssonLinner2019_EUR": ("EUR", "gwascatalog/RISK_GWAS_MA_UKB+replication.txt", None,
                                          "General risk tolerance", 466571, "Karlsson Linnér 2019, UKB + replication (no 23andMe)"),
    "GC_SexPartners_KarlssonLinner2019_EUR": ("EUR", "gwascatalog/NUMBER_SEXUAL_PARTNERS_GWAS.txt", None,
                                              "Number of Sexual partners", 370711, "Karlsson Linnér 2019, UKB"),
    "GC_Speeding_KarlssonLinner2019_EUR": ("EUR", "gwascatalog/AUTOMOBILE_SPEEDING_PROPENSITY_GWAS.txt", None,
                                           "Automobile speeding propensity", 404291, "Karlsson Linnér 2019, UKB"),
    "GC_N02A_Wu2019_EUR": ("EUR", "gwascatalog/N02A_summary.txt", None, "NO2A medication use for Opioids", 78808,
                           "Wu et al. 2019, UK Biobank (file N02A_summary extracted from the Catalog tar, which lacks "
                           "its final padding: tail -c +1025)"),
}

SYN = {
    "SNP": ["rsid", "snp", "markername", "snpid", "variant_id", "rs_id", "rsids", "id", "snp_id"],
    "A1": ["a1", "effect_allele", "allele1", "ea", "tested_allele", "alt"],
    "A2": ["a2", "other_allele", "allele2", "nea", "oa", "non_effect_allele", "ref"],
    "BETA": ["beta", "b", "effect", "logor", "log_or", "es", "beta1"],
    "OR": ["or", "odds_ratio"],
    "SE": ["se", "stderr", "standard_error", "se_beta", "sebeta"],
    "Z": ["z", "zscore", "z_score", "zstat"],
    "FRQ": ["eaf", "frq", "freq", "freq1", "af_1000g", "effect_allele_frequency", "a1freq", "af", "freq_a1",
            "freq.allele1.hapmapceu", "eaf_a1", "eaf_ukb"],
    "N": ["n", "nsum", "totaln", "n_total", "n_analyzed", "neff", "weight", "samplesize", "sample_size", "nobs"],
}


def pick(cols, key):
    low = {c.lower(): c for c in cols}
    for s in SYN[key]:
        if s in low:
            return low[s]
    if key == "FRQ":
        u = [c for c in cols if c.upper().startswith("FRQ_U_")]
        if u:
            return u[0]
    return None


def open_raw(path, member):
    """Return a text stream for the file (or archive member) and the member name used."""
    if member is None:
        return (gzip.open(path, "rt") if open(path, "rb").read(2) == b"\x1f\x8b" else open(path)), None
    rx = re.compile(member[3:]) if member.startswith("re:") else None
    if zipfile.is_zipfile(path):
        z = zipfile.ZipFile(path)
        names = [n for n in z.namelist() if (rx.search(n) if rx else n.endswith(member))]
        names = [n for n in names if not n.endswith("/") and "readme" not in n.lower() and "__MACOSX" not in n]
        if len(names) != 1:
            sys.exit(f"ERROR: {path}: {len(names)} members match {member}: {names[:10]} of {z.namelist()[:30]}")
        raw = z.open(names[0])
    else:
        t = tarfile.open(path)
        mem = [m for m in t.getmembers() if m.isfile() and (rx.search(m.name) if rx else m.name.endswith(member))]
        mem = [m for m in mem if "readme" not in m.name.lower()]
        if len(mem) != 1:
            sys.exit(f"ERROR: {path}: {len(mem)} members match {member}: {[m.name for m in t.getmembers()][:30]}")
        raw = t.extractfile(mem[0])
        names = [mem[0].name]
    head = raw.peek(2)[:2] if hasattr(raw, "peek") else b""
    if names[0].endswith(".gz") or head == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.GzipFile(fileobj=raw)), names[0]
    return io.TextIOWrapper(raw), names[0]


def convert(did, out):
    panel, rel, member, trait, ndef, note = DATASETS[did]
    path = f"{RAW}/{rel}"
    mdir = f"{out}/munged/{panel}"
    os.makedirs(mdir, exist_ok=True)
    os.makedirs(f"{out}/logs/external", exist_ok=True)
    os.makedirs(f"{out}/tmp", exist_ok=True)
    if os.path.exists(f"{mdir}/{did}.sumstats.gz"):
        return "exists"
    if not os.path.exists(path):
        return "raw file not downloaded"
    keep = set(open(f"{out}/ref/hm3_{panel}.rsids").read().split())
    tmp = f"{out}/tmp/{did}.std.tsv.gz"
    info = [f"dataset {did}; panel {panel}; PAU2 trait: {trait}; note: {note}", f"file {path}"]
    if path.endswith(".vcf.gz"):
        cmd = f"bcftools query -f '%ID\\t%ALT\\t%REF\\t[%ES]\\t[%SE]\\t[%AF]\\t[%SS]\\n' {path}"
        fmt = subprocess.run(["bcftools", "view", "-h", path], capture_output=True, text=True).stdout
        info.append("GWAS-VCF; FORMAT lines: " + " | ".join(l for l in fmt.splitlines() if l.startswith("##FORMAT"))[:800])
        info.append("columns: SNP=ID A1=ALT A2=REF BETA=ES SE=SE FRQ=AF N=SS")
        p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True)
        d = pd.read_csv(p.stdout, sep="\t", header=None, names=["SNP", "A1", "A2", "BETA", "SE", "FRQ", "N"],
                        dtype=str, na_values=["."])
        p.wait()
        d = d[d["SNP"].isin(keep)]
    else:
        fh, used = open_raw(path, member)
        if used:
            info.append(f"archive member {used}")
        first = fh.readline()
        sep = "\t" if "\t" in first else (r"\s+" if " " in first.strip() else ",")
        cols = re.split(sep, first.strip()) if sep != "," else first.strip().split(",")
        m = {k: pick(cols, k) for k in SYN}
        if m["SNP"] is None or m["A1"] is None or m["A2"] is None:
            sys.exit(f"ERROR {did}: cannot find SNP/A1/A2 in {cols}")
        nca = next((c for c in cols if c.lower() in ("nca", "n_cases", "ncase", "n_case")), None)
        nco = next((c for c in cols if c.lower() in ("nco", "n_controls", "ncontrol", "n_control")), None)
        info.append(f"header: {cols}")
        info.append("columns used: " + ", ".join(f"{k}={v}" for k, v in m.items()) + f", Nca={nca}, Nco={nco}")
        use = sorted({c for c in list(m.values()) + [nca, nco] if c})
        parts = []
        if sep == r"\s+":
            reader = pd.read_csv(fh, delim_whitespace=True, names=cols, usecols=use, dtype=str, chunksize=1_000_000)
        else:
            reader = pd.read_csv(fh, sep=sep, names=cols, usecols=use, dtype=str, chunksize=1_000_000)
        for ch in reader:
            ch = ch[ch[m["SNP"]].isin(keep)]
            num = lambda c: pd.to_numeric(ch[c], errors="coerce") if c else pd.Series(np.nan, index=ch.index)
            if m["BETA"] and m["SE"]:
                beta, se = num(m["BETA"]), num(m["SE"])
            elif m["OR"] and m["SE"]:
                beta, se = np.log(num(m["OR"])), num(m["SE"])
            else:
                beta, se = num(m["Z"]), pd.Series(1.0, index=ch.index)
            if m["N"]:
                n = num(m["N"])
            elif nca and nco:
                n = num(nca) + num(nco)
            else:
                n = pd.Series(np.nan, index=ch.index)
            parts.append(pd.DataFrame({"SNP": ch[m["SNP"]], "A1": ch[m["A1"]].str.upper(), "A2": ch[m["A2"]].str.upper(),
                                       "BETA": beta, "SE": se, "FRQ": num(m["FRQ"]), "N": n}))
        d = pd.concat(parts, ignore_index=True)
        if not (m["BETA"] and m["SE"]) and not (m["OR"] and m["SE"]):
            info.append("effect: Z column (SE set to 1)")
    if ndef is None:
        ndef = float(pd.to_numeric(d["N"], errors="coerce").max())
    info.append(f"rows on panel HapMap3 SNPs: {len(d):,}; study N used where per-SNP N missing: {ndef}")
    d.to_csv(tmp, sep="\t", index=False, na_rep="NA", compression="gzip")
    r = subprocess.run([PY, "-I", "analysis/03_heritability_rg/ldsc_prepare.py", "--in", tmp, "--ld-scores", LD.format(panel),
                        "--out", f"{mdir}/{did}", "--n-default", str(ndef)], capture_output=True, text=True)
    os.remove(tmp)
    with open(f"{out}/logs/external/{did}.columns.txt", "w") as fh2:
        fh2.write("\n".join(info) + "\n")
    if r.returncode != 0:
        with open(f"{out}/logs/external/{did}.err", "w") as fh2:
            fh2.write(r.stdout + r.stderr)
        return "munge FAILED"
    os.replace(f"{mdir}/{did}.log", f"{out}/logs/munge/{did}.{panel}.log")
    return re.search(r"SNPs written: [0-9,]+", open(f"{out}/logs/munge/{did}.{panel}.log").read()).group(0)


def main():
    out = sys.argv[1]
    ids = sys.argv[2:] or list(DATASETS)
    os.makedirs(f"{out}/logs/munge", exist_ok=True)
    with open(f"{out}/logs/external_status.tsv", "a") as st:
        for did in ids:
            s = convert(did, out)
            print(f"{did}\t{s}", flush=True)
            st.write(f"{did}\t{DATASETS[did][0]}\t{s}\n")


if __name__ == "__main__":
    main()
