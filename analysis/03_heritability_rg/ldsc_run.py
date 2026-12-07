#!/usr/bin/env python3
"""
LDSC SNP-heritability and genetic correlation for every AUD GWAS: AoU alone (AUD, AUD-R; five ancestry groups and
pooled), the AoU + PAU2 meta-analyses, the AoU-only cross-ancestry meta-analysis, and the public PAU2 files (AUD
EUR/AFR/EAS, PAU EUR/SAS/cross-ancestry).

Software: LDSC 1.0.1 (github.com/bulik/ldsc) in Docker (docker/ldsc-1.0.1; Python 2.7).
LD scores (--ld):
  aou     AoU v9 LD scores (workbench notebook 09): standard LDSC for EUR, EAS and SAS, cov-LDSC (10 PCs) for the
          admixed AFR and AMR (--admixed-mode std for a sensitivity run)
  panukb  Pan-UKB (UKBB.<POP>.rsid.l2.ldscore.gz; HapMap3 SNPs; M_5_50); SAS -> CSA
  Cross-ancestry meta-analyses and the pooled AoU GWAS have no matching reference: they are run with EUR LD scores and
  flagged as approximate.
Inputs: ldsc_prepare.py (SNP A1 A2 Z N; N = effective sample size; munge_sumstats.py filters; LD-score SNPs only).
h2: observed scale with N = N_eff, i.e. the 50:50 case-control scale (samp-prev 0.5). Liability scale only for binary
  phenotypes in one ancestry (ldsc_summary.py); LDSC's own --samp-prev 0.5 --pop-prev K run uses the NESARC-III
  lifetime DSM-5 AUD prevalence of the matching group (Grant et al. 2015) as a check of the formula in ldsc_summary.py.
Sensitivity (step sens1000g): EUR h2 and EUR-matched rg with the 1000 Genomes EUR LD scores (eur_w_ld_chr).
rg: every pair of datasets that share an LD-score population. Different ancestries are not compared (see Popcorn).

Writes OUT/datasets.tsv (registry; IDs used in every output), OUT/munged/*.sumstats.gz, OUT/logs/{munge,h2,
h2_liability,rg}/*.log, OUT/logs/commands.tsv and OUT/logs/software.txt. Then: python ldsc_summary.py OUT
AoU case and control counts are read from $AOU_COUNTS (see load_aou_counts).
Usage (repo root): python analysis/03_heritability_rg/ldsc_run.py --ld aou --out results/ldsc/aou_ld
                   python analysis/03_heritability_rg/ldsc_run.py --ld panukb --out results/ldsc/panukb [--steps munge,h2,rg,sens1000g]
"""
import argparse
import csv
import datetime as dt
import hashlib
import os
import platform
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

PY = os.path.expanduser("python")
LD = os.path.expanduser("resources/ld_reference/panukb/UKBB.ALL.ldscore")
LD1KG = os.path.expanduser("resources/ld_reference/1000G_eur_w_ld_chr/eur_w_ld_chr")
# AoU v9 LD scores: 10,000 unrelated GWAS participants per group (all unrelated SAS), 1 cM windows, HapMap3 SNPs
# among the GWAS variants; cov-LDSC (10 PCs, 'cov1') for AFR and AMR.
AOU_LD = os.path.expanduser("resources/ld_reference/aou_v9/ldsc_ref")
LDSET = "panukb"
ADMIXED_MODE = "cov1"
REPO = os.getcwd()
DOCKER = ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{REPO}:/repo", "-v", f"{LD}:/ld:ro",
          "-v", f"{LD1KG}:/ld1kg:ro", "ldsc:1.0.1", "python", "ldsc.py"]


def ldname(pop):
    """LD-score file stem (without .rsid.l2.ldscore.gz) of an LD population in the chosen LD set."""
    if LDSET == "panukb":
        return f"UKBB.{pop}"
    return f"AoU.{pop}.{ADMIXED_MODE if pop in ('AFR', 'AMR') else 'std'}"


def ldsc(args):
    """LDSC 1.0.1 in Docker; repo paths -> /repo, LD set (Pan-UKB or AoU) -> /ld, 1000G EUR -> /ld1kg."""
    return DOCKER + [x.replace(f"{LD1KG}/", "/ld1kg/").replace(f"{LD}/", "/ld/").replace("results/", "/repo/results/")
                     if isinstance(x, str) else x for x in args]
G = "results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24"
M = "results/meta/per_ancestry/full"
P = "results/external/PAU2/full"
NESARC = {"EUR": 0.326, "AFR": 0.220, "AMR": 0.229, "EAS": 0.150, "SAS": 0.150}  # lifetime DSM-5 AUD, Grant 2015 Table 2
LDPOP = {"EUR": "EUR", "AFR": "AFR", "AMR": "AMR", "EAS": "EAS", "SAS": "CSA", "CROSS5": "EUR", "CROSS3": "EUR",
         "CROSS": "EUR", "TRANS": "EUR"}
# AoU cases and controls per phenotype and ancestry group, from the REGENIE step-2 logs. Not distributed (AoU
# dissemination policy): a TSV with columns phenotype (AUD, AUDinout), ancestry (EUR AFR AMR EAS SAS TRANS), cases,
# controls, neff (= 4 / (1/cases + 1/controls)); path in $AOU_COUNTS.
AOU_COUNTS = os.environ.get("AOU_COUNTS", "results/cohort/aou_case_control_counts.tsv")


def load_aou_counts(path=AOU_COUNTS):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ne = float(r["neff"])
            out.setdefault(r["phenotype"], {})[r["ancestry"]] = (int(r["cases"]), int(r["controls"]),
                                                                  int(ne) if ne.is_integer() else ne)
    return out


# PAU2 (Zhou et al. 2023, Table 1): cases, controls (AUD/AD), N_eff of the released file
PAU2 = {("AUD", "EUR"): (113325, 639923, 352373), ("AUD", "AFR"): (40116, 82455, 105433),
        ("AUD", "EAS"): (2254, 11297, 7087), ("PAU", "EUR"): (113325, 639923, 502272),
        ("PAU", "SAS"): (107, 389, 1556), ("PAU", "TRANS"): (165952, 762876, 646371)}
# total N_eff of the meta-analyses (sum of the input studies' N_eff, from the post-meta QC logs)
META_NEFF = {"META_AUD_EUR": 412951.6, "META_AUD_AFR": 135308.3, "META_AUD_EAS": 8143.5, "META_AUD_CROSS5": 578184.8,
             "META_AUD_CROSS3": 556403.4, "AoUMETA_AUD_CROSS": 113293.0, "META_AUDinout_EUR": 408265.7,
             "META_AUDinout_AFR": 131675.5, "META_AUDinout_EAS": 8043.2, "META_AUDinout_CROSS5": 565586.9,
             "META_AUDinout_CROSS3": 547984.4, "AoUMETA_AUDinout_CROSS": 100695.0}


def registry():
    AOU = load_aou_counts()
    rows = []
    for ph, tag in [("AUD", "AUD"), ("AUDinout", "AUD_inout")]:
        for anc in ["EUR", "AFR", "AMR", "EAS", "SAS", "TRANS"]:
            ca, co, ne = AOU[ph][anc]
            rows.append(dict(dataset_id=f"AoU_{ph}_{anc}", cohort="AoU", analysis="GWAS (REGENIE)", phenotype=ph,
                             ancestry=anc, file=f"{G}_{anc.lower()}_Ancestry_3SD_ALL_{tag}_annotated.regenie.gz",
                             n_cases=ca, n_controls=co, neff_expected=ne, contributing="AoU " + anc,
                             trait_type="binary"))
        for anc, f, contrib in [("EUR", f"{tag}_AoU_PAU2_eur_QCed_hetstd", "AoU EUR + PAU2 AUD EUR"),
                                ("AFR", f"{tag}_AoU_PAU2_afr_QCed_hetstd", "AoU AFR + PAU2 AUD AFR"),
                                ("EAS", f"{tag}_AoU_PAU2_eas_QCed_hetstd", "AoU EAS + PAU2 AUD EAS"),
                                ("CROSS5", f"{tag}_AoU_PAU2_cross_ancestry_QCed_hetstd",
                                 "AoU+PAU2 EUR, AFR, EAS metas + AoU AMR + AoU SAS"),
                                ("CROSS3", f"{tag}_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd",
                                 "AoU+PAU2 EUR, AFR, EAS metas")]:
            did = f"META_{ph}_{anc}"
            rows.append(dict(dataset_id=did, cohort="AoU + PAU2", analysis="meta (METAL SAMPLESIZE, N_eff)",
                             phenotype=ph, ancestry=anc, file=f"{M}/{f}.tsv.gz", n_cases="", n_controls="",
                             neff_expected=META_NEFF[did], contributing=contrib, trait_type="binary"))
        did = f"AoUMETA_{ph}_CROSS"
        rows.append(dict(dataset_id=did, cohort="AoU", analysis="meta (METAL STDERR, AoU 5 ancestry groups)",
                         phenotype=ph, ancestry="CROSS", file=f"{M}/{tag}_AoU_cross_ancestry_QCed.tsv.gz",
                         n_cases=sum(AOU[ph][a][0] for a in ["EUR", "AFR", "AMR", "EAS", "SAS"]),
                         n_controls=sum(AOU[ph][a][1] for a in ["EUR", "AFR", "AMR", "EAS", "SAS"]),
                         neff_expected=META_NEFF[did], contributing="AoU EUR, AFR, AMR, EAS, SAS", trait_type="binary"))
    for (ph, anc), f in [(("AUD", "EUR"), "AUD_EUR_Aug2023.txt.gz"), (("AUD", "AFR"), "AUD_AFR_Aug2023.txt.gz"),
                         (("AUD", "EAS"), "AUD_EAS_2023Aug_rsids.txt.gz"), (("PAU", "EUR"), "PAU_EUR_Aug2023.txt.gz"),
                         (("PAU", "SAS"), "PAU_SAS_Aug2023.txt.gz"), (("PAU", "TRANS"), "PAU_trans_ancestry_Aug2023.txt.gz")]:
        ca, co, ne = PAU2[(ph, anc)]
        rows.append(dict(dataset_id=f"PAU2_{ph}_{anc}", cohort="PAU2", analysis="meta (published summary statistics)",
                         phenotype=ph, ancestry=anc, file=f"{P}/{f}", n_cases=ca, n_controls=co, neff_expected=ne,
                         contributing="PAU2 cohorts (Zhou et al. 2023)",
                         trait_type="binary" if ph == "AUD" else "mixed (AUD/AD case-control + UKB AUDIT-P quantitative)"))
    for r in rows:
        anc = r["ancestry"]
        r["ld_pop"] = LDPOP[anc] if not (LDSET == "aou" and anc == "SAS") else "SAS"
        r["ld_scores"] = ldname(r["ld_pop"])
        multi = anc in ("CROSS5", "CROSS3", "CROSS", "TRANS")
        r["ld_match"] = "approximate (multi-ancestry sample, EUR LD scores)" if multi else "matched"
        r["liability_allowed"] = "yes" if (r["trait_type"] == "binary" and not multi) else "no"
        r["K_nesarc_lifetime"] = NESARC.get(anc, "") if r["liability_allowed"] == "yes" else ""
        r["n_total"] = (r["n_cases"] + r["n_controls"]) if r["n_cases"] != "" else ""
        r["case_fraction"] = round(r["n_cases"] / r["n_total"], 4) if r["n_cases"] != "" else ""
    return rows


def run(cmd, label, log_rows):
    t0 = dt.datetime.now()
    p = subprocess.run(cmd, capture_output=True, text=True)
    log_rows.append(dict(start=t0.strftime("%F %T"), end=dt.datetime.now().strftime("%F %T"), step=label,
                         exit=p.returncode, command=" ".join(cmd)))
    if p.returncode:
        sys.stderr.write(f"FAILED {label} (exit {p.returncode}): {p.stderr[-800:]}\n")
    return p.returncode


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/ldsc/panukb")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--steps", default="munge,h2,rg")
    ap.add_argument("--ld", choices=["panukb", "aou"], default="panukb", help="LD scores: Pan-UKB (default) or AoU v9")
    ap.add_argument("--admixed-mode", choices=["cov1", "std"], default="cov1", help="AoU AFR/AMR LD scores (--ld aou)")
    a = ap.parse_args()
    global LD, LDSET, ADMIXED_MODE, DOCKER
    LDSET, ADMIXED_MODE = a.ld, a.admixed_mode
    if LDSET == "aou":
        LD = AOU_LD
        DOCKER = [x.replace(os.path.expanduser("resources/ld_reference/panukb/UKBB.ALL.ldscore"), LD) for x in DOCKER]
    O = a.out
    for d in ["munged", "logs/munge", "logs/h2", "logs/h2_liability", "logs/rg", "logs/h2_1000G", "logs/rg_1000G"]:
        os.makedirs(f"{O}/{d}", exist_ok=True)
    reg = registry()
    cols = ["dataset_id", "cohort", "analysis", "phenotype", "ancestry", "trait_type", "n_cases", "n_controls", "n_total",
            "case_fraction", "neff_expected", "contributing", "ld_pop", "ld_match", "liability_allowed",
            "K_nesarc_lifetime", "ld_scores", "file"]
    with open(f"{O}/datasets.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(reg)
    with open(f"{O}/logs/software.txt", "w") as fh:
        git = lambda d: subprocess.run(["git", "-C", d, "log", "-1", "--format=%H %cd"], capture_output=True, text=True).stdout.strip()
        ver = subprocess.run([PY, "-c", "import numpy, pandas, scipy, sys; print(sys.version.split()[0], numpy.__version__, "
                              "pandas.__version__, scipy.__version__)"], capture_output=True, text=True).stdout.split()
        img = subprocess.run(["docker", "image", "inspect", "ldsc:1.0.1", "--format", "{{.Id}}"], capture_output=True,
                             text=True).stdout.strip()
        fh.write(f"date: {dt.datetime.now():%F %T}\nhost: {platform.platform()}\n"
                 f"LDSC: 1.0.1 (bulik/ldsc commit {open('docker/ldsc-1.0.1/COMMIT').read().strip()}), Docker image "
                 f"ldsc:1.0.1 {img} (python 2.7, numpy 1.16.6, scipy 1.2.3, pandas 0.20.3; docker/ldsc-1.0.1/Dockerfile)\n"
                 f"munging (ldsc_prepare.py):\n"
                 f"python {ver[0]}, numpy {ver[1]}, pandas {ver[2]}, scipy {ver[3]} ({PY})\n"
                 f"LD scores: {LD} ("
                 + ("Pan-UKB UKBB.ALL.ldscore.tar.gz" if LDSET == "panukb" else
                    f"AoU v9 (workbench notebook 09); AFR/AMR {ADMIXED_MODE}") + ")\n"
                 f"sensitivity LD scores: {LD1KG} (1000G eur_w_ld_chr, Zenodo 8182036, tar.gz md5 e2f16343c4cfaa76caa7d0c03d26b489)\n")
        for pop in sorted(set(r["ld_pop"] for r in reg)):
            f = f"{LD}/{ldname(pop)}.rsid.l2.ldscore.gz"
            fh.write(f"  {os.path.basename(f)} md5 {hashlib.md5(open(f, 'rb').read()).hexdigest()}; "
                     f"M_5_50 {open(f'{LD}/{ldname(pop)}.rsid.l2.M_5_50' if LDSET == 'aou' else f'{LD}/UKBB.{pop}.l2.M_5_50').read().strip()}\n")
    log_rows = []
    steps = a.steps.split(",")
    pool = ThreadPoolExecutor(a.jobs)

    if "munge" in steps:
        jobs = []
        for r in reg:
            out = f"{O}/munged/{r['dataset_id']}"
            if os.path.exists(f"{out}.sumstats.gz") and os.path.exists(f"{O}/logs/munge/{r['dataset_id']}.log"):
                continue
            if not os.path.exists(r["file"]):
                sys.stderr.write(f"MISSING input {r['file']} ({r['dataset_id']})\n")
                continue
            cmd = [PY, "-I", "analysis/03_heritability_rg/ldsc_prepare.py", "--in", r["file"], "--out", out,
                   "--ld-scores", f"{LD}/{ldname(r['ld_pop'])}.rsid.l2.ldscore.gz"]
            jobs.append(pool.submit(lambda c=cmd, d=r["dataset_id"]: (run(c, f"munge {d}", log_rows),
                                                                      os.replace(f"{O}/munged/{d}.log", f"{O}/logs/munge/{d}.log")
                                                                      if os.path.exists(f"{O}/munged/{d}.log") else None)))
        [j.result() for j in jobs]
        print(f"{dt.datetime.now():%T} munge done", flush=True)

    have = [r for r in reg if os.path.exists(f"{O}/munged/{r['dataset_id']}.sumstats.gz")]
    if "h2" in steps:
        jobs = []
        for r in have:
            d, ld = r["dataset_id"], f"{LD}/{ldname(r['ld_pop'])}.rsid"
            base = ["--h2", f"{O}/munged/{d}.sumstats.gz", "--ref-ld", ld, "--w-ld", ld]
            jobs.append(pool.submit(run, ldsc(base + ["--out", f"{O}/logs/h2/{d}"]), f"h2 {d}", log_rows))
            if r["K_nesarc_lifetime"] != "":
                jobs.append(pool.submit(run, ldsc(base + ["--samp-prev", "0.5", "--pop-prev", str(r["K_nesarc_lifetime"]),
                                                          "--out", f"{O}/logs/h2_liability/{d}"]), f"h2 liability {d}", log_rows))
        [j.result() for j in jobs]
        print(f"{dt.datetime.now():%T} h2 done", flush=True)

    if "rg" in steps:
        jobs = []
        for pop in sorted(set(r["ld_pop"] for r in have)):
            ids = [r["dataset_id"] for r in have if r["ld_pop"] == pop]
            ld = f"{LD}/{ldname(pop)}.rsid"
            for i in range(len(ids) - 1):
                files = ",".join(f"{O}/munged/{x}.sumstats.gz" for x in ids[i:])
                jobs.append(pool.submit(run, ldsc(["--rg", files, "--ref-ld", ld, "--w-ld", ld,
                                                   "--out", f"{O}/logs/rg/{pop}__{ids[i]}"]),
                                        f"rg {pop} {ids[i]} vs {len(ids) - i - 1}", log_rows))
        [j.result() for j in jobs]
        print(f"{dt.datetime.now():%T} rg done", flush=True)

    if "sens1000g" in steps:  # EUR only: h2 of every dataset scored with EUR LD; rg among the EUR-matched datasets
        jobs = []
        eur = [r for r in have if r["ld_pop"] == "EUR"]
        for r in eur:
            d = r["dataset_id"]
            jobs.append(pool.submit(run, ldsc(["--h2", f"{O}/munged/{d}.sumstats.gz", "--ref-ld-chr", f"{LD1KG}/",
                                               "--w-ld-chr", f"{LD1KG}/", "--out", f"{O}/logs/h2_1000G/{d}"]),
                                    f"h2 1000G {d}", log_rows))
        ids = [r["dataset_id"] for r in eur if r["ld_match"] == "matched"]
        for i in range(len(ids) - 1):
            files = ",".join(f"{O}/munged/{x}.sumstats.gz" for x in ids[i:])
            jobs.append(pool.submit(run, ldsc(["--rg", files, "--ref-ld-chr", f"{LD1KG}/", "--w-ld-chr", f"{LD1KG}/",
                                               "--out", f"{O}/logs/rg_1000G/EUR1000G__{ids[i]}"]),
                                    f"rg 1000G {ids[i]}", log_rows))
        [j.result() for j in jobs]
        print(f"{dt.datetime.now():%T} 1000G sensitivity done", flush=True)

    new = not os.path.exists(f"{O}/logs/commands.tsv")
    with open(f"{O}/logs/commands.tsv", "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["start", "end", "step", "exit", "command"], delimiter="\t", lineterminator="\n")
        if new:
            w.writeheader()
        w.writerows(sorted(log_rows, key=lambda x: x["start"]))
    nfail = sum(1 for x in log_rows if x["exit"])
    print(f"{len(log_rows)} commands, {nfail} failed (see {O}/logs/commands.tsv)")


if __name__ == "__main__":
    main()
