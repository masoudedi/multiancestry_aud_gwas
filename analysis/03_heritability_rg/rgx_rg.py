#!/usr/bin/env python3
"""
Step D of the external genetic-correlation screen: LDSC rg between each AUD GWAS and every external trait that has an
LDSC input in <out>/munged/<panel>/.

AUD datasets (LDSC inputs made by ldsc_run.py, results/ldsc/panukb/munged/; N = N_eff):
  EUR: AoU_AUD_EUR (All of Us alone), META_AUD_EUR (AoU + PAU2), PAU2_AUD_EUR (PAU2 AUD), PAU2_PAU_EUR (PAU2 PAU, the
       phenotype of PAU2's own rg table, Supplementary Table 15 of Zhou et al. 2023: a check of our pipeline)
  AFR: AoU_AUD_AFR, META_AUD_AFR, PAU2_AUD_AFR (PAU2's AFR rg table used AUD AFR)
LD scores: Pan-UKB UKBB.<panel>.rsid (HapMap3), as --ref-ld and --w-ld; LDSC 1.0.1 in Docker (as ldsc_run.py).
Runs are multi-trait (--rg AUD,t1,...,tk; k = --batch) so the LD scores are read once per call. Pairs already present
in a finished log are skipped, so the script can be re-run while downloads continue.

Sensitivity (--sens1000g): the EUR traits of the PAU2 panel against PAU2 PAU and PAU2 AUD munged with PAU2's own
settings (HapMap3 w_hm3.snplist, no N filter; results/ldsc/panukb/validation/munged) and against AoU AUD EUR, with
the 1000 Genomes EUR LD scores (eur_w_ld_chr) that PAU2 used: reproduces PAU2's Supplementary Table 15 as closely as
the public files allow. Logs in <out>/logs/rg_1000G/.

Usage: python rgx_rg.py <out> [--jobs 4] [--batch 30] [--sens1000g]
Logs: <out>/logs/rg/<panel>__<AUD>__<n>.log; then rgx_summary.py parses them.
"""
import argparse
import datetime as dt
import glob
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

LD = os.path.expanduser("resources/ld_reference/panukb/UKBB.ALL.ldscore")
LD1KG = os.path.expanduser("resources/ld_reference/1000G_eur_w_ld_chr/eur_w_ld_chr")
REPO = os.getcwd()
DOCKER = ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{REPO}:/repo", "-v", f"{LD}:/ld:ro",
          "-v", f"{LD1KG}:/ld1kg:ro", "ldsc:1.0.1", "python", "ldsc.py"]
VAL = "results/ldsc/panukb/validation/munged"
SENS = {"PAU2_PAU_EUR_noNfilter": f"{VAL}/PAU2_PAU_EUR_hm3_noNfilter.sumstats.gz",
        "PAU2_AUD_EUR_noNfilter": f"{VAL}/PAU2_AUD_EUR_hm3_noNfilter.sumstats.gz",
        "AoU_AUD_EUR": "results/ldsc/panukb/munged/AoU_AUD_EUR.sumstats.gz"}
AUD_DIR = "results/ldsc/panukb/munged"
AUD = {"EUR": ["AoU_AUD_EUR", "META_AUD_EUR", "PAU2_AUD_EUR", "PAU2_PAU_EUR"],
       "AFR": ["AoU_AUD_AFR", "META_AUD_AFR", "PAU2_AUD_AFR"]}


def done_pairs(out, sub="rg"):
    """(panel, AUD, trait) already in the summary table of a finished rg log."""
    have = set()
    for f in glob.glob(f"{out}/logs/{sub}/*.log"):
        txt = open(f).read()
        if "Analysis finished" not in txt:
            continue
        panel, aud = os.path.basename(f).split("__")[:2]
        for t in re.findall(r"/munged/[A-Z]+/([^/\s]+)\.sumstats\.gz", txt.split("Summary of Genetic Correlation Results")[-1]):
            have.add((panel, aud, t))
    return have


def run(cmd, log):
    t0 = dt.datetime.now()
    p = subprocess.run(cmd, capture_output=True, text=True)
    with open(log.replace(".log", ".cmd"), "w") as fh:
        fh.write(f"start {t0:%F %T}\nend {dt.datetime.now():%F %T}\nexit {p.returncode}\n{' '.join(cmd)}\n{p.stderr[-2000:]}\n")
    return p.returncode


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--batch", type=int, default=30)
    ap.add_argument("--sens1000g", action="store_true")
    a = ap.parse_args()
    sub = "rg_1000G" if a.sens1000g else "rg"
    os.makedirs(f"{a.out}/logs/{sub}", exist_ok=True)
    have = done_pairs(a.out, sub)
    jobs = []
    with ThreadPoolExecutor(a.jobs) as pool:
        if a.sens1000g:
            import csv
            pm = [r for r in csv.DictReader(open(f"{a.out}/pau2_panel_map.tsv"), delimiter="\t")
                  if r["panel"] == "EUR" and r["dataset_id"] and os.path.exists(f"{a.out}/munged/EUR/{r['dataset_id']}.sumstats.gz")]
            traits = sorted({r["dataset_id"] for r in pm})
            for aud, path in SENS.items():
                todo = [t for t in traits if ("EUR", aud, t) not in have]
                k0 = len(glob.glob(f"{a.out}/logs/{sub}/EUR__{aud}__*.log"))
                for i in range(0, len(todo), a.batch):
                    chunk = todo[i:i + a.batch]
                    files = ",".join([f"/repo/{path}"] + [f"/repo/{a.out}/munged/EUR/{t}.sumstats.gz" for t in chunk])
                    stem = f"{a.out}/logs/{sub}/EUR__{aud}__{k0 + i // a.batch + 1:03d}"
                    cmd = DOCKER + ["--rg", files, "--ref-ld-chr", "/ld1kg/", "--w-ld-chr", "/ld1kg/", "--out", f"/repo/{stem}"]
                    jobs.append((pool.submit(run, cmd, f"{stem}.log"), stem, len(chunk)))
        for panel, auds in ({} if a.sens1000g else AUD).items():
            traits = sorted(os.path.basename(f)[:-len(".sumstats.gz")] for f in glob.glob(f"{a.out}/munged/{panel}/*.sumstats.gz"))
            ld = f"/ld/UKBB.{panel}.rsid"
            for aud in auds:
                todo = [t for t in traits if (panel, aud, t) not in have]
                k0 = len(glob.glob(f"{a.out}/logs/rg/{panel}__{aud}__*.log"))
                for i in range(0, len(todo), a.batch):
                    chunk = todo[i:i + a.batch]
                    files = ",".join([f"/repo/{AUD_DIR}/{aud}.sumstats.gz"] +
                                     [f"/repo/{a.out}/munged/{panel}/{t}.sumstats.gz" for t in chunk])
                    stem = f"{a.out}/logs/rg/{panel}__{aud}__{k0 + i // a.batch + 1:03d}"
                    cmd = DOCKER + ["--rg", files, "--ref-ld", ld, "--w-ld", ld, "--out", f"/repo/{stem}"]
                    jobs.append((pool.submit(run, cmd, f"{stem}.log"), stem, len(chunk)))
        n_fail = 0
        for j, stem, k in jobs:
            rc = j.result()
            n_fail += rc != 0
            print(f"{dt.datetime.now():%T} {os.path.basename(stem)}: {k} traits, exit {rc}", flush=True)
    print(f"{len(jobs)} LDSC calls, {n_fail} failed")


if __name__ == "__main__":
    main()
