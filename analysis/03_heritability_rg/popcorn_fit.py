#!/usr/bin/env python3
"""
Cross-ancestry genetic correlation of AUD with Popcorn (Brown et al. 2016 AJHG 99:76; github.com/brielin/Popcorn,
Python 3 port, commit 20a29e8; numpy 1.23.5, pandas 2.1.4).
Scores: popcorn_scores.sh (1000G hg38, MAF >= 5 % in both populations, MHC excluded, 1 Mb windows).
Summary statistics: the LDSC inputs (results/ldsc/panukb/munged/<dataset_id>.sumstats.gz: HapMap3
SNPs, SNP A1 A2 Z N with N = N_eff, alleles checked); dataset IDs as in results/ldsc/panukb/datasets.tsv.
Fit: regression estimator (Popcorn's default), --maf 0.05, block jackknife SE; genetic-effect correlation (pge, with
--gen_effect scores) and genetic-impact correlation (pgi). Popcorn's P is for pg < 1; P for pg != 0 is added here.
Heritabilities are Popcorn's observed-scale estimates on the 50:50 scale (N = N_eff); not used beyond the status.
Status (as for LDSC rg): not interpretable if either h2 Z < 2 or pg missing; caution if the smaller h2 Z < 4; AFR/AMR
datasets are admixed and 1000G AFR/AMR only approximate their LD (as in PAU2's Popcorn analysis).
Outputs (--out): popcorn_rg.tsv (one row per pair x pg type), logs/<pair>_<type>.{txt,log}, popcorn_commands.tsv.
Usage (repo root): python analysis/03_heritability_rg/popcorn_fit.py --out results/popcorn [--jobs 4] [--munged DIR]
--munged: folder of <dataset_id>.sumstats.gz to use instead of the LDSC inputs (inputs made with ldsc_prepare.py
--no-nmin, as in the reported analysis: the per-variant N of the public PAU2 files varies too much for the
LDSC N filter).
"""
import argparse
import datetime as dt
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import norm

PC = os.path.expanduser("popcorn")
SC = os.path.expanduser("resources/ld_reference/popcorn_scores")
MU = "results/ldsc/panukb/munged"
POP = {"EUR": "EUR", "AFR": "AFR", "AMR": "AMR", "EAS": "EAS"}
PAIRS = [  # (dataset in pop 1, dataset in pop 2); score file <pop1>_<pop2>
    # EUR - AFR
    ("AoU_AUD_EUR", "AoU_AUD_AFR"), ("AoU_AUDinout_EUR", "AoU_AUDinout_AFR"),
    ("META_AUD_EUR", "META_AUD_AFR"), ("META_AUDinout_EUR", "META_AUDinout_AFR"),
    ("PAU2_AUD_EUR", "PAU2_AUD_AFR"), ("PAU2_PAU_EUR", "PAU2_AUD_AFR"),
    ("AoU_AUD_EUR", "PAU2_AUD_AFR"), ("PAU2_AUD_EUR", "AoU_AUD_AFR"),
    # EUR - AMR
    ("AoU_AUD_EUR", "AoU_AUD_AMR"), ("AoU_AUDinout_EUR", "AoU_AUDinout_AMR"),
    ("META_AUD_EUR", "AoU_AUD_AMR"), ("META_AUDinout_EUR", "AoU_AUDinout_AMR"), ("PAU2_AUD_EUR", "AoU_AUD_AMR"),
    # AFR - AMR
    ("AoU_AUD_AFR", "AoU_AUD_AMR"), ("AoU_AUDinout_AFR", "AoU_AUDinout_AMR"),
    ("META_AUD_AFR", "AoU_AUD_AMR"), ("META_AUDinout_AFR", "AoU_AUDinout_AMR"), ("PAU2_AUD_AFR", "AoU_AUD_AMR"),
    # EUR - EAS
    ("META_AUD_EUR", "META_AUD_EAS"), ("META_AUDinout_EUR", "META_AUDinout_EAS"),
    ("PAU2_AUD_EUR", "PAU2_AUD_EAS"), ("AoU_AUD_EUR", "PAU2_AUD_EAS"),
]


def anc(d):
    return d.rsplit("_", 1)[1]


def run(a, b, t, O, MU):
    p1, p2 = anc(a), anc(b)
    cfile = f"{SC}/{p1}_{p2}_{t}.cscore"
    out = f"{O}/logs/{a}__{b}__{t}"
    cmd = [PC, "fit", "-v", "1", "--maf", "0.05", "--cfile", cfile, "--sfile1", f"{MU}/{a}.sumstats.gz",
           "--sfile2", f"{MU}/{b}.sumstats.gz"] + (["--gen_effect"] if t == "ge" else []) + [f"{out}.txt"]
    t0 = dt.datetime.now()
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2", VECLIB_MAXIMUM_THREADS="2")
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    open(f"{out}.log", "w").write(re.sub(r"(SNP: \d+, [\d.]+)+", "", p.stdout) + p.stderr)
    return dict(start=t0.strftime("%F %T"), end=dt.datetime.now().strftime("%F %T"), pair=f"{a} {b} {t}",
                exit=p.returncode, command=" ".join(cmd))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--munged", default=MU, help=f"summary-statistics folder (default {MU})")
    a = ap.parse_args()
    O = a.out
    os.makedirs(f"{O}/logs", exist_ok=True)
    reg = pd.read_csv("results/ldsc/panukb/datasets.tsv", sep="\t").set_index("dataset_id")
    with ThreadPoolExecutor(a.jobs) as ex:
        cmds = list(ex.map(lambda x: run(*x, O, a.munged), [(p, q, t) for p, q in PAIRS for t in ("ge", "gi")]))
    pd.DataFrame(cmds).to_csv(f"{O}/popcorn_commands.tsv", sep="\t", index=False)
    rows = []
    for p, q in PAIRS:
        for t in ("ge", "gi"):
            f = f"{O}/logs/{p}__{q}__{t}"
            r = dict(trait1=p, trait2=q, pop1=anc(p), pop2=anc(q), type="pge (genetic effect)" if t == "ge" else "pgi (genetic impact)",
                     cohort1=reg.cohort.get(p), cohort2=reg.cohort.get(q), phenotype1=reg.phenotype.get(p), phenotype2=reg.phenotype.get(q),
                     neff1=reg.neff_expected.get(p), neff2=reg.neff_expected.get(q))
            lg = open(f"{f}.log").read() if os.path.exists(f"{f}.log") else ""
            m = re.search(r"(\d+) SNPs remaining after filtering", lg)
            r["snps"] = int(m.group(1)) if m else np.nan
            if os.path.exists(f"{f}.txt"):
                t_ = pd.read_csv(f"{f}.txt", sep="\t", index_col=0)
                for k, lab in [("h1^2", "h2_1"), ("h2^2", "h2_2")]:
                    r[lab], r[f"{lab}_se"] = t_.loc[k, "Val (obs)"], t_.loc[k, "SE"]
                pg = [i for i in t_.index if i.startswith("pg")][0]
                r["rho"], r["rho_se"] = t_.loc[pg, "Val (obs)"], t_.loc[pg, "SE"]
                r["P_rho_lt_1"] = t_.loc[pg, "P (Z)"]
                r["P_rho_ne_0"] = 2 * norm.sf(abs(r["rho"] / r["rho_se"]))
                z1, z2 = r["h2_1"] / r["h2_1_se"], r["h2_2"] / r["h2_2_se"]
                r["h2_z_1"], r["h2_z_2"] = z1, z2
                zmin = min(z1, z2)
                if not np.isfinite(r["rho"]) or zmin < 2:
                    st = f"not interpretable (h2 Z {zmin:.1f} < 2)"
                elif zmin < 4:
                    st = f"caution (smaller h2 Z {zmin:.1f} < 4)"
                else:
                    st = "valid"
                if {r["pop1"], r["pop2"]} & {"AFR", "AMR"}:
                    st += "; admixed sample(s), 1000G LD approximate"
                r["status"] = st
            else:
                r["status"] = "FAILED (no output; see log)"
            rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv(f"{O}/popcorn_rg.tsv", sep="\t", index=False, float_format="%.6g")
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(res[["trait1", "trait2", "type", "snps", "h2_1", "h2_2", "rho", "rho_se", "P_rho_lt_1", "P_rho_ne_0", "status"]].to_string(index=False))


if __name__ == "__main__":
    main()
