#!/usr/bin/env python3
"""
Overlap-corrected summary statistics for the Manhattan plots of the AoU + PAU2 meta-analyses (Fig. 2d,e; Supplementary
Figs 6 and 7), with the correction of overlap_corrected_primary.py (constant variance inflation for the EUR metas;
per-variant inflation from the METAL input weights for the cross-ancestry metas). Only rows with uncorrected P < 0.1 are
written (the plots start at -log10 P = 1, and the correction only increases P).

Outputs: $CORRECTED_DIR (default work/corrected_meta)/<name>_corrected.tsv.gz (MarkerName, CHR_hg38, POS_hg38, RSID, Zscore,
P-value, var_inflation) (large files, kept outside git).
Usage (repo root): python -I analysis/08_figures/overlap_corrected_plot_files.py
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import norm

OUT = os.environ.get("CORRECTED_DIR", "work/corrected_meta")
os.makedirs(OUT, exist_ok=True)
MN = "work/metal/cross"
MP = "work/metal/pau"
FULL = "results/meta/per_ancestry/full"

# variance inflations of the per-ancestry metas, as written by overlap_corrected_primary.py
summ = open("results/ldsc/aou_ld/corrected_primary/summary.txt").read().splitlines()
V = {}
for ln in summ:
    if ": c = " in ln:
        k = tuple(ln.split(":")[0].split())
        V[k] = float(ln.split("Var(Z) x ")[1].split()[0])
print(V)

JOBS = [
    ("AUD_AoU_PAU2_eur", f"{FULL}/AUD_AoU_PAU2_eur_QCed_hetstd.tsv.gz", V[("AUD", "EUR")]),
    ("AUD_inout_AoU_PAU2_eur", f"{FULL}/AUD_inout_AoU_PAU2_eur_QCed_hetstd.tsv.gz", V[("AUDinout", "EUR")]),
    ("PAU_AoU_PAU2_eur", f"{MP}/PAU_AoU_PAU2_eur_QCed_hetstd.tsv.gz", V[("PAU", "EUR")]),
    ("AUD_AoU_PAU2_cross_noSAS", f"{MN}/AUD_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz",
     [(f"{MN}/AUD_AoU_PAU2_eur_ws.tbl", V[("AUD", "EUR")]), (f"{MN}/AUD_AoU_PAU2_afr_ws.tbl", V[("AUD", "AFR")]),
      (f"{MN}/AUD_AoU_PAU2_eas_ws.tbl", V[("AUD", "EAS")]), (f"{MN}/aou_AUD_amr.metal_input", 1.0)]),
    ("AUD_inout_AoU_PAU2_cross_noSAS", f"{MN}/AUD_inout_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz",
     [(f"{MN}/AUD_inout_AoU_PAU2_eur_ws.tbl", V[("AUDinout", "EUR")]),
      (f"{MN}/AUD_inout_AoU_PAU2_afr_ws.tbl", V[("AUDinout", "AFR")]),
      (f"{MN}/AUD_inout_AoU_PAU2_eas_ws.tbl", V[("AUDinout", "EAS")]), (f"{MN}/aou_AUD_inout_amr.metal_input", 1.0)]),
    ("PAU_AoU_PAU2_cross_noSAS", f"{MN}/PAU_AoU_PAU2_cross_noSAS_QCed_hetstd.tsv.gz",
     [(f"{MP}/PAU_AoU_PAU2_eur1.tbl", V[("PAU", "EUR")]), (f"{MP}/AUD_AoU_PAU2_afr1.tbl", V[("AUD", "AFR")]),
      (f"{MP}/AUD_AoU_PAU2_eas1.tbl", V[("AUD", "EAS")]), (f"{MN}/aou_AUD_amr.metal_input", 1.0)]),
]
COLS = ["MarkerName", "Weight", "Zscore", "P-value", "Direction", "CHR_hg38", "POS_hg38", "RSID"]


def read_p01(f):
    with tempfile.TemporaryDirectory() as td:
        t = f"{td}/x.tsv"
        # header + rows with P < 0.1 (P-value is column 10)
        subprocess.run(f"gzip -dc '{f}' | awk -F'\\t' 'NR==1 || ($10 + 0) < 0.1' > {t}", shell=True, check=True)
        return pd.read_csv(t, sep="\t", usecols=COLS, low_memory=False)


def both(s):
    s = str(s)
    return len(s) >= 2 and "?" not in s[:2]


def weights(keys, f):
    """Weight (column 8) and, for per-ancestry meta tables, Direction (column 11) of an input file."""
    with tempfile.TemporaryDirectory() as td:
        kf, o = f"{td}/k.txt", f"{td}/w.tsv"
        pd.Series(keys).to_csv(kf, index=False, header=False)
        col = "$11" if f.endswith(".tbl") else "\"x\""
        with open(o, "w") as fh:
            subprocess.run(["awk", "-F\t", f"NR==FNR{{k[$1];next}} ($1 in k){{print $1\"\\t\"$8\"\\t\"{col}}}", kf, f],
                           check=True, stdout=fh)
        return pd.read_csv(o, sep="\t", header=None, names=["key", "w", "dir"], index_col=0,
                           dtype={"dir": str}).groupby(level=0).first()


for name, f, v in JOBS:
    d = read_p01(f)
    if isinstance(v, float):  # two-study meta (PAU2, AoU): inflation only where both contribute
        d["var_inflation"] = np.where([both(s) for s in d.Direction], v, 1.0)
    else:
        pres = np.array([[ch != "?" for ch in s[:len(v)]] for s in d.Direction.astype(str)])
        W = np.zeros((len(d), len(v)))
        VS = np.ones((len(d), len(v)))
        for j, (fi, vj) in enumerate(v):
            t = weights(d.MarkerName, fi).reindex(d.MarkerName.values)
            W[:, j] = np.nan_to_num(t.w.to_numpy(float))
            VS[:, j] = np.where([both(s) for s in t.dir], vj, 1.0) if fi.endswith(".tbl") else vj
        W = W * pres
        s = W.sum(1)
        d["var_inflation"] = np.where(s > 0, (W * VS).sum(1) / np.where(s > 0, s, 1), 1.0)
    z = d.Zscore.to_numpy(float) / np.sqrt(d.var_inflation.to_numpy())
    d["Zscore"] = z
    d["P-value"] = 2 * norm.sf(np.abs(z))
    out = f"{OUT}/{name}_corrected.tsv.gz"
    for c in ["CHR_hg38", "POS_hg38"]:  # integers: float_format would round the positions
        d[c] = pd.to_numeric(d[c], errors="coerce").astype("Int64")
    d[["MarkerName", "CHR_hg38", "POS_hg38", "RSID", "Zscore", "P-value", "var_inflation"]].to_csv(
        out, sep="\t", index=False, float_format="%.6g", compression="gzip")
    print(f"{name}: {len(d):,} rows (P < 0.1); GWS after correction {(d['P-value'] < 5e-8).sum():,}; "
          f"var inflation {d.var_inflation.min():.4f}-{d.var_inflation.max():.4f} -> {out}", flush=True)
