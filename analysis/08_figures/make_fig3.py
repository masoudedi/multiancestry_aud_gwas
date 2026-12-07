#!/usr/bin/env python3
"""
Fig. 3: agreement between All of Us and PAU2.
  a  AoU EUR log-OR (95% CI) at the PAU2 EUR PAU lead variants present in AoU, against the PAU2 Z score, oriented to
     the PAU2 effect allele (Supplementary Table 5: results/supplementary_tables/ST09_pau2_leads_in_aou.tsv).
  b  Standardised effects (beta = Z / sqrt(2p(1-p)(N + Z^2))) of AoU EUR and PAU2 EUR AUD at the lead variants of the
     AoU + PAU2 EUR meta-analysis present in both studies, oriented to the meta-analysis effect allele; colour, status
     relative to PAU2; loci significant after correction for the AoU-PAU2 cross-study correlation (Supplementary Table 4
     results/supplementary_tables/ST08_loci_all_analyses.tsv, GWS_after_correction).
Usage (repo root): python -I \
    analysis/08_figures/make_fig3.py
Writes results/figures/main/Fig3_aou_pau2_agreement.{pdf,png}.
"""
import os
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../.."))
ST = f"{REPO}/results/supplementary_tables"
OUT = f"{REPO}/results/figures/main"
os.makedirs(OUT, exist_ok=True)
AOU = f"{REPO}/results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24_eur_Ancestry_3SD_ALL_AUD_annotated.regenie.gz"
PAU2 = f"{REPO}/results/external/PAU2/full/AUD_EUR_Aug2023.txt.gz"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "pdf.fonttype": 42, "font.size": 7})
COL = {"known_pau2_aud": ("#4b9dba", "known (PAU2 AUD)"), "known_pau2_other": ("#a0a0a0", "known (other PAU2 analysis)"),
       "new_vs_pau2": ("#f19b57", "not reported by PAU2")}


def std_beta(z, p, n):
    return z / np.sqrt(2 * p * (1 - p) * (n + z ** 2))


def main():
    fig, (a, b) = plt.subplots(1, 2, figsize=(183 / 25.4, 3.3), constrained_layout=True)
    # a: PAU2 EUR PAU leads in AoU EUR
    d = pd.read_csv(f"{ST}/ST09_pau2_leads_in_aou.tsv", sep="\t")
    d = d[(d.analysis == "EUR_PAU") & d.in_aou.astype(bool)]
    same = d.same_direction.astype(bool)
    a.axhline(0, color="#a0a0a0", lw=0.5); a.axvline(0, color="#a0a0a0", lw=0.5)
    for ok, c in ((True, "#4b9dba"), (False, "#e67d5e")):
        x = d[same == ok]
        a.errorbar(x.pau2_Z, x.aou_beta_logOR, yerr=1.96 * x.aou_se, fmt="o", ms=2.6, color=c, ecolor=c, elinewidth=0.5,
                   lw=0, label="same direction" if ok else "opposite direction")
    p = binomtest(int(same.sum()), len(d), 0.5, alternative="greater").pvalue
    a.text(0.03, 0.97, f"{int(same.sum())} of {len(d)} in the same direction\nsign test P = {p:.1e}", transform=a.transAxes,
           va="top", fontsize=6.5)
    a.set_xlabel("PAU2 EUR PAU Z score"); a.set_ylabel("AoU EUR log-OR (95% CI)")
    a.set_title("a  PAU2 lead variants in All of Us", loc="left", fontsize=8, fontweight="bold")
    a.legend(fontsize=6, frameon=False, loc="lower right")
    # b: EUR meta-analysis leads, AoU vs PAU2 standardised effects
    L = pd.read_csv(f"{ST}/ST08_loci_all_analyses.tsv", sep="\t")
    L = L[(L.phenotype == "AUD") & (L.analysis == "AoU+PAU2 EUR") & L.GWS_after_correction.astype(bool)]  # loci significant after correction
    ids = set(L.lead_SNP)
    pat = "|".join(sorted(ids))
    cmd = f"gzip -dc '{AOU}' | awk 'NR == 1 || $20 ~ /^({pat})$/'"
    ao = pd.read_csv(pd.io.common.StringIO(subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout), sep=r"\s+")
    ao = ao[ao.RSID.isin(ids)].drop_duplicates("RSID")
    ao["z"] = ao.BETA / ao.SE
    ao["b_aou"] = std_beta(ao.z, ao.A1FREQ, ao.N_EFF)
    ao = ao.rename(columns={"RSID": "lead_SNP", "ALLELE1": "aou_ea"})[["lead_SNP", "aou_ea", "b_aou", "CHR_hg19", "POS_hg19"]]
    want = set(zip(ao.CHR_hg19.astype(str), ao.POS_hg19.astype(int)))
    pu = pd.concat(c[c.SNP_ID.isin(ids).to_numpy() | np.array([(str(a), int(b)) in want for a, b in zip(c.Chrosome, c.Position)], bool)]
                   for c in pd.read_csv(PAU2, sep="\t", chunksize=2_000_000))
    # rsID first; leads whose rsID differs in PAU2 (indels) by hg19 position
    pos2rs = dict(zip(zip(ao.CHR_hg19.astype(str), ao.POS_hg19.astype(int)), ao.lead_SNP))
    pu["SNP_ID"] = [s if s in ids else pos2rs.get((str(a), int(b)), s) for s, a, b in zip(pu.SNP_ID, pu.Chrosome, pu.Position)]
    pu = pu[pu.SNP_ID.isin(ids)].drop_duplicates("SNP_ID")
    pu["z"] = pu.Effect / pu.SE
    pu["b_pau2"] = std_beta(pu.z, pu.EAF, pu.SampleSize)
    pu = pu.rename(columns={"SNP_ID": "lead_SNP", "EA": "pau2_ea"})[["lead_SNP", "pau2_ea", "b_pau2"]]
    ao = ao.drop(columns=["CHR_hg19", "POS_hg19"])
    m = L[["lead_SNP", "EA", "status"]].merge(ao, on="lead_SNP").merge(pu, on="lead_SNP")
    m["b_aou"] *= np.where(m.aou_ea.str.upper() == m.EA.str.upper(), 1, -1)
    m["b_pau2"] *= np.where(m.pau2_ea.str.upper() == m.EA.str.upper(), 1, -1)
    lim = 0.06  # ADH1B rs1229984 (about -0.2 in both) drawn at the corner, values in its label
    b.plot([-lim, lim], [-lim, lim], color="#a0a0a0", lw=0.5)
    b.axhline(0, color="#a0a0a0", lw=0.5); b.axvline(0, color="#a0a0a0", lw=0.5)
    for s, (c, lab) in COL.items():
        x = m[m.status == s]
        b.scatter(x.b_pau2.clip(-lim * 0.97, lim * 0.97), x.b_aou.clip(-lim * 0.97, lim * 0.97), s=9, color=c,
                  label=f"{lab} ({len(x)})", lw=0)
    for _, r in m[(m.b_aou.abs() > lim) | (m.b_pau2.abs() > lim)].iterrows():
        b.annotate(f"{r.lead_SNP} ({r.b_pau2:.2f}, {r.b_aou:.2f})", (np.clip(r.b_pau2, -lim * 0.97, lim * 0.97),
                   np.clip(r.b_aou, -lim * 0.97, lim * 0.97)), xytext=(6, 2), textcoords="offset points", fontsize=6)
    sd = int((np.sign(m.b_aou) == np.sign(m.b_pau2)).sum())
    b.text(0.03, 0.97, f"{sd} of {len(m)} in the same direction", transform=b.transAxes, va="top", fontsize=6.5)
    b.set_xlim(-lim, lim); b.set_ylim(-lim, lim)
    b.set_xlabel("PAU2 EUR AUD standardised effect"); b.set_ylabel("AoU EUR standardised effect")
    b.set_title("b  EUR meta-analysis lead variants", loc="left", fontsize=8, fontweight="bold")
    b.legend(fontsize=6, frameon=False, loc="lower right")
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/Fig3_aou_pau2_agreement.{ext}", dpi=300)
    print(f"a: {len(d)} PAU2 leads, {int(same.sum())} same direction; b: {len(m)} leads in both, {sd} same direction; "
          f"{m.status.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
