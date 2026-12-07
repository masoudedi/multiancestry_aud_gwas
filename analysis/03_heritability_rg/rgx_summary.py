#!/usr/bin/env python3
"""
Step E of the external genetic-correlation screen: tables from the LDSC rg logs of rgx_rg.py.

Two pre-specified families of tests, each corrected separately (Benjamini-Hochberg FDR within each AUD dataset):
  * PAU2 panel: the 49 EUR and 13 AFR traits of PAU2's Supplementary Tables 15-16 (Zhou et al. 2023), with the public
    release of the same study where one exists, a documented substitute otherwise (pau2_panel_map.tsv). PAU2 used
    Bonferroni (EUR 0.05/49; AFR 0.05/13); both are reported.
  * OpenGWAS screen (PGC-MDD 2025 approach): every dataset selected by rgx_select.py from the OpenGWAS PheWAS of the
    AUD COJO variants (P < 1e-5).
Interpretability (as ldsc_summary.py), on the smaller of the two h2 Z (trait, and AUD dataset from
results/ldsc/panukb/ldsc_h2.tsv): >= 4 valid, 2-4 caution, < 2 not interpretable (excluded from the FDR family: rg
is undefined when h2 ~ 0); rg outside [-1, 1] kept but flagged.
AoU vs PAU2 comparison per trait: z_diff = (rg_AoU - rg_PAU2) / sqrt(se_AoU^2 + se_PAU2^2), treating the two AUD GWAS as
independent (their sample overlap, about 7,000 effective participants, is ignored: conservative).

Writes <out>/rg_long.tsv (one row per AUD dataset x trait), <out>/rg_pau2_panel.tsv (one row per PAU2 trait, wide),
<out>/rg_screen.tsv (OpenGWAS screen, wide, EUR), <out>/rg_summary.txt (numbers quoted in the text).
Usage: python rgx_summary.py results/rg_traits/panukb
"""
import glob
import importlib.util
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

# datasets with a known harmonisation error, excluded from every family (checks in <out>/check_lipids/)
EXCLUDE = {"ebi-a-GCST000755": "reversed effect alleles in the OpenGWAS copy (rg -0.97 with GLGC 2013 HDL, ieu-a-299)",
           "ebi-a-GCST000760": "reversed effect alleles in the OpenGWAS copy (rg -0.997 with GLGC 2013 TC, ieu-a-301)"}
AUD_LABEL = {"AoU_AUD_EUR": "AoU", "META_AUD_EUR": "AoU+PAU2", "PAU2_AUD_EUR": "PAU2 AUD", "PAU2_PAU_EUR": "PAU2 PAU",
             "AoU_AUD_AFR": "AoU", "META_AUD_AFR": "AoU+PAU2", "PAU2_AUD_AFR": "PAU2 AUD"}


def bh(p):
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if ok.sum():
        x = p[ok]
        o = np.argsort(x)
        r = x[o] * ok.sum() / np.arange(1, ok.sum() + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        q[np.where(ok)[0][o]] = np.minimum(r, 1)
    return q


def parse_logs(out, sub="rg"):
    rows = []
    for f in sorted(glob.glob(f"{out}/logs/{sub}/*.log")):
        txt = open(f).read()
        if "Summary of Genetic Correlation Results" not in txt:
            continue
        panel, aud = os.path.basename(f).split("__")[:2]
        block = txt.split("Summary of Genetic Correlation Results")[-1].strip().splitlines()
        head = block[0].split()
        for line in block[1:]:
            v = line.split()
            if len(v) != len(head) or not v[1].endswith(".sumstats.gz"):
                break
            r = dict(zip(head, v))
            r["panel"], r["aud"], r["trait_id"] = panel, aud, os.path.basename(r["p2"])[:-len(".sumstats.gz")]
            r["log"] = os.path.basename(f)
            rows.append(r)
    d = pd.DataFrame(rows)
    for c in ["rg", "se", "z", "p", "h2_obs", "h2_obs_se", "h2_int", "h2_int_se", "gcov_int", "gcov_int_se"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    # a pair can appear twice if a batch was re-run: keep the last log
    return d.drop_duplicates(["panel", "aud", "trait_id"], keep="last").drop(columns=["p1", "p2"])


def trait_meta(out):
    g = pd.read_csv(f"{out}/phewas/gwasinfo_all.tsv", sep="\t", low_memory=False)
    g = g[["id", "trait", "author", "year", "pmid", "sample_size", "ncase", "ncontrol", "population", "category"]]
    g = g.rename(columns={"id": "trait_id", "trait": "trait_name"})
    g["source"] = "OpenGWAS"
    spec = importlib.util.spec_from_file_location("rgx_external", "analysis/03_heritability_rg/rgx_external.py")
    ext = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ext)
    e = pd.DataFrame([dict(trait_id=k, trait_name=v[3], source=v[5], population=v[0]) for k, v in ext.DATASETS.items()])
    return pd.concat([g, e], ignore_index=True)


def main():
    out = sys.argv[1]
    d = parse_logs(out)
    d["aud_label"] = d["aud"].map(AUD_LABEL)
    d["trait_h2_z"] = d["h2_obs"] / d["h2_obs_se"]
    # h2 Z of the AUD dataset, from the Pan-UKB LDSC run (same LDSC inputs and LD scores)
    h2 = pd.read_csv("results/ldsc/panukb/ldsc_h2.tsv", sep="\t").set_index("dataset_id")["h2_z"]
    d["aud_h2_z"] = d["aud"].map(h2)
    zmin = np.fmin(d["trait_h2_z"], d["aud_h2_z"])
    d["status"] = np.select([~np.isfinite(d["rg"]) | ~(zmin >= 2), zmin < 4], ["not interpretable", "caution"], "valid")
    d["rg_out_of_bounds"] = d["rg"].abs() > 1
    d["excluded"] = d["trait_id"].map(EXCLUDE)
    d.loc[d["excluded"].notna(), "status"] = "excluded (harmonisation error)"
    d = d.merge(trait_meta(out), on="trait_id", how="left")

    pm = pd.read_csv(f"{out}/pau2_panel_map.tsv", sep="\t")
    sel = pd.read_csv(f"{out}/phewas/selected_opengwas.tsv", sep="\t")
    d["in_pau2_panel"] = d.set_index(["panel", "trait_id"]).index.isin(
        pm[pm.dataset_id.notna()].set_index(["panel", "dataset_id"]).index)
    d["in_screen"] = d["trait_id"].isin(sel["id"])
    d = d.merge(sel[["id", "n_lookup_variants", "best_variant", "best_p"]].rename(columns={"id": "trait_id"}),
                on="trait_id", how="left")

    for fam, col in (("pau2", "in_pau2_panel"), ("screen", "in_screen")):
        d[f"q_{fam}"] = np.nan
        for (panel, aud), x in d[d[col]].groupby(["panel", "aud"]):
            m = x.index[x["status"].isin(["valid", "caution"])]
            d.loc[m, f"q_{fam}"] = bh(d.loc[m, "p"])
        d[f"n_tests_{fam}"] = d[d[col] & d.status.isin(["valid", "caution"])].groupby(["panel", "aud"])["p"].transform("size")
    d.to_csv(f"{out}/rg_long.tsv", sep="\t", index=False, float_format="%.6g")

    # PAU2 panel, wide
    w = pm.copy()
    for aud in ["AoU_AUD_EUR", "META_AUD_EUR", "PAU2_AUD_EUR", "PAU2_PAU_EUR", "AoU_AUD_AFR", "META_AUD_AFR", "PAU2_AUD_AFR"]:
        x = d[(d.aud == aud) & d.in_pau2_panel][["panel", "trait_id", "rg", "se", "p", "q_pau2", "status", "trait_h2_z", "gcov_int"]]
        x = x.rename(columns={c: f"{c}_{aud}" for c in x.columns if c not in ("panel", "trait_id")})
        w = w.merge(x, left_on=["panel", "dataset_id"], right_on=["panel", "trait_id"], how="left").drop(columns="trait_id")
    for pan, aou, ref in (("EUR", "AoU_AUD_EUR", "PAU2_AUD_EUR"), ("AFR", "AoU_AUD_AFR", "PAU2_AUD_AFR")):
        m = w.panel == pan
        w.loc[m, "zdiff_AoU_vs_PAU2AUD"] = (w.loc[m, f"rg_{aou}"] - w.loc[m, f"rg_{ref}"]) / np.sqrt(
            w.loc[m, f"se_{aou}"] ** 2 + w.loc[m, f"se_{ref}"] ** 2)
    w["p_diff_AoU_vs_PAU2AUD"] = 2 * stats.norm.sf(w["zdiff_AoU_vs_PAU2AUD"].abs())
    w["zdiff_ourPAU_vs_published"] = (w["rg_PAU2_PAU_EUR"] - w["pau2_rg"]) / np.sqrt(w["se_PAU2_PAU_EUR"] ** 2 + w["pau2_se"] ** 2)
    # sensitivity: 1000 Genomes EUR LD scores, PAU2 files munged with PAU2's settings (rgx_rg.py --sens1000g)
    if glob.glob(f"{out}/logs/rg_1000G/*.log"):
        k = parse_logs(out, "rg_1000G")
        for aud in ["PAU2_PAU_EUR_noNfilter", "PAU2_AUD_EUR_noNfilter", "AoU_AUD_EUR"]:
            x = k[k.aud == aud][["trait_id", "rg", "se", "p"]].rename(
                columns={"trait_id": "dataset_id", "rg": f"rg1kg_{aud}", "se": f"se1kg_{aud}", "p": f"p1kg_{aud}"})
            x["panel"] = "EUR"
            w = w.merge(x, on=["panel", "dataset_id"], how="left")
    w.to_csv(f"{out}/rg_pau2_panel.tsv", sep="\t", index=False, float_format="%.6g")

    # OpenGWAS screen, EUR, wide
    s = d[d.in_screen & (d.panel == "EUR")]
    keys = ["trait_id", "trait_name", "author", "year", "pmid", "sample_size", "ncase", "category", "n_lookup_variants",
            "best_variant", "best_p", "trait_h2_z", "status"]
    sw = s[s.aud == "AoU_AUD_EUR"][keys]
    for aud in ["AoU_AUD_EUR", "META_AUD_EUR", "PAU2_AUD_EUR"]:
        x = s[s.aud == aud][["trait_id", "rg", "se", "p", "q_screen"]]
        sw = sw.merge(x.rename(columns={c: f"{c}_{aud}" for c in ["rg", "se", "p", "q_screen"]}), on="trait_id", how="outer")
    sw = sw.sort_values("p_META_AUD_EUR")
    sw.to_csv(f"{out}/rg_screen.tsv", sep="\t", index=False, float_format="%.6g")

    # numbers for the text
    L = []
    say = L.append
    for pan in ("EUR", "AFR"):
        x = w[w.panel == pan]
        say(f"== PAU2 panel {pan}: {len(x)} rows; match: {x['match'].value_counts().to_dict()}")
        for aud in [a for a in AUD_LABEL if a.endswith(pan)]:
            c = f"rg_{aud}"
            if c not in x:
                continue
            y = x[x[c].notna()]
            v = y[y[f"status_{aud}"].isin(["valid", "caution"])]
            say(f"  {aud}: rg estimated {len(y)}, interpretable {len(v)}, FDR<0.05 {int((v[f'q_pau2_{aud}'] < 0.05).sum())}, "
                f"Bonferroni(0.05/{len(v)}) {int((v[f'p_{aud}'] < 0.05 / max(len(v), 1)).sum())}")
        if pan == "EUR":
            for aud in ["PAU2_PAU_EUR", "PAU2_AUD_EUR", "AoU_AUD_EUR", "META_AUD_EUR"]:
                y = x[x[f"rg_{aud}"].notna() & x["pau2_rg"].notna() & (x["match"] != "unavailable")]
                y_same = y[y["match"].str.startswith("same study")]
                if len(y) > 2:
                    r_all = np.corrcoef(y[f"rg_{aud}"], y["pau2_rg"])[0, 1]
                    r_same = np.corrcoef(y_same[f"rg_{aud}"], y_same["pau2_rg"])[0, 1] if len(y_same) > 2 else np.nan
                    sign = int((np.sign(y[f"rg_{aud}"]) == np.sign(y["pau2_rg"])).sum())
                    say(f"  {aud} vs PAU2 published (PAU EUR): Pearson r = {r_all:.3f} over {len(y)} traits "
                        f"({r_same:.3f} over {len(y_same)} same-study traits); same sign {sign}/{len(y)}; "
                        f"median |diff| {np.median(np.abs(y[f'rg_{aud}'] - y['pau2_rg'])):.3f}")
            y = x[x["zdiff_AoU_vs_PAU2AUD"].notna()]
            say(f"  AoU AUD vs PAU2 AUD (same pipeline): traits {len(y)}; |z_diff| > 1.96: {int((y.zdiff_AoU_vs_PAU2AUD.abs() > 1.96).sum())};"
                f" FDR<0.05 on the difference: {int((bh(y.p_diff_AoU_vs_PAU2AUD) < 0.05).sum())}")
            if "rg1kg_PAU2_PAU_EUR_noNfilter" in x:
                for aud in ["PAU2_PAU_EUR_noNfilter", "AoU_AUD_EUR"]:
                    y = x[x[f"rg1kg_{aud}"].notna() & x["pau2_rg"].notna()]
                    y_same = y[y["match"].str.startswith("same study")]
                    if len(y) > 2:
                        say(f"  1000G LD, {aud} vs PAU2 published: Pearson r = {np.corrcoef(y[f'rg1kg_{aud}'], y['pau2_rg'])[0, 1]:.3f}"
                            f" over {len(y)} traits ({np.corrcoef(y_same[f'rg1kg_{aud}'], y_same['pau2_rg'])[0, 1]:.3f} over"
                            f" {len(y_same)} same-study); median |diff| {np.median(np.abs(y[f'rg1kg_{aud}'] - y['pau2_rg'])):.3f}")
            y = x[x["zdiff_ourPAU_vs_published"].notna()]
            say(f"  our PAU2 PAU vs published: |z_diff| > 1.96 for {int((y.zdiff_ourPAU_vs_published.abs() > 1.96).sum())} of {len(y)}")
    for aud in ["AoU_AUD_EUR", "META_AUD_EUR", "PAU2_AUD_EUR"]:
        y = d[d.in_screen & (d.aud == aud)]
        v = y[y.status.isin(["valid", "caution"])]
        say(f"== OpenGWAS screen {aud}: rg estimated {len(y)} of {len(sel[sel.panel == 'EUR'])} selected; interpretable {len(v)};"
            f" FDR<0.05 {int((v.q_screen < 0.05).sum())} (positive {int(((v.q_screen < 0.05) & (v.rg > 0)).sum())},"
            f" negative {int(((v.q_screen < 0.05) & (v.rg < 0)).sum())})")
    open(f"{out}/rg_summary.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
