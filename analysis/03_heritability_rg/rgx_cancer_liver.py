#!/usr/bin/env python3
"""
Genetic correlations of AUD with digestive-tract, pancreatic and liver cancers and with non-alcohol-related liver disease
(NAFLD/NASH, now MASLD/MASH). Alcohol-related comparators: alcoholic liver disease and head
and neck cancer. Same pipeline as the external rg screen (results/rg_traits/panukb): rgx_external.convert for the
conversion and munging (Pan-UKB EUR LD-score alleles, HapMap 3 SNPs), rgx_rg.py for LDSC 1.0.1 with Pan-UKB EUR LD
scores, rgx_summary.parse_logs / bh for the tables. Separate output folder, so the 1,089-trait screen is not triggered.

Traits
  FinnGen R12 (public release; resources/external_sumstats/cancer_liver/finngen_r12/, MD5-checked by
  results/rg_traits/2026-11-10_cancer_liver/download_finngen_r12.sh): effect allele = alt; N = cases + controls
  (rg does not depend on the scale of N).
  OpenGWAS (munged by rgx_fetch_opengwas.sh): ukb-d-C3_DIGESTIVE_ORGANS (UK Biobank, Neale lab); the screen's munged
  ebi-a-GCST90091033 (NAFLD, Ghodsian 2021) and ebi-a-GCST90029073 (MRI liver fat, Haas 2021) are copied in.
Interpretation rule as in the screen: rg interpreted when the trait's h2 Z >= 2 (the AUD datasets all have Z >= 2);
BH-FDR within each AUD dataset over the interpreted traits.

Usage (repo root): python -I analysis/03_heritability_rg/rgx_cancer_liver.py [--skip-rg]
Outputs: results/rg_traits/2026-11-10_cancer_liver/{munged/EUR/, logs/, rg_cancer_liver.tsv, rg_cancer_liver.txt}
"""
import argparse
import os
import shutil
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rgx_external as X  # noqa: E402
import rgx_summary as S  # noqa: E402

OUT = "results/rg_traits/2026-11-10_cancer_liver"
SCREEN = "results/rg_traits/panukb"
PY = os.path.expanduser("python")

# id: (label, group, source, cases, controls)
FG = {
    "C3_COLORECTAL_EXALLC": ("Colorectal cancer", "digestive-tract cancer", 11790, 378749),
    "C3_STOMACH_EXALLC": ("Stomach cancer", "digestive-tract cancer", 2296, 378749),
    "C3_OESOPHAGUS_EXALLC": ("Oesophageal cancer", "digestive-tract cancer", 1277, 378749),
    "C3_PANCREAS_EXALLC": ("Pancreatic cancer", "pancreatic cancer", 3139, 378749),
    "C3_HEPATOCELLU_CARC_EXALLC": ("Hepatocellular carcinoma", "liver cancer", 947, 378749),
    "C3_BILIARY_GALLBLADDER_EXALLC": ("Intrahepatic bile duct, biliary tract and gallbladder cancer", "liver cancer",
                                      2298, 378749),
    "NAFLD": ("Non-alcoholic fatty liver disease (NAFLD/MASLD)", "non-alcohol-related liver disease", 3504, 496844),
    "NASH": ("Non-alcoholic steatohepatitis (NASH/MASH)", "non-alcohol-related liver disease", 254, 500094),
    "K11_ALCOLIV": ("Alcoholic liver disease", "comparator: alcohol-related", 3769, 485213),
    "C3_HEAD_AND_NECK_EXALLC": ("Head and neck cancer", "comparator: alcohol-related", 3942, 378749),
}
OPENGWAS = {  # id: (label, group, source, cases, controls or total N)
    "ukb-d-C3_DIGESTIVE_ORGANS": ("Malignant neoplasm of digestive organs", "digestive-tract cancer",
                                  "UK Biobank (Neale lab), OpenGWAS", 5690, 355504),
    "ebi-a-GCST90091033": ("Non-alcoholic fatty liver disease (NAFLD/MASLD)", "non-alcohol-related liver disease",
                           "Ghodsian et al. 2021 (UK Biobank, eMERGE, FinnGen, Estonian Biobank), OpenGWAS", 8434, 770180),
    "ebi-a-GCST90029073": ("Liver fat (MRI)", "non-alcohol-related liver disease",
                           "Haas et al. 2021 (UK Biobank), OpenGWAS", None, 32974),
}


def prepare():
    X.RAW = "resources/external_sumstats/cancer_liver"
    X.SYN["FRQ"] = X.SYN["FRQ"] + ["af_alt"]  # FinnGen: frequency of the alt (effect) allele
    X.DATASETS = {f"FG12_{k}": ("EUR", f"finngen_r12/finngen_R12_{k}.gz", None, v[0], v[2] + v[3], "FinnGen R12")
                  for k, v in FG.items()}
    os.makedirs(f"{OUT}/logs/munge", exist_ok=True)
    for did in X.DATASETS:
        print(f"{did}\t{X.convert(did, OUT)}", flush=True)
    for did in ("ebi-a-GCST90091033", "ebi-a-GCST90029073"):
        dst = f"{OUT}/munged/EUR/{did}.sumstats.gz"
        if not os.path.exists(dst):
            shutil.copy(f"{SCREEN}/munged/EUR/{did}.sumstats.gz", dst)
        print(f"{did}\tcopied from the screen", flush=True)


def summarise():
    d = S.parse_logs(OUT)
    d = d[d.panel == "EUR"].copy()
    meta = {f"FG12_{k}": (v[0], v[1], "FinnGen R12", v[2], v[3]) for k, v in FG.items()}
    meta.update(OPENGWAS)
    d["trait"] = d.trait_id.map(lambda t: meta[t][0])
    d["group"] = d.trait_id.map(lambda t: meta[t][1])
    d["source"] = d.trait_id.map(lambda t: meta[t][2])
    d["cases"] = d.trait_id.map(lambda t: meta[t][3])
    d["controls_or_N"] = d.trait_id.map(lambda t: meta[t][4])
    d["AUD_dataset"] = d.aud.map(S.AUD_LABEL)
    d["trait_h2_z"] = d.h2_obs / d.h2_obs_se
    d["interpreted"] = d.trait_h2_z >= 2
    d["q"] = float("nan")
    for aud, g in d[d.interpreted].groupby("aud"):
        d.loc[g.index, "q"] = S.bh(g.p.values)
    order = ["digestive-tract cancer", "pancreatic cancer", "liver cancer", "non-alcohol-related liver disease",
             "comparator: alcohol-related"]
    d["g_order"] = d.group.map({g: i for i, g in enumerate(order)})
    cols = ["group", "trait", "source", "cases", "controls_or_N", "trait_id", "AUD_dataset", "rg", "se", "p", "q",
            "h2_obs", "h2_obs_se", "trait_h2_z", "interpreted", "gcov_int", "gcov_int_se"]
    d = d.sort_values(["g_order", "trait", "AUD_dataset"])[cols]
    d.to_csv(f"{OUT}/rg_cancer_liver.tsv", sep="\t", index=False)
    lines = []
    # the trait's h2 is re-estimated on the SNPs it shares with each AUD dataset, so interpretability is per row
    for (grp, tr, src), g in d.groupby(["group", "trait", "source"], sort=False):
        cases = "" if pd.isna(g.cases.iloc[0]) else f"; cases {int(g.cases.iloc[0]):,}"
        lines.append(f"{grp} | {tr} [{src}{cases}]")
        for _, r in g.iterrows():
            lines.append(f"    {r.AUD_dataset:9s} rg {r.rg:6.2f} ({r.se:.2f})  P {r.p:.2g}"
                         + (f"  q {r.q:.2g}" if pd.notna(r.q) else "")
                         + f"  [trait h2 Z {r.trait_h2_z:.1f}" + ("]" if r.interpreted else ", not interpreted]"))
    txt = "\n".join(lines)
    open(f"{OUT}/rg_cancer_liver.txt", "w").write(txt + "\n")
    print(txt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-rg", action="store_true")
    a = ap.parse_args()
    prepare()
    if not a.skip_rg:
        subprocess.run([PY, "-I", "analysis/03_heritability_rg/rgx_rg.py", OUT, "--jobs", "3", "--batch", "30"], check=True)
    summarise()


if __name__ == "__main__":
    main()
