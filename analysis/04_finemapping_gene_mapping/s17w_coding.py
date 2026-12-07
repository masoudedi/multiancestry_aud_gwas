#!/usr/bin/env python3
"""
Coding variants of the reported credible sets: VEP annotation (s18_vep.py) of the set variants, then the coding
variants per signal.

Step 1 (--prep): input tables for s18_vep.py from the signal tables (s17w_signals.py; SNP = rsID, A1, A2, PIP = the
effect's alpha, in_CS), one per ancestry, written to $FM_WORK/s18_s17w/. s18_vep.py then annotates the credible-set
variants (and any variant with alpha >= 0.01 in a signal) into results/finemapping/vep/cs_vep_s17w.{tsv,missing.txt}.
Step 2 (--collect): one row per signal x coding variant x gene, for variants with alpha >= 0.1 in the signal:
  class = missense (missense, inframe indel, start/stop lost), LoF (stop gained, frameshift, splice donor/acceptor),
          splice (SpliceAI max delta >= 0.2, any consequence)
  on a canonical transcript of a protein-coding gene.
Output: results/finemapping/<name>/v2/<name>.s17w.coding.tsv
S17W_SET=susiex runs the same steps on the SuSiEx cross-ancestry sets.

  python s17w_coding.py --prep
  python s18_vep.py --pip $FM_WORK/s18_s17w/EUR.tsv --pip ... --cache $FM_WORK/vep_cache \
      --out results/finemapping/vep/cs_vep_s17w
  python s17w_coding.py --collect
"""
import argparse
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
WORK = os.environ.get("FM_WORK", os.path.expanduser("work/finemapping"))
NAMES = {"EUR": "AoU_PAU2_AUD_EUR", "AFR": "AoU_PAU2_AUD_AFR", "EAS": "AoU_PAU2_AUD_EAS"}
# S17W_SET=susiex: the same steps for the SuSiEx cross-ancestry sets (exploratory)
TAG = os.environ.get("S17W_SET", "s17w")
if TAG == "susiex":
    NAMES = {"XAN": "AoU_PAU2_AUD_cross_noSAS"}
MIN_ALPHA = 0.1
MISSENSE = {"missense_variant", "inframe_insertion", "inframe_deletion", "start_lost", "stop_lost", "protein_altering_variant"}
LOF = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant"}
CONTROLS = {"rs1229984": "ADH1B", "rs2066702": "ADH1B", "rs1260326": "GCKR", "rs13107325": "SLC39A8"}


def signals(anc):
    name = NAMES[anc]
    return pd.read_csv(f"{R}/{name}/v2/{name}.{TAG}.signals.tsv.gz", sep="\t")


def prep():
    d = f"{WORK}/s18_{TAG}"
    os.makedirs(d, exist_ok=True)
    for anc in NAMES:
        s = signals(anc)
        s = s[s["in_cs"] | (s["alpha"] >= 0.01)]
        a = s.drop(columns="PIP").rename(columns={"rsid": "SNP", "alpha": "PIP", "in_cs": "in_CS"})[["SNP", "A1", "A2", "PIP", "in_CS"]]
        # one row per variant: in_CS if in any set, the largest alpha
        a = a.sort_values(["in_CS", "PIP"], ascending=False).drop_duplicates("SNP")
        a.to_csv(f"{d}/{anc}.tsv", sep="\t", index=False)
        print(f"{anc}: {len(a)} variants ({int(a['in_CS'].sum())} in a credible set)")


def classify(r):
    cons = set(str(r["consequence"]).split(","))
    if cons & LOF:
        return "LoF"
    if cons & MISSENSE:
        return "missense"
    if pd.notna(r["spliceai_max"]) and r["spliceai_max"] >= 0.2:
        return "splice"
    return ""


def collect():
    vep = pd.read_csv(f"{R}/BENCHMARK_V2/cs_vep_{TAG}.tsv", sep="\t")
    miss = set(open(f"{R}/BENCHMARK_V2/cs_vep_{TAG}.missing.txt").read().split())
    vep = vep[(vep["biotype"] == "protein_coding")].copy()
    vep["class"] = vep.apply(classify, axis=1)
    vep = vep[vep["class"] != ""]
    for anc, name in NAMES.items():
        s = signals(anc)
        cs = s[s["in_cs"]]
        n_miss = cs["rsid"].isin(miss).sum()
        m = s[s["alpha"] >= MIN_ALPHA].merge(vep, left_on="rsid", right_on="SNP")
        m = m[["signal_id", "region_id", "cs", "ID", "rsid", "in_cs", "alpha", "PIP", "z", "gene_symbol", "gene_id", "class",
               "consequence", "impact", "am_pathogenicity", "am_class", "spliceai_max", "cadd_phred", "ref", "alt", "flag"]]
        m = m.sort_values(["signal_id", "alpha"], ascending=[True, False])
        m.to_csv(f"{R}/{name}/v2/{name}.{TAG}.coding.tsv", sep="\t", index=False, float_format="%.4g")
        print(f"{anc}: {cs['rsid'].nunique()} credible-set variants, {n_miss} not returned by VEP; coding variants with "
              f"alpha >= {MIN_ALPHA}: {m['rsid'].nunique()} in {m['signal_id'].nunique()} signals, genes "
              f"{', '.join(sorted(set(m['gene_symbol'])))}")
        for rs, g in CONTROLS.items():
            x = m[(m["rsid"] == rs) & (m["gene_symbol"] == g)]
            if rs in set(s["rsid"]):
                print(f"  control {rs} {g}: " + ("; ".join(f"{r.signal_id} {r['class']} alpha {r.alpha:.2f}" for _, r in x.iterrows())
                                                   if len(x) else "NOT called"))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--prep", action="store_true")
    p.add_argument("--collect", action="store_true")
    a = p.parse_args()
    if a.prep:
        prep()
    if a.collect:
        collect()
