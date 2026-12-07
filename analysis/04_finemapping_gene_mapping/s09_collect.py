"""S9 collector: FUSION output of every panel -> one table with thresholds and gene symbols.

Thresholds:
  * per panel: Bonferroni over the features tested in that panel (P < 0.05 / n_panel);
  * all panels: Bonferroni over all features tested in all panels (P < 0.05 / n_all), the main threshold;
  * PGC-MDD 2025 TWAS threshold: P < 3.69e-8 (FOCUS: pgc_focus.sh; colocalisation: ColocBoost / coloc-SuSiE).
Gene symbols: Ensembl IDs (GTEx, PsychENCODE; version stripped) from the GCTB gene map; CMC splicing IDs keep the
gene part; ARIC SeqIds from seqid.txt; other panels already use symbols.
"""
import argparse
import glob
import os

import pandas as pd


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--name", required=True)
    p.add_argument("--dir", required=True)
    p.add_argument("--panels", required=True)
    p.add_argument("--genemap", required=True)
    p.add_argument("--seqid", default=os.path.expanduser("resources/finemapping/fusion/aric/seqid.txt"))
    a = p.parse_args()

    panels = pd.read_csv(a.panels, sep="\t", comment="#")
    sym = (pd.read_csv(a.genemap, sep="\t", usecols=["Ensgid", "GeneName"])
             .drop_duplicates("Ensgid").set_index("Ensgid")["GeneName"])
    seq = {}
    if os.path.exists(a.seqid):
        s = pd.read_csv(a.seqid, sep="\t")
        seq = dict(zip(s["seqid_in_sample"], s["entrezgenesymbol"]))

    frames = []
    for _, r in panels.iterrows():
        files = sorted(glob.glob(os.path.join(a.dir, r["panel"], "chr*.dat")))
        files = [f for f in files if not f.endswith(".tmp")]
        if not files:
            continue
        d = pd.concat([pd.read_csv(f, sep="\t") for f in files if os.path.getsize(f) > 0], ignore_index=True)
        d.insert(0, "panel", r["panel"])
        d.insert(1, "qtl_type", r["qtl_type"])
        d.insert(2, "tissue", r["tissue"])
        frames.append(d)
    if not frames:
        print("no FUSION output found")
        return
    D = pd.concat(frames, ignore_index=True)
    # FUSION pads numbers and writes NA as text; make every numeric column numeric
    for c in ["TWAS.Z", "TWAS.P", "HSQ", "MODELCV.R2", "MODELCV.PV", "EQTL.R2", "EQTL.Z", "BEST.GWAS.Z"] + \
            [c for c in D.columns if c.startswith("COLOC.")]:
        if c in D.columns:
            D[c] = pd.to_numeric(D[c].astype(str).str.strip(), errors="coerce")
    D = D[D["TWAS.P"].notna()].copy()

    def symbol(i):
        i = str(i)
        if i.startswith("ENSG"):
            return sym.get(i.split(".")[0], i)
        if i.startswith("SeqId"):
            return seq.get(i, i)
        return i
    D.insert(D.columns.get_loc("ID") + 1, "SYMBOL", D["ID"].map(symbol))
    # CMC splicing IDs look like <gene>.<intron coordinates>; keep a clean gene column
    D["GENE"] = D["SYMBOL"].where(D["qtl_type"] != "sQTL", D["SYMBOL"].str.split(".").str[0])

    n_panel = D.groupby("panel")["ID"].transform("size")
    n_all = len(D)
    D["P_bonf_panel"] = (D["TWAS.P"] * n_panel).clip(upper=1)
    D["P_bonf_all"] = (D["TWAS.P"] * n_all).clip(upper=1)
    pp4 = "COLOC.PP4" if "COLOC.PP4" in D.columns else None
    D["sig_all"] = D["TWAS.P"] < 0.05 / n_all
    D["pgc_high_conf"] = (D["TWAS.P"] < 3.69e-8) & ((D[pp4] > 0.8) if pp4 else False)
    D = D.sort_values("TWAS.P")
    D.to_csv(os.path.join(a.dir, f"{a.name}.twas_all.tsv.gz"), sep="\t", index=False, float_format="%.4g")
    S = D[D["sig_all"]]
    S.to_csv(os.path.join(a.dir, f"{a.name}.twas_significant.tsv"), sep="\t", index=False, float_format="%.4g")

    print(f"features tested: {n_all:,} in {D['panel'].nunique()} panels; threshold 0.05/{n_all:,} = {0.05 / n_all:.2e}")
    print(f"significant (all-panel Bonferroni): {len(S):,} features, {S['GENE'].nunique():,} genes")
    if pp4:
        c = S[S[pp4] > 0.8]
        print(f"  of which coloc PP4 > 0.8: {len(c):,} features, {c['GENE'].nunique():,} genes")
    print(f"PGC-style high confidence (P < 3.69e-8 and PP4 > 0.8): {D['pgc_high_conf'].sum()} features, "
          f"{D.loc[D['pgc_high_conf'], 'GENE'].nunique()} genes")
    by = S.groupby(["qtl_type", "panel"]).size().rename("n_sig")
    print(by.to_string())
    g = S.groupby("GENE").agg(min_P=("TWAS.P", "min"), n_panels=("panel", "nunique")).sort_values("min_P")
    print("top 30 genes:", ", ".join(f"{k} ({v.min_P:.1e}, {v.n_panels})" for k, v in g.head(30).iterrows()))


if __name__ == "__main__":
    main()
