#!/usr/bin/env python3
"""
Signal table of the primary fine-mapping (PolyFun + SuSiE-RSS, L <= 10, AoU LD): the input of every gene-mapping step.

Signals = the reported credible sets (S17W_credible_sets_reported.tsv from finemap_credible_sets.py: EUR 97, AFR 3,
EAS 2). Membership is rebuilt from alpha (variants by decreasing alpha until the cumulative alpha reaches 0.95, as
susieR's susie_get_cs), since <name>.s17w.cs.tsv.gz keeps <= 50 IDs per set.

For every signal, one row per variant of its region:
  signal_id      <ANC>:<region_id>:<cs>
  ID             hg38 chrC:POS:REF:ALT (AoU; = eQTL Catalogue chrC_POS_REF_ALT)
  rsid           from the meta-analysis rows uploaded to the Workbench, else the SNP of s01_prepare_inputs.py
  CHR, POS_hg38, POS_hg19 (s01_prepare_inputs.py output of the same meta; NA if the variant has no hg19 position)
  A1, A2         as in the Workbench export; z refers to A1
  z, prior, PIP  region-level (PIP = over all effects)
  alpha, lbf     single-effect posterior and log Bayes factor of this effect
  alpha_uniform  softmax(lbf) over the region's variants: the effect's posterior under a uniform prior (for coloc)
  in_cs          member of the 95 % credible set (rebuilt from alpha)

Outputs (results/finemapping/<name>/v2/):
  <name>.s17w.signals.tsv.gz
  s17w_flames_in/<signal file>.cred   FLAMES credible-set files (header cred1/prob1; CHR:BP_hg19:A1:A2, alpha;
                                      credible-set variants only), and s17w_flames_in/indexfile.txt
Usage: python3 analysis/04_finemapping_gene_mapping/s17w_signals.py
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from finemap_credible_sets import id_key, rsid_map, trim  # noqa: E402

R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
WORK = os.environ.get("FM_WORK", os.path.expanduser("work/finemapping"))
NAMES = {"EUR": "AoU_PAU2_AUD_EUR", "AFR": "AoU_PAU2_AUD_AFR", "EAS": "AoU_PAU2_AUD_EAS"}
EXPECTED = {"EUR": 97, "AFR": 3, "EAS": 2}


def s1_positions(name, chroms):
    """hg38 key (chr:pos:sorted trimmed alleles) -> (hg19 POS, S1 SNP) from the S1 standardised sumstats."""
    out = {}
    for ch in pd.read_csv(f"{WORK}/{name}/s01/{name}.std.tsv.gz", sep="\t", usecols=["SNP", "CHR", "POS", "POS_hg38", "A1", "A2"],
                          dtype={"CHR": str}, chunksize=2_000_000):
        ch = ch[ch["CHR"].isin(chroms) & ch["POS_hg38"].notna()]
        for snp, c, p19, p38, a1, a2 in zip(ch["SNP"], ch["CHR"], ch["POS"], ch["POS_hg38"], ch["A1"], ch["A2"]):
            out[f"{c}:{int(p38)}:{':'.join(sorted(trim(str(a1).upper(), str(a2).upper())))}"] = (int(p19), snp)
    return out


def main():
    rep = pd.read_csv(f"{R}/S17W_credible_sets_reported.tsv", sep="\t")
    ok = True
    for anc, name in NAMES.items():
        d = f"{R}/{name}/v2"
        r = rep[rep["ancestry"] == anc]
        assert len(r) == EXPECTED[anc], (anc, len(r))
        al = pd.read_csv(f"{d}/{name}.s17w.alpha.tsv.gz", sep="\t")
        pip = pd.read_csv(f"{d}/{name}.s17w.pip.tsv.gz", sep="\t")
        regions = set(r["region_id"])
        al = al[al["region_id"].isin(regions)]
        pip = pip[pip["region_id"].isin(regions)].set_index(["region_id", "ID"])
        chroms = {i.split(":")[0].replace("chr", "") for i in al["ID"]}
        pos = s1_positions(name, chroms)
        rs = rsid_map(anc.lower())

        rows = []
        for _, c in r.iterrows():
            a = al[(al["region_id"] == c["region_id"]) & (al["cs"] == c["cs"])].copy()
            a = a.sort_values("alpha", ascending=False).reset_index(drop=True)
            k = int(np.searchsorted(a["alpha"].cumsum().values, 0.95) + 1)
            a["in_cs"] = a.index < k
            lbf = a["lbf"].values
            a["alpha_uniform"] = np.exp(lbf - lbf.max()) / np.exp(lbf - lbf.max()).sum()
            if k != int(c["size"]):
                # rounding of the exported alpha at the 0.95 boundary (EUR R069: cumulative 0.94999 at 33); the reported
                # table's 'variants' column uses the alpha rebuild too, so membership stays consistent with it
                print(f"  NOTE {anc} {c['region_id']} {c['cs']}: {k} members from alpha vs exported size {c['size']}")
            a["signal_id"] = f"{anc}:{c['region_id']}:{c['cs']}"
            rows.append(a)
        s = pd.concat(rows, ignore_index=True)
        s["CHR"] = s["ID"].str.split(":").str[0].str.replace("chr", "")
        s["POS_hg38"] = s["BP"].astype(int)
        keys = [id_key(i) for i in s["ID"]]
        s["POS_hg19"] = pd.array([pos.get(k_, (pd.NA, None))[0] for k_ in keys], dtype="Int64")
        s1snp = [pos.get(k_, (None, ""))[1] for k_ in keys]
        s["rsid"] = [rs.get(k_) or (x if str(x).startswith("rs") else "") for k_, x in zip(keys, s1snp)]
        p = pip.loc[list(zip(s["region_id"], s["ID"]))]
        s["z"] = p["z"].values
        s["prior"] = p["prior"].values
        s["PIP"] = p["PIP"].values
        s["ancestry"] = anc
        s = s[["signal_id", "ancestry", "region_id", "cs", "ID", "rsid", "CHR", "POS_hg38", "POS_hg19", "A1", "A2", "z",
               "prior", "PIP", "alpha", "lbf", "alpha_uniform", "in_cs"]]
        s.to_csv(f"{d}/{name}.s17w.signals.tsv.gz", sep="\t", index=False, float_format="%.6g")

        # FLAMES inputs: credible-set variants, hg19 CHR:BP:A1:A2, alpha
        fd = f"{d}/s17w_flames_in"
        os.makedirs(fd, exist_ok=True)
        idx = []
        for sid, g in s[s["in_cs"]].groupby("signal_id", sort=False):
            miss = g["POS_hg19"].isna().sum()
            g = g[g["POS_hg19"].notna()]
            fn = sid.replace(":", "_") + ".cred"
            pd.DataFrame({"cred1": [f"{c_}:{p_}:{a1}:{a2}" for c_, p_, a1, a2 in zip(g["CHR"], g["POS_hg19"], g["A1"], g["A2"])],
                          "prob1": g["alpha"].round(6)}).to_csv(f"{fd}/{fn}", sep="\t", index=False)
            idx.append({"Filename": f"{fd}/{fn}", "Annotfiles": f"{d}/s17w_flames_annot/FLAMES_annotated_{fn.replace('.cred', '.txt')}",
                        "signal_id": sid, "n_cs": len(g) + miss, "n_no_hg19": miss})
        pd.DataFrame(idx).to_csv(f"{fd}/indexfile.txt", sep="\t", index=False)

        # checks
        cs = s[s["in_cs"]]
        mass = cs.groupby("signal_id")["alpha"].sum()
        n_sig = s["signal_id"].nunique()
        print(f"{anc}: {n_sig} signals (expected {EXPECTED[anc]}), {len(s):,} signal x variant rows, {len(cs):,} credible-set "
              f"variants; alpha mass over members min {mass.min():.4f}; rsID missing {int((cs['rsid'] == '').sum())}, "
              f"hg19 missing {int(cs['POS_hg19'].isna().sum())} (credible-set variants)")
        if n_sig != EXPECTED[anc] or (mass < 0.95 - 1e-4).any():
            ok = False
        # rsID agreement with the reported table (its 'variants' column lists rsIDs, or IDs where no rsID)
        for _, c in r.iterrows():
            sid = f"{anc}:{c['region_id']}:{c['cs']}"
            mine = set((x or i) for x, i in zip(cs.loc[cs["signal_id"] == sid, "rsid"], cs.loc[cs["signal_id"] == sid, "ID"]))
            if mine != set(c["variants"].split(",")):
                print(f"  WARNING {sid}: members differ from the reported table")
                ok = False
    print("all checks passed" if ok else "CHECKS FAILED")


if __name__ == "__main__":
    main()
