#!/usr/bin/env python3
"""
Evaluate AUD polygenic scores in All of Us target groups with the PGC-MDD 2025 metrics (Cell 188:640, STAR Methods
"Out of sample prediction" and "PGS association in participants with non-European ancestry"). Runs on the Workbench.

Per ancestry group x phenotype x score column:
  * PGS = sum of the per-chromosome plink2 score sums, standardised so that controls have mean 0 and SD 1.
  * OR per SD, 95 % CI, P:   logistic  case ~ PGS + PC1-10
  * AUC:                     PGS alone (logistic model without PCs; AUC is rank-based, so the same as the PGS itself)
  * Nagelkerke R2:           NK(case ~ PCs + PGS) - NK(case ~ PCs)
  * r2l (liability R2):      Lee et al. 2012 transform of the linear-model R2 (0/1 outcome), full (PCs + PGS) minus
                             null (PCs), for each population prevalence K given; 95 % CI and SE from --boot bootstrap
                             resamples of individuals (100, as PGC-MDD)
  * OR decile 10 vs 1, decile 10 vs median (deciles 5-6), centile 100 vs 1: logistic case ~ group indicator + PCs,
    restricted to the two groups compared; reported only when every compared group has >= 20 cases and >= 20 controls
    (AoU dissemination rule and stability).
No per-group counts other than total cases / controls (all >= 20) are written.

Inputs:
  --scores-dir  directory with plink2 outputs prs_chr<c>_<anc>.sscore (cols=scoresums)
  --targets     TSV per ancestry, prs_target_<anc>.tsv: IID, AUD, AUD_inout, PC1..PC10 (made in workbench notebook 11)
Outputs: <out>.all.tsv (every score column), <out>.best_pt.tsv (best P+T threshold per group/phenotype/training/arm,
         chosen by r2l at the first K, as PGC-MDD reported the optimal threshold), <out>.log
Usage: python3 aou_prs_eval.py --scores-dir scores/ --targets-dir targets/ --out prs_eval --K 0.103 0.2 0.3
"""
import argparse
import glob
import os
import re

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import norm, rankdata

PCS = [f"PC{i}" for i in range(1, 11)]
MIN_CELL = 20


def lee_r2l(r2, K, P):
    """Lee, Goddard, Wray, Visscher 2012 Genet Epidemiol 36:214, observed (linear, 0/1) R2 -> liability R2."""
    t = norm.isf(K)
    z = norm.pdf(t)
    i = z / K
    C = K * (1 - K) / z ** 2 * K * (1 - K) / (P * (1 - P))
    theta = i * (P - K) / (1 - K) * (i * (P - K) / (1 - K) - t)
    return r2 * C / (1 + r2 * theta * C)


def r2_lin(y, X):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    return 1 - res @ res / ((y - y.mean()) @ (y - y.mean()))


def nagelkerke(ll_model, ll_int, n):
    return (1 - np.exp(2 / n * (ll_int - ll_model))) / (1 - np.exp(2 / n * ll_int))


def auc(y, s):
    r = rankdata(s)
    n1 = y.sum()
    n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def group_or(y, grp, pcs, a_mask, b_mask):
    """OR (group a vs group b) from logistic case ~ indicator + PCs within a | b."""
    m = a_mask | b_mask
    ya = y[a_mask]
    yb = y[b_mask]
    if min(ya.sum(), len(ya) - ya.sum(), yb.sum(), len(yb) - yb.sum()) < MIN_CELL:
        return (np.nan, np.nan, np.nan)
    X = sm.add_constant(np.column_stack([a_mask[m].astype(float), pcs[m]]))
    f = sm.Logit(y[m], X).fit(disp=0)
    b, se = f.params[1], f.bse[1]
    return (np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se))


def evaluate(y, s, pcs, Ks, nboot, rng):
    ctrl = s[y == 0]
    z = (s - ctrl.mean()) / ctrl.std(ddof=1)
    n = len(y)
    P = y.mean()
    X0 = sm.add_constant(pcs)
    X1 = np.column_stack([X0, z])
    f1 = sm.Logit(y, X1).fit(disp=0)
    f0 = sm.Logit(y, X0).fit(disp=0)
    ll_int = n * (P * np.log(P) + (1 - P) * np.log(1 - P))
    out = dict(OR_SD=np.exp(f1.params[-1]), OR_SD_L95=np.exp(f1.params[-1] - 1.96 * f1.bse[-1]),
               OR_SD_U95=np.exp(f1.params[-1] + 1.96 * f1.bse[-1]), P=f1.pvalues[-1],
               LOG10P=-(norm.logsf(abs(f1.tvalues[-1])) + np.log(2)) / np.log(10), AUC=auc(y, z),
               NKr2=nagelkerke(f1.llf, ll_int, n) - nagelkerke(f0.llf, ll_int, n))
    r2o = r2_lin(y, X1) - r2_lin(y, X0)
    out["r2_obs"] = r2o
    boots = []
    for _ in range(nboot):
        idx = rng.integers(0, n, n)
        yb = y[idx]
        boots.append((r2_lin(yb, X1[idx]), r2_lin(yb, X0[idx]), yb.mean()))
    boots = np.array(boots)
    for K in Ks:
        r2l = lee_r2l(r2_lin(y, X1), K, P) - lee_r2l(r2_lin(y, X0), K, P)
        tag = f"r2l_K{K:g}"
        out[tag] = r2l
        if nboot:
            bl = lee_r2l(boots[:, 0], K, boots[:, 2]) - lee_r2l(boots[:, 1], K, boots[:, 2])
            out[tag + "_SE"] = bl.std(ddof=1)
            out[tag + "_L95"], out[tag + "_U95"] = np.percentile(bl, [2.5, 97.5])
    dec = pd.qcut(z, 10, labels=False, duplicates="drop")
    cen = pd.qcut(z, 100, labels=False, duplicates="drop")
    for name, a_m, b_m in (("ORD10", dec == 9, dec == 0), ("ORD10med", dec == 9, np.isin(dec, [4, 5])),
                           ("ORC100", cen == 99, cen == 0)):
        o, l, u = group_or(y, None, pcs, a_m, b_m)
        out[name], out[name + "_L95"], out[name + "_U95"] = o, l, u
    return out


def parse_col(c):
    """<train>_<method>[_<pt>] -> (train, method, arm, pt)."""
    m = re.match(r"^(EUR|MULTI)_PT(EUR|CROSS)_(.+)_SUM$", c)
    if m:
        return m.group(1), "P+T", m.group(2), float(m.group(3))
    m = re.match(r"^(EUR|MULTI)_(SBayesR|SBayesRC|COJO)_SUM$", c)
    if m:
        return m.group(1), m.group(2), "EUR", np.nan
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores-dir", required=True)
    ap.add_argument("--targets-dir", required=True)
    ap.add_argument("--ancestries", nargs="+", default=["eur", "afr", "amr", "eas"])
    ap.add_argument("--phenos", nargs="+", default=["AUD", "AUD_inout"])
    ap.add_argument("--K", nargs="+", type=float, default=[0.103, 0.2, 0.3])
    ap.add_argument("--boot", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261104)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    rows, log = [], []
    for anc in a.ancestries:
        files = sorted(glob.glob(os.path.join(a.scores_dir, f"prs_chr*_{anc}.sscore")))
        chroms = sorted(int(re.search(r"chr(\d+)_", f).group(1)) for f in files)
        if chroms != list(range(1, 23)):
            raise SystemExit(f"{anc}: score files for chromosomes {chroms}; need 1-22")
        tot = None
        for f in files:
            d = pd.read_csv(f, sep="\t").rename(columns={"#IID": "IID", "#FID": "FID"})
            d = d.set_index("IID")[[c for c in d.columns if c.endswith("_SUM") and parse_col(c)]]
            tot = d if tot is None else tot.add(d, fill_value=0)
        t = pd.read_csv(os.path.join(a.targets_dir, f"prs_target_{anc}.tsv"), sep="\t").set_index("IID")
        t = t.join(tot, how="inner")
        log.append(f"{anc}: {len(t):,} target individuals with scores; {tot.shape[1]} score columns")
        for ph in a.phenos:
            tp = t[t[ph].notna()]
            y = tp[ph].astype(int).to_numpy()
            pcs = tp[PCS].to_numpy(float)
            log.append(f"  {ph}: {int(y.sum()):,} cases, {int((1 - y).sum()):,} controls")
            for c in tot.columns:
                s = tp[c].to_numpy(float)
                if np.nanstd(s) == 0:
                    continue
                train, meth, arm, pt = parse_col(c)
                r = dict(ancestry=anc.upper(), pheno=ph, train=train, method=meth, arm=arm, pt=pt, score=c[:-4],
                         n_case=int(y.sum()), n_control=int((1 - y).sum()), case_frac=y.mean())
                r.update(evaluate(y, s, pcs, a.K, a.boot, rng))
                rows.append(r)
            print(log[-1], flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(a.out + ".all.tsv", sep="\t", index=False, float_format="%.6g")
    k0 = f"r2l_K{a.K[0]:g}"
    pt = res[res["method"] == "P+T"]
    best = pt.loc[pt.groupby(["ancestry", "pheno", "train", "arm"])[k0].idxmax()]
    best.to_csv(a.out + ".best_pt.tsv", sep="\t", index=False, float_format="%.6g")
    open(a.out + ".log", "w").write("\n".join(log) + "\n")
    print(f"wrote {a.out}.all.tsv ({len(res)} rows) and {a.out}.best_pt.tsv")


if __name__ == "__main__":
    main()
