#!/usr/bin/env python3
"""
REMETA x Meta-SAIGE: calibration, agreement and the significance call of the cross-ancestry rare-variant meta-analysis
(EUR + AFR + AMR + EAS; AUD and AUD_inout = AUD-R).

Everything is read from the collect outputs (remeta_collect.py, meta_saige_collect.py); slide_numbers.json holds the
summary counts.

Rules:
  * A gene is significant only if BOTH methods call it.
      REMETA: burden (ADD) P < 6.7e-7 or SKAT/SKAT-O/ACAT-V P < 2.5e-7, functional mask, >= 5 case alleles.
      Meta-SAIGE: SKAT-O P < 2.5e-7, functional mask (its output has total MAC only, no case count).
  * REMETA's singleton bin is EXCLUDED from the call: Meta-SAIGE has no singleton bin, and REMETA's singleton bin is
    miscalibrated (synonymous S-shaped QQ). The singleton-bin hits are reported separately (singleton_hits_*.tsv).
  * Comparisons use the chromosomes both methods have; the Manhattan plots show each method's own chromosomes.

Inputs (defaults): results/gene_based/remeta/remeta_<ph>_all.tsv.gz and
results/gene_based/meta_saige/meta_saige_<ph>_{all,cauchy}.tsv.gz.
Outputs: <out>/tables/*.tsv (counts 1-20 written "<=20"), <out>/figs/*.png, <out>/slide_numbers.json.
"""
import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import chi2, pearsonr, spearmanr

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../workbench/scripts"))
from gene_based_meta import cauchy
from saige_gene_qc import mask_counts

BURDEN_P, JOINT_P = 6.7e-7, 2.5e-7
MIN_CASE_AC = 5
SUGGESTIVE = 1e-5
FUNCTIONAL = ["lof", "splice_ai", "missense", "revel", "indel", "all"]
MASK_LABEL = {"lof": "LoF", "splice_ai": "SpliceAI", "missense": "Missense", "revel": "REVEL", "indel": "Indel",
              "all": "All", "synonymous": "Synonymous"}
BIN_LABEL = {"singleton": "singleton", "0.0001": "0.01 %", "0.001": "0.1 %", "0.01": "1 %"}
TEST_LABEL = {"ADD": "burden", "ADD-SKAT": "SKAT", "ADD-SKATO": "SKAT-O", "ADD-ACATV": "ACAT-V", "SKATO": "SKAT-O"}
PH_LABEL = {"AUD": "AUD", "AUD_inout": "AUD-R"}
# GRCh38 chromosome lengths (fixed x axis: chromosomes not yet run show as gaps)
CHR_LEN = [248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636, 138394717,
           133797422, 135086622, 133275309, 114364328, 107043718, 101991189, 90338345, 83257441, 80373285, 58617616,
           64444167, 46709983, 50818468]

INK, INK2, MUTED, GRID = "#17233a", "#52514e", "#8a8984", "#e6e4de"
C_FUNC, C_SYN = "#2a78d6", "#eb6834"
# Manhattan colours (as analysis/08_figures/manhattan_plots.R): odd chromosomes sky blue, even chromosomes light orange.
MANHATTAN_COLORS = ("#4b9dba", "#f19b57")
plt.rcParams.update({"font.family": "sans-serif", "font.size": 11, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.titleweight": "bold",
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.facecolor": "white"})


def bin_str(b):
    s = str(b)
    try:
        return {1e-4: "0.0001", 1e-3: "0.001", 1e-2: "0.01"}[round(float(s), 6)]
    except (ValueError, KeyError):
        return s


def lam(p, q):
    p = np.asarray(p, float)
    p = p[np.isfinite(p) & (p > 0)]
    if len(p) < 10 / q:
        return np.nan
    return chi2.isf(np.quantile(p, q), 1) / chi2.isf(q, 1)


def load(ph, remeta_dir, ms_dir):
    r = pd.read_csv(f"{remeta_dir}/remeta_{ph}_all.tsv.gz", sep="\t",
                    usecols=["CHROM", "GENPOS", "gene", "symbol", "mask", "bin", "TEST", "P", "BETA", "direction",
                             "n_var", "case_ac"], dtype={"bin": str})
    r["bin"] = r["bin"].map(bin_str)
    r["CHROM"] = pd.to_numeric(r["CHROM"], errors="coerce")
    m = pd.read_csv(f"{ms_dir}/meta_saige_{ph}_all.tsv.gz", sep="\t", dtype={"bin": str})
    m["bin"] = m["bin"].map(bin_str)
    m = m.rename(columns={"CHR": "CHROM"})
    mc = pd.read_csv(f"{ms_dir}/meta_saige_{ph}_cauchy.tsv.gz", sep="\t").rename(columns={"CHR": "CHROM"})
    pos = r.groupby("gene")[["CHROM", "GENPOS", "symbol"]].first()
    m = m.drop(columns=["symbol"], errors="ignore").join(pos[["GENPOS", "symbol"]], on="gene")
    mc = mc.drop(columns=["symbol"], errors="ignore").join(pos[["GENPOS", "symbol"]], on="gene")
    for d in (m, mc):
        d["symbol"] = d["symbol"].fillna(d["gene"])
    return r, m, mc


def remeta_gene_table(r):
    """Per gene: best non-singleton functional row (any test) and the Cauchy over those rows."""
    f = r[r["mask"].isin(FUNCTIONAL) & (r["bin"] != "singleton") & r["P"].notna()]
    best = f.loc[f.groupby("gene")["P"].idxmin()].set_index("gene")
    cct = f.groupby("gene")["P"].apply(lambda p: cauchy(p.values, np.ones(len(p))))
    out = best[["CHROM", "GENPOS", "symbol", "mask", "bin", "TEST", "P", "case_ac", "direction"]].add_prefix("remeta_")
    out = out.rename(columns={"remeta_CHROM": "CHROM", "remeta_GENPOS": "GENPOS", "remeta_symbol": "symbol"})
    out["remeta_cauchy"] = cct
    out["symbol"] = out["symbol"].fillna(pd.Series(out.index, index=out.index))
    return out


def ms_gene_table(m, mc):
    f = m[m["mask"].isin(FUNCTIONAL) & m["P"].notna()]
    best = f.loc[f.groupby("gene")["P"].idxmin()].set_index("gene")
    out = best[["mask", "bin", "P", "mac", "n_rare"]].add_prefix("ms_")
    out["ms_cauchy"] = mc.set_index("gene")["P"]
    return out


def significance(r, m):
    """Rows meeting each method's rule (functional masks; REMETA singleton bin excluded)."""
    rf = r[r["mask"].isin(FUNCTIONAL) & (r["bin"] != "singleton")]
    thr = np.where(rf["TEST"] == "ADD", BURDEN_P, JOINT_P)
    r_sig = rf[(rf["P"] < thr) & (rf["case_ac"] >= MIN_CASE_AC)]
    mf = m[m["mask"].isin(FUNCTIONAL)]
    m_sig = mf[mf["P"] < JOINT_P]
    return r_sig, m_sig


def singleton_hits(r, m):
    s = r[(r["bin"] == "singleton") & r["mask"].isin(FUNCTIONAL) & (r["P"] < BURDEN_P)].copy()
    if s.empty:
        return s
    same = m[m["bin"] == "0.0001"].set_index(["gene", "mask"])["P"]
    s["ms_same_mask_0.01pct"] = [same.get((g, k), np.nan) for g, k in zip(s["gene"], s["mask"])]
    mf = m[m["mask"].isin(FUNCTIONAL)]
    best = mf.loc[mf.groupby("gene")["P"].idxmin()].set_index("gene")
    s["ms_best_P"] = s["gene"].map(best["P"])
    s["ms_best_row"] = s["gene"].map(best["mask"].map(MASK_LABEL) + " " + best["bin"].map(BIN_LABEL))
    nxt = r[(r["bin"] == "0.0001") & (r["TEST"] == "ADD")].set_index(["gene", "mask"])["P"]
    s["remeta_same_mask_0.01pct"] = [nxt.get((g, k), np.nan) for g, k in zip(s["gene"], s["mask"])]
    s["enough_case_alleles"] = s["case_ac"] >= MIN_CASE_AC
    return s.sort_values("P")


def calibration(r, m):
    rows = []
    for method, d, tests in [("REMETA", r, ["ADD", "ADD-SKATO"]), ("Meta-SAIGE", m, ["SKATO"])]:
        for t in tests:
            for b in ["singleton", "0.0001", "0.001", "0.01"]:
                g = d[(d["TEST"] == t) & (d["bin"] == b)]
                if g.empty:
                    continue
                for cls, gg in [("synonymous", g[g["mask"] == "synonymous"]),
                                ("functional", g[g["mask"].isin(FUNCTIONAL)])]:
                    rows.append(dict(method=method, test=TEST_LABEL[t], bin=BIN_LABEL[b], masks=cls, n=len(gg),
                                     lambda_median=lam(gg["P"], 0.5), lambda_1pct=lam(gg["P"], 0.01),
                                     lambda_01pct=lam(gg["P"], 0.001)))
    return pd.DataFrame(rows)


def agreement(r, m, gr, gm):
    """SKAT-O at the 1 % bin, same gene x mask; plus gene-level Cauchy and best P."""
    a = r[(r["TEST"] == "ADD-SKATO") & (r["bin"] == "0.01")][["gene", "mask", "P"]]
    b = m[m["bin"] == "0.01"][["gene", "mask", "P"]]
    x = a.merge(b, on=["gene", "mask"], suffixes=("_remeta", "_ms"))
    x = x[(x["P_remeta"] > 0) & (x["P_ms"] > 0)]
    x["lp_remeta"], x["lp_ms"] = -np.log10(x["P_remeta"]), -np.log10(x["P_ms"])
    rows = []
    for mk, g in list(x.groupby("mask")) + [("functional (pooled)", x[x["mask"].isin(FUNCTIONAL)])]:
        rows.append(dict(comparison="SKAT-O 1 %", mask=MASK_LABEL.get(mk, mk), n=len(g),
                         pearson_r=pearsonr(g["lp_remeta"], g["lp_ms"])[0],
                         spearman_r=spearmanr(g["lp_remeta"], g["lp_ms"])[0],
                         median_abs_diff=np.median(np.abs(g["lp_remeta"] - g["lp_ms"])),
                         both_p_lt_1e3=int(((g["P_remeta"] < 1e-3) & (g["P_ms"] < 1e-3)).sum()),
                         remeta_p_lt_1e3=int((g["P_remeta"] < 1e-3).sum()), ms_p_lt_1e3=int((g["P_ms"] < 1e-3).sum())))
    gg = gr.join(gm, how="inner")
    for lab, c1, c2 in [("gene Cauchy", "remeta_cauchy", "ms_cauchy"), ("gene best row", "remeta_P", "ms_P")]:
        g = gg[(gg[c1] > 0) & (gg[c2] > 0)]
        l1, l2 = -np.log10(g[c1]), -np.log10(g[c2])
        rows.append(dict(comparison=lab, mask="functional", n=len(g), pearson_r=pearsonr(l1, l2)[0],
                         spearman_r=spearmanr(l1, l2)[0], median_abs_diff=np.median(np.abs(l1 - l2)),
                         both_p_lt_1e3=int(((g[c1] < 1e-3) & (g[c2] < 1e-3)).sum()),
                         remeta_p_lt_1e3=int((g[c1] < 1e-3).sum()), ms_p_lt_1e3=int((g[c2] < 1e-3).sum())))
    return pd.DataFrame(rows), x, gg


def method_summary(r, m, ph):
    """One row per method on its own chromosomes (Supplementary Table 17): no carrier counts."""
    rows = []
    rn = r[r["bin"] != "singleton"]
    rf = rn[rn["mask"].isin(FUNCTIONAL)]
    r_sig, m_sig = significance(r, m)
    rs = r[(r["bin"] == "singleton") & r["mask"].isin(FUNCTIONAL) & (r["P"] < BURDEN_P)]
    for name, d, f, sig, tests in [("REMETA", rn, rf, r_sig, ["ADD", "ADD-SKATO"]), ("Meta-SAIGE", m, m[m["mask"].isin(FUNCTIONAL)], m_sig, ["SKATO"])]:
        best = f.loc[f["P"].idxmin()]
        thr = np.where(d["TEST"] == "ADD", BURDEN_P, JOINT_P)
        syn_sig = int(((d["mask"] == "synonymous") & (d["P"] < thr)).sum())
        row = dict(method=name, group="EUR+AFR+AMR+EAS", phenotype=PH_LABEL[ph],
                   chromosomes=len(d["CHROM"].dropna().unique()), genes=int(f["gene"].nunique()), test_rows=len(d),
                   **{"rows_P_lt_1e-4": int((d["P"] < 1e-4).sum())},
                   rows_passing_threshold=int(len(sig)), of_which_synonymous=syn_sig,
                   smallest_P=float(best["P"]), smallest_P_gene=best["symbol"],
                   smallest_P_mask_bin_test=f"{MASK_LABEL[best['mask']]} {BIN_LABEL[best['bin']]} {TEST_LABEL[best['TEST']]}")
        for t in tests:
            for b in ["0.0001", "0.001", "0.01"]:
                g = d[(d["TEST"] == t) & (d["bin"] == b) & (d["mask"] == "synonymous")]["P"]
                if len(g) and not (t == "ADD-SKATO" and b != "0.01"):
                    row[f"syn_{TEST_LABEL[t].replace('-', '')}_lambda_median/q0.01_aaf{b}"] = \
                        f"{lam(g, 0.5):.2f}/{lam(g, 0.01):.2f}"
        row["note"] = (f"singleton bin excluded from the call: {len(rs)} functional singleton-bin burden rows below 6.7e-7 "
                       f"({', '.join(sorted(rs['symbol'].unique()))}); burden in 4 bins, SKAT/SKAT-O/ACAT-V at 1 %"
                       if name == "REMETA" and len(rs) else
                       "REMETA singleton bin excluded; burden in 4 bins, SKAT/SKAT-O/ACAT-V at 1 %" if name == "REMETA"
                       else "SKAT-O at 0.01 / 0.1 / 1 %; ultra-rare variants collapsed; one-variant LD files padded")
        rows.append(row)
    out = pd.DataFrame(rows)
    lam_cols = sorted([c for c in out if c.startswith("syn_")], key=lambda c: ("SKATO" in c, float(c.split("aaf")[1])))
    return out[[c for c in out if not c.startswith("syn_") and c != "note"] + lam_cols + ["note"]]


# ---------------------------------------------------------------- figures
def chrom_offsets():
    off = np.concatenate([[0], np.cumsum(CHR_LEN)[:-1]])
    return {c + 1: o for c, o in enumerate(off)}, sum(CHR_LEN)


def fig_miami(gr, gm, chroms_ms, ph, path):
    off, total = chrom_offsets()
    fig, axes = plt.subplots(2, 1, figsize=(12, 5.8), sharex=True, gridspec_kw=dict(hspace=0.22))
    panels = [(axes[0], gr.dropna(subset=["CHROM", "GENPOS"]), "remeta_P", MANHATTAN_COLORS, "REMETA",
               "best functional row (burden, SKAT, SKAT-O, ACAT-V; singleton bin excluded)"),
              (axes[1], gm.dropna(subset=["CHROM", "GENPOS"]), "ms_P", MANHATTAN_COLORS, "Meta-SAIGE",
               "best functional SKAT-O row")]
    ymax = 1
    for ax, d, col, cols, name, what in panels:
        d = d[d[col] > 0]
        x = d["CHROM"].astype(int).map(off) + d["GENPOS"]
        lp = -np.log10(d[col])
        ymax = max(ymax, lp.max())
        ax.scatter(x, lp, s=5, c=np.where(d["CHROM"].astype(int) % 2, cols[0], cols[1]), linewidths=0, rasterized=True)
        top = d.assign(x=x, lp=lp).sort_values(col).head(6)
        top = top[top[col] < SUGGESTIVE].sort_values("x")
        last_x, k = -np.inf, 0
        for _, t in top.iterrows():          # stagger labels of neighbouring genes
            k = k + 1 if t["x"] - last_x < total * 0.06 else 0
            last_x = t["x"]
            up = (k % 2 == 0) == (ax is axes[0])      # neighbours alternate above / below their point
            ax.annotate(t["symbol"], (t["x"], t["lp"]), xytext=(4, 3 if up else -3), textcoords="offset points",
                        fontsize=9, fontstyle="italic", color=INK, va="bottom" if up else "top")
        ax.set_title(f"{name}: {len(d):,} genes, {what}", loc="left", fontsize=10, color=INK2,
                     fontweight="normal", pad=4)
    lim = max(ymax, -np.log10(JOINT_P)) * 1.12
    for ax in axes:
        ax.set_ylim(0, lim)
        ax.axhline(-np.log10(JOINT_P), color=INK2, ls="--", lw=1)
        ax.axhline(-np.log10(BURDEN_P), color=MUTED, ls=":", lw=1)
        ax.set_ylabel("−log10 P")
    axes[1].invert_yaxis()
    for ax in axes:   # threshold labels in the right margin
        ax.text(total * 1.005, -np.log10(JOINT_P), "2.5e-7", ha="left", va="center", fontsize=9, color=INK2,
                clip_on=False)
        ax.text(total * 1.005, -np.log10(BURDEN_P) - 0.25, "6.7e-7", ha="left",
                va="center", fontsize=9, color=MUTED, clip_on=False)
    pending = [c for c in range(1, 23) if c not in chroms_ms]
    for c in pending:
        axes[1].axvspan(off[c], off[c] + CHR_LEN[c - 1], color=GRID, alpha=0.7, lw=0)
        axes[1].text(off[c] + CHR_LEN[c - 1] / 2, lim * 0.5, "pending", rotation=90, ha="center", va="center",
                     fontsize=9, color=MUTED)
    mids = [off[c] + CHR_LEN[c - 1] / 2 for c in range(1, 23)]
    axes[1].set_xticks(mids)
    axes[1].set_xticklabels([str(c) if c < 17 or c % 2 else "" for c in range(1, 23)], fontsize=9)
    axes[1].set_xlim(0, total)
    axes[1].set_xlabel("Chromosome")
    fig.suptitle(f"{PH_LABEL[ph]}: cross-ancestry gene tests (EUR + AFR + AMR + EAS)", x=0.01, ha="left",
                 fontsize=12, fontweight="bold")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def qq_ax(ax, groups, title):
    for lab, p, color in groups:
        p = np.sort(np.asarray(p, float)[np.isfinite(p) & (p > 0)])
        if len(p) == 0:
            continue
        e = (np.arange(1, len(p) + 1) - 0.5) / len(p)
        l = lam(p, 0.5)
        ax.scatter(-np.log10(e), -np.log10(p), s=6, color=color, linewidths=0, rasterized=True,
                   label=f"{lab}: λ {l:.2f} (n = {len(p):,})")
    hi = ax.get_xlim()[1]
    ax.plot([0, hi], [0, hi], color=MUTED, lw=1)
    ax.set_xlabel("Expected −log10 P")
    ax.set_ylabel("Observed −log10 P")
    ax.set_title(title, loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc="upper left", markerscale=2)


def fig_qq(r, m, ph, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
    rr = r[(r["bin"] != "singleton") & (r["TEST"].isin(["ADD", "ADD-SKATO"]))]
    qq_ax(axes[0], [("Functional masks", rr.loc[rr["mask"].isin(FUNCTIONAL), "P"], C_FUNC),
                    ("Synonymous (null)", rr.loc[rr["mask"] == "synonymous", "P"], C_SYN)],
          "REMETA: burden 0.01–1 % + SKAT-O 1 %")
    qq_ax(axes[1], [("Functional masks", m.loc[m["mask"].isin(FUNCTIONAL), "P"], C_FUNC),
                    ("Synonymous (null)", m.loc[m["mask"] == "synonymous", "P"], C_SYN)],
          "Meta-SAIGE: SKAT-O 0.01–1 %")
    axes[1].set_ylabel("")
    fig.suptitle(f"{PH_LABEL[ph]}: calibration (λ = median χ² ratio)", x=0.01, ha="left", fontsize=12,
                 fontweight="bold")
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def fig_scatter(x, gg, agr, ph, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    syn = x["mask"] == "synonymous"
    ax = axes[0]
    ax.scatter(x.loc[~syn, "lp_ms"], x.loc[~syn, "lp_remeta"], s=4, color=C_FUNC, alpha=0.5, linewidths=0,
               rasterized=True)
    ax.scatter(x.loc[syn, "lp_ms"], x.loc[syn, "lp_remeta"], s=4, color=C_SYN, alpha=0.5, linewidths=0,
               rasterized=True)
    r_f = agr.loc[(agr["comparison"] == "SKAT-O 1 %") & (agr["mask"] == "functional (pooled)"), "pearson_r"].iloc[0]
    r_s = agr.loc[(agr["comparison"] == "SKAT-O 1 %") & (agr["mask"] == "Synonymous"), "pearson_r"].iloc[0]
    ax.set_title(f"SKAT-O, 1 % bin, same gene × mask ({len(x):,} rows)", loc="left", fontsize=11)
    ax.legend(handles=[Line2D([], [], ls="", marker="o", color=C_FUNC, label=f"Functional masks: r = {r_f:.2f}"),
                       Line2D([], [], ls="", marker="o", color=C_SYN, label=f"Synonymous: r = {r_s:.2f}")],
              frameon=False, fontsize=9, loc="upper left")
    ax = axes[1]
    g = gg[(gg["remeta_cauchy"] > 0) & (gg["ms_cauchy"] > 0)]
    l1, l2 = -np.log10(g["remeta_cauchy"]), -np.log10(g["ms_cauchy"])
    ax.scatter(l2, l1, s=4, color=INK2, alpha=0.5, linewidths=0, rasterized=True)
    r_c = agr.loc[agr["comparison"] == "gene Cauchy", "pearson_r"].iloc[0]
    ax.set_title(f"Gene-level Cauchy, functional masks ({len(g):,} genes)", loc="left", fontsize=11)
    ax.text(0.97, 0.03, f"r = {r_c:.2f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
    for t in g.assign(m=np.maximum(l1, l2)).sort_values("m", ascending=False).head(5).itertuples():
        ax.annotate(t.symbol, (-np.log10(t.ms_cauchy), -np.log10(t.remeta_cauchy)), xytext=(4, 2),
                    textcoords="offset points", fontsize=9, fontstyle="italic")
    for ax in axes:
        hi = max(ax.get_xlim()[1], ax.get_ylim()[1])
        ax.plot([0, hi], [0, hi], color=MUTED, lw=1)
        ax.set_xlim(0, hi)
        ax.set_ylim(0, hi)
        ax.set_xlabel("Meta-SAIGE −log10 P")
        ax.set_ylabel("REMETA −log10 P")
    fig.suptitle(f"{PH_LABEL[ph]}: REMETA vs Meta-SAIGE (same chromosomes)", x=0.01, ha="left", fontsize=12,
                 fontweight="bold")
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- main
def fmt_p(p):
    return "NA" if not np.isfinite(p) else f"{p:.1e}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--remeta-dir", default="results/gene_based/remeta")
    ap.add_argument("--ms-dir", default="results/gene_based/meta_saige")
    ap.add_argument("--out", default="results/gene_based/concordance")
    ap.add_argument("--phenos", nargs="+", default=["AUD", "AUD_inout"])
    a = ap.parse_args()
    os.makedirs(f"{a.out}/tables", exist_ok=True)
    os.makedirs(f"{a.out}/figs", exist_ok=True)
    numbers = {}
    for ph in a.phenos:
        r, m, mc = load(ph, a.remeta_dir, a.ms_dir)
        chroms_ms = sorted(int(c) for c in m["CHROM"].dropna().unique())
        shared = set(chroms_ms)
        r_sh = r[r["CHROM"].isin(shared)]
        gr_all, gm = remeta_gene_table(r), ms_gene_table(m, mc)
        gr = gr_all[gr_all["CHROM"].isin(shared)]
        gm = gm.join(gr_all[["CHROM", "GENPOS", "symbol"]], how="left")

        cal = calibration(r_sh, m)
        agr, x, gg = agreement(r_sh, m, gr, gm.drop(columns=["CHROM", "GENPOS", "symbol"]))
        r_sig, m_sig = significance(r_sh, m)
        sing = singleton_hits(r_sh, m)
        both = sorted(set(r_sig["gene"]) & set(m_sig["gene"]))

        # genes: suggestive in either method (best row P < 1e-4), with the other method's P
        sug = gg[(gg["remeta_P"] < 1e-4) | (gg["ms_P"] < 1e-4)].copy()
        sug["significant_remeta"] = sug.index.isin(r_sig["gene"])
        sug["significant_metasaige"] = sug.index.isin(m_sig["gene"])
        sug["significant_both"] = sug.index.isin(both)
        sug["min_P"] = sug[["remeta_P", "ms_P"]].min(axis=1)
        sug = sug.sort_values("min_P").drop(columns="min_P")
        for c in ["remeta_mask", "ms_mask"]:
            sug[c] = sug[c].map(MASK_LABEL)
        for c in ["remeta_bin", "ms_bin"]:
            sug[c] = sug[c].map(BIN_LABEL)
        sug["remeta_TEST"] = sug["remeta_TEST"].map(TEST_LABEL)

        stem = f"{a.out}/tables"
        method_summary(r, m, ph).to_csv(f"{stem}/summary_{ph}.tsv", sep="\t", index=False, float_format="%.3g")
        cal.to_csv(f"{stem}/calibration_{ph}.tsv", sep="\t", index=False, float_format="%.3f")
        agr.to_csv(f"{stem}/agreement_{ph}.tsv", sep="\t", index=False, float_format="%.3f")
        mask_counts(sug.reset_index(), ["remeta_case_ac", "ms_mac", "ms_n_rare"]).to_csv(
            f"{stem}/genes_p1e4_{ph}.tsv", sep="\t", index=False, float_format="%.3g")
        cols = ["CHROM", "symbol", "gene", "mask", "bin", "TEST", "P", "BETA", "direction", "n_var", "case_ac",
                "enough_case_alleles", "remeta_same_mask_0.01pct", "ms_same_mask_0.01pct", "ms_best_P", "ms_best_row"]
        mask_counts(sing.reindex(columns=cols), ["case_ac", "n_var"]).to_csv(
            f"{stem}/singleton_hits_{ph}.tsv", sep="\t", index=False, float_format="%.3g")
        sig_rows = pd.concat([r_sig.assign(method="REMETA"), m_sig.assign(method="Meta-SAIGE")], ignore_index=True)
        mask_counts(sig_rows.reindex(columns=["method", "CHROM", "symbol", "gene", "mask", "bin", "TEST", "P",
                                              "case_ac", "mac"]), ["case_ac", "mac"]).to_csv(
            f"{stem}/significant_rows_{ph}.tsv", sep="\t", index=False, float_format="%.3g")

        figs = f"{a.out}/figs"
        fig_miami(gr_all, gm, chroms_ms, ph, f"{figs}/miami_{ph}.png")
        fig_qq(r_sh, m, ph, f"{figs}/qq_{ph}.png")
        fig_scatter(x, gg, agr, ph, f"{figs}/remeta_vs_metasaige_{ph}.png")

        def cl(method, test, b, masks):
            g = cal[(cal["method"] == method) & (cal["test"] == test) & (cal["bin"] == b) & (cal["masks"] == masks)]
            return [round(float(g["lambda_median"].iloc[0]), 2), round(float(g["lambda_1pct"].iloc[0]), 2)] \
                if len(g) else None

        top = []
        for gene, t in sug.head(8).iterrows():
            top.append(dict(symbol=t["symbol"], chrom=int(t["CHROM"]) if pd.notna(t["CHROM"]) else None,
                            remeta=f"{fmt_p(t['remeta_P'])} ({t['remeta_mask']} {t['remeta_bin']} {t['remeta_TEST']})",
                            metasaige=f"{fmt_p(t['ms_P'])} ({t['ms_mask']} {t['ms_bin']})"))
        numbers[ph] = dict(
            chromosomes_metasaige=chroms_ms, chromosomes_pending=[c for c in range(1, 23) if c not in shared],
            genes_remeta_all=int(gr_all.shape[0]), genes_remeta_shared=int(gr.shape[0]), genes_metasaige=int(gm.shape[0]),
            genes_both=int(gg.shape[0]),
            lambda_synonymous={"REMETA burden 0.01%": cl("REMETA", "burden", "0.01 %", "synonymous"),
                               "REMETA burden 0.1%": cl("REMETA", "burden", "0.1 %", "synonymous"),
                               "REMETA burden 1%": cl("REMETA", "burden", "1 %", "synonymous"),
                               "REMETA burden singleton": cl("REMETA", "burden", "singleton", "synonymous"),
                               "REMETA SKAT-O 1%": cl("REMETA", "SKAT-O", "1 %", "synonymous"),
                               "Meta-SAIGE SKAT-O 0.01%": cl("Meta-SAIGE", "SKAT-O", "0.01 %", "synonymous"),
                               "Meta-SAIGE SKAT-O 0.1%": cl("Meta-SAIGE", "SKAT-O", "0.1 %", "synonymous"),
                               "Meta-SAIGE SKAT-O 1%": cl("Meta-SAIGE", "SKAT-O", "1 %", "synonymous")},
            r_skato_1pct_functional=round(float(agr.loc[agr["mask"] == "functional (pooled)", "pearson_r"].iloc[0]), 2),
            r_skato_1pct_synonymous=round(float(agr.loc[agr["mask"] == "Synonymous", "pearson_r"].iloc[0]), 2),
            r_gene_cauchy=round(float(agr.loc[agr["comparison"] == "gene Cauchy", "pearson_r"].iloc[0]), 2),
            r_gene_best=round(float(agr.loc[agr["comparison"] == "gene best row", "pearson_r"].iloc[0]), 2),
            significant_genes_remeta=sorted(r_sig["symbol"].unique().tolist()),
            significant_genes_metasaige=sorted(m.loc[m["gene"].isin(m_sig["gene"]), "symbol"].unique().tolist()),
            significant_genes_both=sorted(m.loc[m["gene"].isin(both), "symbol"].unique().tolist()),
            suggestive_p1e5_remeta=int((gg["remeta_P"] < SUGGESTIVE).sum()),
            suggestive_p1e5_metasaige=int((gg["ms_P"] < SUGGESTIVE).sum()),
            suggestive_p1e5_both=int(((gg["remeta_P"] < SUGGESTIVE) & (gg["ms_P"] < SUGGESTIVE)).sum()),
            singleton_hits=[dict(symbol=s["symbol"], mask=MASK_LABEL[s["mask"]], P=fmt_p(s["P"]),
                                 enough_case_alleles=bool(s["enough_case_alleles"]),
                                 remeta_same_mask_0_01pct=fmt_p(s["remeta_same_mask_0.01pct"]),
                                 metasaige_same_mask_0_01pct=fmt_p(s["ms_same_mask_0.01pct"]),
                                 metasaige_best=f"{fmt_p(s['ms_best_P'])} ({s['ms_best_row']})")
                            for _, s in sing.iterrows()],
            top_genes=top)
        n = numbers[ph]
        print(f"== {PH_LABEL[ph]}: Meta-SAIGE chromosomes {len(chroms_ms)}/22 (pending {n['chromosomes_pending']}); "
              f"genes REMETA {n['genes_remeta_shared']:,} (all chr {n['genes_remeta_all']:,}), Meta-SAIGE "
              f"{n['genes_metasaige']:,}, both {n['genes_both']:,}")
        print(f"   synonymous lambda (median, 1%): {n['lambda_synonymous']}")
        print(f"   r SKAT-O 1% functional {n['r_skato_1pct_functional']}, synonymous {n['r_skato_1pct_synonymous']}; "
              f"gene Cauchy {n['r_gene_cauchy']}; gene best row {n['r_gene_best']}")
        print(f"   significant: REMETA {n['significant_genes_remeta']}, Meta-SAIGE {n['significant_genes_metasaige']}, "
              f"BOTH {n['significant_genes_both']}; P < 1e-5: REMETA {n['suggestive_p1e5_remeta']}, "
              f"Meta-SAIGE {n['suggestive_p1e5_metasaige']}, both {n['suggestive_p1e5_both']}")
        print("   REMETA singleton-bin hits (excluded):")
        for s in n["singleton_hits"]:
            print("     ", s)
        print("   top genes:")
        for t in n["top_genes"]:
            print("     ", t)
    with open(f"{a.out}/slide_numbers.json", "w") as f:
        json.dump(numbers, f, indent=1)
    print(f"written: {a.out}/tables, {a.out}/figs, {a.out}/slide_numbers.json")


if __name__ == "__main__":
    main()
