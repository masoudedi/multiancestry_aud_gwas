#!/usr/bin/env python3
"""
Heterogeneity re-tested on standardised beta, for METAL SAMPLESIZE metas: variants whose Cochran's Q comes from
allele-frequency differences between studies, not from different effects, are put back after post_meta_qc.py.

Why. SAMPLESIZE expects each study's Z to grow with sqrt(N), but Z grows with beta * sqrt(2pqN). A variant whose
frequency differs between studies then fails Q even when beta is the same everywhere: rs1229984 (ADH1B; T allele
0.011 AFR, 0.037 EUR, 0.060 AMR, 0.60 EAS) has METAL HetPVal 2.4e-24 in the AoU + PAU2 cross-ancestry meta, but
P = 0.01 on the beta scale. post_meta_qc.py removes HetPVal < 5e-8 (PAU2 rule 1); this
script re-tests those variants and puts back the ones that pass.

Per study i, from the METAL script (the files, columns and PROCESS order METAL used):
  Z_i     = |Phi^-1(P_i / 2)| with the sign of the effect, as METAL computes it (P read from the text, so also
            below 1e-308); alleles aligned to Allele1
  beta_i  = Z_i / sqrt(2 p_i q_i (N_i + Z_i^2)), se_i = 1 / sqrt(2 p_i q_i (N_i + Z_i^2))
            (Zhu et al. 2016: the conversion post_meta_qc.py uses for BETA_std, and PAU2 for Effect/SE; with N =
            N_eff it is proportional to the log-OR, so Q does not depend on the scale)
  Q_std   = sum w_i (beta_i - beta_ivw)^2 with w_i = 1 / se_i^2, df = studies - 1 -> HetPVal_std, HetISq_std
Check: the same study rows must reproduce METAL's own Zscore, HetChiSq and HetDf, and the studies found must be
those present in Direction. A variant that fails the check, or lacks a frequency in a study, is not put back. A study
that is itself a METAL output (.tbl) and has MinFreq 0 or MaxFreq 1 for the variant counts as without a frequency:
METAL reads a missing (NA) frequency as 0, so that Freq1 is wrong.
Rule: removed if HetPVal < 5e-8 and HetPVal_std < 5e-8. This removes a subset of what PAU2's rule removes; nothing
that post_meta_qc.py kept is removed. Every GWS variant is re-tested too, so the GWS table has HetISq_std next to
METAL's HetISq (for the I² > 50 flag).

Commands:
  test   needs the METAL inputs. Reads <qc>.removed.tsv.gz and <qc>.gws.tsv (post_meta_qc.py), finds
         every candidate in each study file, and writes <qc>.het_retest.tsv.gz (one row per candidate: METAL and
         standardised Q, the check, PUT_BACK, and per study Z, N, frequency, beta) and <qc>.het_retest.log.
         Both are small, so they can be copied out instead of the full files.
  apply  needs only the post_meta_qc.py outputs and that table. Moves the PUT_BACK variants
         from the removed file to the kept file: <out>.tsv.gz (kept, + FLAG_HET_FREQ), <out>.gws.tsv and
         <out>.removed.tsv.gz (+ HetChiSq_std, HetDf_std, HetPVal_std, HetISq_std, FLAG_HET_FREQ), and <out>.log,
         which checks kept + removed = the post_meta_qc.py total. Rows are copied as text, unchanged.
         --no-kept: only the GWS and removed tables, when the kept file is not at hand (needs <qc>.log).
STDERR metas are not re-tested: their Q is already on the beta (log-OR) scale.

Usage (in the METAL folder):
  python het_retest.py test  --metal-script AUD_AoU_PAU2_cross_ancestry.metal --qc AUD_AoU_PAU2_cross_ancestry_QCed
  python het_retest.py apply --qc AUD_AoU_PAU2_cross_ancestry_QCed --out AUD_AoU_PAU2_cross_ancestry_QCed_hetstd
"""
import argparse
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

GWS = 5e-8
CHUNK = 500_000  # rows per step when reading the study files and copying the kept file
META_COLS = ["MarkerName", "Allele1", "Allele2", "Weight", "Zscore", "P-value", "Direction", "HetISq", "HetChiSq",
             "HetDf", "HetPVal"]
STD_COLS = ["HetChiSq_std", "HetDf_std", "HetPVal_std", "HetISq_std"]
SEPS = {"WHITESPACE": r"\s+", "TAB": "\t", "COMMA": ",", "BOTH": r"[\s,]+"}
COMMANDS = {"MARKER": "marker", "MARKERLABEL": "marker", "EFFECT": "effect", "EFFECTLABEL": "effect",
            "PVALUE": "p", "PVALUELABEL": "p", "WEIGHT": "weight", "WEIGHTLABEL": "weight",
            "FREQ": "freq", "FREQLABEL": "freq", "SEPARATOR": "sep"}


def say_to(log):
    def say(msg):
        print(msg, flush=True)
        log.append(msg)
    return say


def data_lines(path):
    with gzip.open(path, "rt") as fh:
        return sum(1 for _ in fh) - 1


def metal_studies(path):
    """Study files and their column labels in PROCESS order; METAL keeps each label until it is set again."""
    lab = dict(marker="MARKER", a1="ALLELE1", a2="ALLELE2", effect="EFFECT", p="PVALUE", weight="N", freq="FREQ",
               sep="WHITESPACE")
    scheme, studies = "SAMPLESIZE", []
    for line in open(path):
        t = line.split()
        if not t or t[0].startswith("#"):
            continue
        cmd = t[0].upper()
        if cmd in COMMANDS and len(t) > 1:
            lab[COMMANDS[cmd]] = t[1].upper() if cmd == "SEPARATOR" else t[1]
        elif cmd in ("ALLELE", "ALLELELABELS") and len(t) > 2:
            lab["a1"], lab["a2"] = t[1], t[2]
        elif cmd == "SCHEME" and len(t) > 1:
            scheme = t[1].upper()
        elif cmd in ("PROCESS", "PROCESSFILE") and len(t) > 1:
            f = t[1] if os.path.exists(t[1]) else os.path.join(os.path.dirname(os.path.abspath(path)), t[1])
            studies.append(dict(lab, path=f))
    labels = [re.sub(r"(1\.tbl|\.metal_input|\.tsv|\.txt)?(\.gz)?$", "", os.path.basename(s["path"])) for s in studies]
    for s, x in zip(studies, labels):
        s["label"] = x if labels.count(x) == 1 else f"{x}_{studies.index(s) + 1}"
    return scheme, studies


def read_study(st, keys):
    """The candidate rows of one study file (text columns read in chunks, so memory stays small)."""
    sep = SEPS.get(st["sep"], r"\s+")
    header = pd.read_csv(st["path"], sep=sep, nrows=0).columns
    need = [st[k] for k in ("marker", "a1", "a2", "effect", "p", "weight")]
    miss = [c for c in need if c not in header]
    if miss:
        sys.exit(f"ERROR: {st['path']} has no column(s) {miss} (labels from the METAL script)")
    nested = [x for x in ("MinFreq", "MaxFreq") if x in header]  # a METAL .tbl as input (cross-ancestry metas)
    cols = need + ([st["freq"]] if st["freq"] in header else []) + (nested if len(nested) == 2 else [])
    parts = [ch[ch[st["marker"]].isin(keys)]
             for ch in pd.read_csv(st["path"], sep=sep, usecols=cols, dtype=str, chunksize=CHUNK, keep_default_na=False)]
    d = pd.concat(parts).rename(columns={st["marker"]: "marker", st["a1"]: "a1", st["a2"]: "a2", st["effect"]: "effect",
                                         st["p"]: "p", st["weight"]: "n", st.get("freq"): "f"})
    if "f" not in d:
        d["f"] = "NA"
    n_dup = int(d["marker"].duplicated().sum())
    d = d.drop_duplicates("marker").set_index("marker")
    d["logp"] = log_p(d["p"])
    d["neg"] = d["effect"].str.startswith("-")  # METAL takes the sign from the text: tokens[effect][0] == '-'
    for c in ("n", "f"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    n_bad = 0
    if len(nested) == 2:  # METAL reads a missing (NA) frequency as 0, so that meta's Freq1 is wrong: no frequency
        bad = (pd.to_numeric(d["MinFreq"], errors="coerce") <= 0) | (pd.to_numeric(d["MaxFreq"], errors="coerce") >= 1)
        n_bad = int(bad.sum())
        d.loc[bad, "f"] = np.nan
        d = d.drop(columns=nested)
    return d.drop(columns=["p", "effect"]), n_dup, st["freq"] in header, n_bad


def log_p(text):
    """ln P from the text, also below the double range (METAL reads P as long double: 3.47e-329 is valid there)."""
    x = text.str.strip().str.extract(r"^([0-9]*\.?[0-9]+)(?:[eE]([+-]?[0-9]+))?$")
    m, e = pd.to_numeric(x[0], errors="coerce"), pd.to_numeric(x[1], errors="coerce").fillna(0)
    with np.errstate(divide="ignore"):
        lp = np.log(m.to_numpy(float)) + e.to_numpy(float) * np.log(10)
    return np.where(np.isfinite(lp) & (lp <= 0), lp, np.nan)  # METAL skips P <= 0 and P > 1


def z_from_logp(lp):
    """|Z| = Phi^-1(1 - P/2) from ln P (no underflow); norm.isf when scipy has no ndtri_exp (< 1.9)."""
    try:
        from scipy.special import ndtri_exp
        return -ndtri_exp(lp - np.log(2))
    except ImportError:
        from scipy.stats import norm
        return norm.isf(np.maximum(np.exp(lp), np.finfo(float).tiny) / 2)


def retest(c, studies, rows, het_p):
    """METAL's Q recomputed from the study rows (the check) and Q on standardised beta, one row per candidate."""
    from scipy.stats import chi2
    n, k = len(c), len(studies)
    A1, A2 = c["Allele1"].str.upper().to_numpy(), c["Allele2"].str.upper().to_numpy()
    Z, N, F = (np.full((n, k), np.nan) for _ in range(3))
    found, in_dir = np.zeros((n, k), bool), np.zeros((n, k), bool)
    for j, st in enumerate(studies):
        r = rows[j].reindex(c["MarkerName"])
        a1, a2 = r["a1"].astype(str).str.upper().to_numpy(), r["a2"].astype(str).str.upper().to_numpy()
        same, flip = (a1 == A1) & (a2 == A2), (a1 == A2) & (a2 == A1)
        z = z_from_logp(r["logp"].to_numpy(float)) * np.where(r["neg"].to_numpy() == True, -1, 1) * np.where(flip, -1, 1)
        ok = (same | flip) & np.isfinite(z) & np.isfinite(r["n"].to_numpy())
        found[:, j] = ok
        Z[ok, j], N[ok, j] = z[ok], r["n"].to_numpy()[ok]
        f = r["f"].to_numpy()
        F[ok, j] = np.where(flip, 1 - f, f)[ok]
        in_dir[:, j] = c["Direction"].str[j].to_numpy() != "?"
    m = found.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        zm = np.nansum(np.sqrt(N) * Z, 1) / np.sqrt(np.nansum(N, 1))  # METAL: sum sqrt(N_i) Z_i / sqrt(sum N_i)
        q = np.nansum(Z ** 2, 1) - zm ** 2  # = sum (Z_i - sqrt(N_i / sum N) Z_meta)^2
        hq, hz = c["HetChiSq"].to_numpy(float), c["Zscore"].to_numpy(float)
        check = ((found == in_dir).all(1) & (m - 1 == c["HetDf"].to_numpy()) & (np.abs(q - hq) <= 0.5 + 0.01 * hq)
                 & (np.abs(zm - hz) <= 0.05 + 0.005 * np.abs(hz)))
        freq_ok = (np.isfinite(F) & (F > 0) & (F < 1) | ~found).all(1) & (m > 0)
        pq = np.clip(F, 1e-4, 1 - 1e-4)
        d = np.sqrt(2 * pq * (1 - pq) * (N + Z ** 2))
        b, w = Z / d, d ** 2
        bw = np.nansum(w * b, 1) / np.nansum(w, 1)
        qs = np.nansum(w * (b - bw[:, None]) ** 2, 1)
        df = m - 1
        use = freq_ok & (df > 0)
        ps = np.where(use, chi2.sf(qs, np.maximum(df, 1)), np.nan)
        i2 = np.where(use, np.where(qs > 0, np.maximum(0, (qs - df) / qs) * 100, 0), np.nan)
    out = c.copy()
    out["Zscore_recalc"], out["HetChiSq_recalc"], out["check_ok"], out["freq_ok"] = zm, q, check, freq_ok
    out["HetChiSq_std"], out["HetDf_std"] = np.where(use, qs, np.nan), pd.array(np.where(use, df, 0), "Int64")
    out.loc[~use, "HetDf_std"] = pd.NA
    out["HetPVal_std"], out["HetISq_std"] = ps, i2
    out["BETA_std_ivw"] = np.where(freq_ok, bw, np.nan)
    out["SE_std_ivw"] = np.where(freq_ok, 1 / np.sqrt(np.nansum(w, 1)), np.nan)
    out["PUT_BACK"] = out["removed"] & ~out["fail_other"] & check & freq_ok & (np.nan_to_num(ps, nan=0) >= het_p)
    for j, st in enumerate(studies):
        x = st["label"]
        out[f"Z.{x}"], out[f"N.{x}"], out[f"F.{x}"], out[f"BETA_std.{x}"] = Z[:, j], N[:, j], F[:, j], b[:, j]
    return out


def test(a):
    log = []
    say = say_to(log)
    scheme, studies = metal_studies(a.metal_script)
    say(f"METAL script: {a.metal_script}; scheme {scheme}; {len(studies)} studies (PROCESS order = Direction)")
    if scheme != "SAMPLESIZE":
        sys.exit(f"ERROR: scheme {scheme}. Only SAMPLESIZE metas need this; STDERR already tests beta.")
    rem = pd.read_csv(f"{a.qc}.removed.tsv.gz", sep="\t", dtype={"MarkerName": str, "Direction": str}, low_memory=False)
    gws = pd.read_csv(f"{a.qc}.gws.tsv", sep="\t", dtype={"MarkerName": str, "Direction": str}, low_memory=False)
    fail_other = [x for x in rem.columns if x.startswith("fail_") and x != "fail_het"]
    extra = [x for x in ("RSID", "CHR", "POS", "CHR_hg38", "POS_hg38") if x in gws.columns]
    c = pd.concat([rem[META_COLS + extra].assign(removed=True, fail_het=rem["fail_het"].astype(str) == "True",
                                                 fail_other=rem[fail_other].astype(str).eq("True").any(axis=1)
                                                 if fail_other else False),
                   gws[META_COLS + extra].assign(removed=False, fail_het=False, fail_other=False)], ignore_index=True)
    for x in ("Allele1", "Allele2"):  # types made explicit: concat with an empty removed file gives object columns
        c[x] = c[x].astype(str)
    for x in ("Weight", "Zscore", "P-value", "HetISq", "HetChiSq", "HetDf", "HetPVal"):
        c[x] = pd.to_numeric(c[x], errors="coerce")
    for x in ("removed", "fail_het", "fail_other"):
        c[x] = c[x].astype(bool)
    lens = set(c["Direction"].str.len())
    if lens != {len(studies)}:
        sys.exit(f"ERROR: Direction has {sorted(lens)} characters but the METAL script processes {len(studies)} files")
    say(f"Candidates: {len(rem):,} removed by post_meta_qc.py ({int(c['fail_het'].sum()):,} fail_het; "
        f"{int((rem['P-value'] < GWS).sum()):,} GWS) + {len(gws):,} GWS kept")
    keys = set(c["MarkerName"])
    rows = []
    for j, st in enumerate(studies, start=1):
        d, n_dup, has_f, n_bad = read_study(st, keys)
        rows.append(d)
        say(f"  {j}  {st['label']:40s} {len(d):>7,} candidate rows" + (f"; {n_dup:,} duplicate IDs (first kept)" if n_dup else "")
            + ("" if has_f else f"; no {st['freq']} column (no frequency)")
            + (f"; {n_bad:,} with MinFreq 0 or MaxFreq 1 (a missing frequency read as 0: no frequency)" if n_bad else "")
            + f"   {st['path']}")
    r = retest(c, studies, rows, a.het_p)
    r.to_csv(f"{a.qc}.het_retest.tsv.gz", sep="\t", index=False, na_rep="NA", float_format="%.6g")

    rm, g = r[r["removed"]], r["P-value"] < GWS
    bad = r[~r["check_ok"]]
    say(f"Check (study rows reproduce METAL's Zscore, HetChiSq and HetDf; studies found = Direction): OK for "
        f"{int(r['check_ok'].sum()):,} of {len(r):,}; max |HetChiSq_recalc - HetChiSq| among OK "
        f"{(r['HetChiSq_recalc'] - r['HetChiSq'])[r['check_ok']].abs().max():.3g}")
    for _, x in bad.head(10).iterrows():
        say(f"  check failed: {x['MarkerName']} Direction {x['Direction']} HetChiSq {x['HetChiSq']} vs "
            f"{x['HetChiSq_recalc']:.3f}, Zscore {x['Zscore']} vs {x['Zscore_recalc']:.3f}")
    say(f"No frequency in a study where the variant is present: {int((~r['freq_ok']).sum()):,}")
    het = rm["fail_het"]
    still = het & (rm["HetPVal_std"] < a.het_p)
    say(f"Removed by METAL HetPVal < {a.het_p:g}: {int(het.sum()):,} ({int((het & g[rm.index]).sum()):,} GWS)")
    say(f"  heterogeneous on the beta scale too (HetPVal_std < {a.het_p:g}): {int(still.sum()):,} "
        f"({int((still & g[rm.index]).sum()):,} GWS)")
    pb = rm["PUT_BACK"]
    say(f"  put back (HetPVal_std >= {a.het_p:g}, check OK): {int(pb.sum()):,} ({int((pb & g[rm.index]).sum()):,} GWS)")
    say(f"  not put back because the check failed or a frequency is missing: "
        f"{int((het & ~still & ~pb).sum()):,} ({int((het & ~still & ~pb & g[rm.index]).sum()):,} GWS)")
    top = rm[pb & g[rm.index]].sort_values("P-value").head(10)
    if len(top):
        say("  put back, GWS, lowest P:")
        for _, x in top.iterrows():
            say(f"    {x['MarkerName']:22s} {x.get('RSID', '')!s:12s} P {x['P-value']:.3g}  HetPVal {x['HetPVal']:.3g} -> "
                f"HetPVal_std {x['HetPVal_std']:.3g}  HetISq {x['HetISq']:g} -> {x['HetISq_std']:.1f}")
    k = r[~r["removed"]]
    say(f"GWS kept by post_meta_qc.py: {len(k):,}; HetISq > 50: {int((k['HetISq'] > 50).sum()):,}; "
        f"HetISq_std > 50: {int((k['HetISq_std'] > 50).sum()):,}; HetPVal_std < {a.het_p:g}: "
        f"{int((k['HetPVal_std'] < a.het_p).sum()):,} (reported only: METAL's test passed)")
    with open(f"{a.qc}.het_retest.log", "w") as fh:
        fh.write("\n".join(log) + "\n")
    print(f"Wrote {a.qc}.het_retest.tsv.gz, {a.qc}.het_retest.log")


def fmt_std(t, names):
    """HetChiSq_std ... for the rows `names`, as text (NA when not re-tested)."""
    s = t.reindex(names)
    out = pd.DataFrame(index=s.index)
    for x in STD_COLS:
        v = s[x]
        out[x] = (v.astype("Int64").astype(str) if x == "HetDf_std" else v.map(lambda y: f"{y:.6g}")).where(v.notna(), "NA")
    return out


def apply(a):
    log = []
    say = say_to(log)
    t = pd.read_csv(f"{a.qc}.het_retest.tsv.gz", sep="\t", dtype={"MarkerName": str}, low_memory=False).set_index("MarkerName")
    back = set(t.index[t["PUT_BACK"].astype(str) == "True"])
    rem = pd.read_csv(f"{a.qc}.removed.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    fcols = [x for x in rem.columns if x.startswith("fail_")] + ["PASS_QC"]
    isback = rem["MarkerName"].isin(back).to_numpy()
    if isback.sum() != len(back):
        sys.exit(f"ERROR: {len(back) - isback.sum():,} PUT_BACK variants are not in {a.qc}.removed.tsv.gz (another run?)")
    moved = rem[isback].drop(columns=fcols).assign(FLAG_HET_FREQ="True")
    still = rem[~isback].copy()
    n_old, cols = 0, None
    if a.no_kept:  # GWS and removed tables only; the kept rows are counted from the post_meta_qc.py log
        n_old = int(re.search(r"Variants out: ([\d,]+)", open(f"{a.qc}.log").read()).group(1).replace(",", ""))
    else:
        with gzip.open(f"{a.out}.tsv.gz", "wt", compresslevel=6) as fh:
            for i, ch in enumerate(pd.read_csv(f"{a.qc}.tsv.gz", sep="\t", dtype=str, keep_default_na=False, chunksize=CHUNK)):
                ch["FLAG_HET_FREQ"] = "False"
                cols = list(ch.columns)
                ch.to_csv(fh, sep="\t", index=False, header=i == 0)
                n_old += len(ch)
            if cols is None or set(moved.columns) != set(cols):
                sys.exit(f"ERROR: the removed rows (without {fcols}) do not have the kept file's columns")
            moved[cols].to_csv(fh, sep="\t", index=False, header=False)
    g = pd.read_csv(f"{a.qc}.gws.tsv", sep="\t", dtype=str, keep_default_na=False).assign(FLAG_HET_FREQ="False")
    n_gws_old = len(g)
    mg = moved[pd.to_numeric(moved["P-value"], errors="coerce") < GWS]
    g = pd.concat([g, mg[g.columns]], ignore_index=True)
    g = g.iloc[np.argsort(pd.to_numeric(g["P-value"], errors="coerce").to_numpy(), kind="stable")].reset_index(drop=True)
    for x, v in fmt_std(t, g["MarkerName"]).items():
        g[x] = v.to_numpy()
    g.to_csv(f"{a.out}.gws.tsv", sep="\t", index=False)
    for x, v in fmt_std(t, still["MarkerName"]).items():
        still[x] = v.to_numpy()
    still.to_csv(f"{a.out}.removed.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6})

    p_rem = pd.to_numeric(rem["P-value"], errors="coerce") < GWS
    gi = pd.to_numeric(g["HetISq"], errors="coerce")
    gs = pd.to_numeric(g["HetISq_std"], errors="coerce")
    say(f"Input: {a.qc} (post_meta_qc.py outputs) + {a.qc}.het_retest.tsv.gz")
    say(f"Variants in: {n_old + len(rem):,}   GWS in: {n_gws_old + int(p_rem.sum()):,}")
    say(f"Removed by post_meta_qc.py: {len(rem):,} ({int(p_rem.sum()):,} GWS)")
    say(f"  put back, heterogeneity explained by allele frequency (FLAG_HET_FREQ): {len(moved):,} variants "
        f"({len(mg):,} GWS)")
    say(f"  still removed (HetPVal < {a.het_p:g} and HetPVal_std < {a.het_p:g}, or not re-testable): {len(still):,} "
        f"variants ({int(p_rem[~isback].sum()):,} GWS)")
    say(f"Variants out: {n_old + len(moved):,} ({len(still):,} removed)   GWS out: {len(g):,}")
    say(f"GWS passing QC with HetISq > 50: {int((gi > 50).sum()):,}; with HetISq_std > 50: {int((gs > 50).sum()):,}")
    n_k = n_old + len(moved) if a.no_kept else data_lines(f"{a.out}.tsv.gz")
    n_r = data_lines(f"{a.out}.removed.tsv.gz")
    ok = n_k == n_old + len(moved) and n_r == len(still) and n_k + n_r == n_old + len(rem)
    say(f"Check: kept {n_k:,}{' (not written, --no-kept)' if a.no_kept else ''} + removed {n_r:,} = {n_k + n_r:,} lines; post_meta_qc.py total "
        f"{n_old + len(rem):,} -> {'OK' if ok else 'MISMATCH'}")
    with open(f"{a.out}.log", "w") as fh:
        fh.write("\n".join(log) + "\n")
    print(f"Wrote {'' if a.no_kept else a.out + '.tsv.gz, '}{a.out}.gws.tsv, {a.out}.removed.tsv.gz, {a.out}.log")
    if not ok:
        sys.exit(1)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("test")
    s.add_argument("--metal-script", required=True, help="the .metal file of this meta (PROCESS files and labels)")
    s.add_argument("--qc", required=True, help="post_meta_qc.py --out prefix (reads .removed.tsv.gz and .gws.tsv)")
    s.add_argument("--het-p", type=float, default=5e-8, help="threshold of both tests (default 5e-8)")
    s = sub.add_parser("apply")
    s.add_argument("--qc", required=True, help="post_meta_qc.py --out prefix (.tsv.gz, .removed.tsv.gz, .gws.tsv, .het_retest.tsv.gz)")
    s.add_argument("--out", required=True, help="output prefix, e.g. <qc>_hetstd")
    s.add_argument("--no-kept", action="store_true",
                   help="write only the GWS and removed tables (no kept file needed; rows counted from <qc>.log)")
    s.add_argument("--het-p", type=float, default=5e-8, help="threshold, for the log only (default 5e-8)")
    a = p.parse_args()
    {"test": test, "apply": apply}[a.cmd](a)


if __name__ == "__main__":
    main()
