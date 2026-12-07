#!/usr/bin/env python3
"""
E14. Drug-target gene-set analysis with the DRUGSETS gene sets and method (Bell et al., VU Amsterdam;
github.com/nybell/drugsets, commit pinned in E11). Only the DRUGSETS data files are used (drug gene sets and ATC
annotations); the analysis runs with our MAGMA build, and the drug-class regression (DRUGSETS compute_corrs.r and
compute_lnreg.R) is ported here. Drug Targetor, used by PGC-MDD 2025, is no longer online.

1. Gene results: E01 (Entrez IDs; meta-analysis Z scores as computed) with the IDs replaced by Ensembl IDs via HGNC
   (DRUGSETS sets use Ensembl); genes without a unique Ensembl ID keep their Entrez ID and cannot enter a drug set.
2. Drugs: MAGMA competitive test of the targets of each drug (drug_mp0 = all drugs; DGIdb interaction score >= median;
   ChEMBL targets), conditioned on all druggable genes (--model condition-hide=druggable). As DRUGSETS: sets with
   NGENES >= 2; drugs with identical results (identical analysed gene sets) collapsed to one test; BH FDR.
3. Drug classes (ATC levels 3 and 4, >= 5 drugs), two tests:
   a. primary, as Drug Targetor in PGC-MDD 2025: one-sided Mann-Whitney test of the drug statistics (BETA/SE) of the
      class against all other drugs (unique tests; AUC = U / n1 n0); Benjamini-Yekutieli q within ATC level;
   b. DRUGSETS: generalised least squares of the drug statistics on class membership, with intercept, set size and
      log set size, weighted by the inverse correlation matrix of the drug statistics. That matrix comes from the
      gene-level Z scores decorrelated per chromosome (eigenvectors of the MAGMA gene-gene correlations, eigenvalues
      >= 0.1), residualised on the MAGMA gene covariates, and the drug sets projected the same way after
      conditioning on the druggable set; pseudo-inverse with eigenvalues >= 0.1. One-sided P; Bonferroni within
      level. Unlike compute_lnreg.R, the matrix is aligned to the drugs by name. This test contrasts each drug with
      the drugs sharing its targets, so a class can reach significance with drug statistics below the average.
4. Sensitivity (leave-one-locus-out), for every class significant in either test: the target genes of its drugs are
   grouped into loci (single linkage, < 1 Mb apart); each locus with a gene P < 1e-3 is removed in turn (all genes
   within its span +- 500 kb, from every drug set and the druggable set), MAGMA is rerun for all drugs and both class
   tests repeated (GLS with the correlation matrix of the full analysis, an approximation). Largest P and its locus.
  e14_drugsets.py <gwas name> [<gwas name> ...]
Outputs (results/enrichment/pathways/): drugsets_drugs.tsv, drugsets_atc.tsv; work files in
$EN_WORK/pathways/drugsets/.
Usage (repo root): python -I analysis/05_enrichment/e14_drugsets.py \
    AoU_PAU2_AUD_EUR AoU_PAU2_AUD_cross_noSAS
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

FM_RES = os.environ.get("FM_RES", "resources/finemapping")
MAGMA = os.environ.get("MAGMA", "magma")
EN_WORK = os.environ.get("EN_WORK", "work/enrichment")
DS = os.environ.get("DS", "tools/drugsets")
SETS = f"{DS}/DATA/GENESETS/drug_mp0_dgidb_median_ensembl_cond_sets.txt"
HGNC = os.environ.get("EN_RES", "resources/enrichment") + "/pathways/hgnc/hgnc_complete_set.txt"
W = f"{EN_WORK}/pathways/drugsets"
OUT = "results/enrichment/pathways"
PRUNE, NSIZE, GAP, LOCUS_P, FLANK = 0.1, 5, 1_000_000, 1e-3, 500_000
os.makedirs(W, exist_ok=True)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


# ---- ATC annotations (RData -> TSV with R in Docker, read-only mount of the DRUGSETS data folder) ------------------
META = f"{W}/drugsets_meta.tsv"
if not os.path.exists(META):
    r = ('e <- new.env(); load("/data/meta.data.2026.RData", envir = e); m <- e$meta.data; '
         'j <- function(x) vapply(x, function(v) if (is.null(v) || all(is.na(v))) "" else '
         'paste(unique(as.character(v)), collapse = ";"), ""); '
         'd <- data.frame(set.name = m$set.name, drug_name = m$drug_name, chembl_id = m$chembl_id, '
         'max_phase = m$max_phase_final, approved = m$approved_final, atc3 = j(m$atc3), atc4 = j(m$atc4), '
         'atc2 = j(m$atc2), atc1 = j(m$atc1)); '
         'write.table(d, "/out/drugsets_meta.tsv", sep = "\\t", quote = FALSE, row.names = FALSE); '
         'for (k in c("atc3", "atc4")) writeLines(as.character(e[[paste0("codes.", k)]]), sprintf("/out/codes_%s.txt", k))')
    subprocess.run(["docker", "run", "--rm", "-v", f"{DS}/DATA:/data:ro", "-v", f"{W}:/out", "manhattan-plots",
                    "Rscript", "-e", r], check=True)
meta = pd.read_csv(META, sep="\t", keep_default_na=False, low_memory=False)
codes = {k: [x for x in open(f"{W}/codes_{k}.txt").read().split("\n") if x] for k in ["atc3", "atc4"]}
memb = {k: dict(zip(meta["set.name"], meta[k].str.split(";"))) for k in codes}

h = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "entrez_id", "ensembl_gene_id"], low_memory=False)
SYM = dict(zip(h.dropna(subset=["ensembl_gene_id"]).ensembl_gene_id, h.dropna(subset=["ensembl_gene_id"]).symbol))
h = h.dropna(subset=["entrez_id", "ensembl_gene_id"])
e2ens = dict(zip(h.entrez_id.astype(int).astype(str), h.ensembl_gene_id))


def convert_raw(src, dst):
    used, n, nm = set(), 0, 0
    with open(src) as fi, open(dst, "w") as fo:
        for ln in fi:
            if ln.startswith("#"):
                fo.write(ln)
                continue
            gid, rest = ln.split(" ", 1)
            e = e2ens.get(gid)
            n += 1
            if e and e not in used:
                used.add(e)
                nm += 1
                gid = e
            fo.write(gid + " " + rest)
    return n, nm


def read_raw(path):
    info, corr = [], []
    for ln in open(path):
        if ln.startswith("#"):
            continue
        f = ln.split()
        info.append(f[:9])
        corr.append(np.array(f[9:], float))
    d = pd.DataFrame(info, columns=["gene", "chr", "start", "stop", "nsnps", "nparam", "nsamp", "mac", "zstat"])
    for c in d.columns[2:]:  # chr stays a string (X)
        d[c] = pd.to_numeric(d[c])
    return d, corr


def projections(d, corr):
    """Per chromosome: eigenvectors of the gene-gene correlation matrix with eigenvalue >= PRUNE, scaled 1/sqrt."""
    P = {}
    for c in d.chr.unique():
        idx = np.where(d.chr.to_numpy() == c)[0]
        m = len(idx)
        R = np.zeros((m, m))
        for i in range(m):
            v = corr[idx[i]]
            if len(v):
                R[i, i - len(v):i] = v
        R = R + R.T
        np.fill_diagonal(R, 1)
        lam, U = np.linalg.eigh(R)
        use = lam >= PRUNE
        P[c] = (idx, U[:, use] / np.sqrt(lam[use]))
    return P


def project(P, X):
    return np.vstack([T.T @ X[idx] for idx, T in P.values()])


def run_drugs(raw, set_file, pre):
    subprocess.run([MAGMA, "--gene-results", raw, "--set-annot", set_file, "--model", "condition-hide=druggable",
                    "--out", pre], check=True, stdout=subprocess.DEVNULL)
    g = pd.read_csv(f"{pre}.gsa.out", sep=r"\s+", comment="#")
    if "FULL_NAME" not in g:
        g["FULL_NAME"] = g.VARIABLE
    g["FULL_NAME"] = g.FULL_NAME.fillna(g.VARIABLE).astype(str)
    return g[(g.TYPE.astype(str).str.upper() != "COVAR") & (g.FULL_NAME != "druggable")].reset_index(drop=True)


def class_test(y, size, s, Ri):
    X = np.column_stack([np.ones(len(y)), s, size, np.log(size)])
    Wm = np.linalg.inv(X.T @ Ri @ X)
    B = Wm @ X.T @ Ri @ y
    e = y - X @ B
    df = len(y) - X.shape[1]
    se = np.sqrt((e @ Ri @ e) / df * Wm[1, 1])
    t = B[1] / se
    return B[1], se, t, df, stats.t.sf(t, df)


def collapse(g):
    """DRUGSETS post-processing: NGENES >= 2; drugs with identical results collapsed (alphabetically first kept)."""
    dd = g[g.NGENES >= 2].copy()
    key = dd[["NGENES", "BETA", "BETA_STD", "SE", "P"]].astype(str).agg("|".join, axis=1)
    dd["N_DUP"] = key.map(key.value_counts())
    dd["DUP_MEMBERS"] = key.map(dd.groupby(key).FULL_NAME.apply(lambda s: ";".join(sorted(s, key=lambda x: (x.lower(), x)))))
    dd = dd.assign(_k=key, _l=dd.FULL_NAME.str.lower()).sort_values(["_l", "FULL_NAME"]).drop_duplicates("_k")
    dd = dd.drop(columns=["_k", "_l"]).reset_index(drop=True)
    dd["STAT"] = dd.BETA / dd.SE
    return dd


def auc_test(dd, lev, code):
    """Drug Targetor / PGC-MDD: one-sided Mann-Whitney test of the drug statistics of the class against all other
    drugs (a collapsed duplicate group belongs to the class if any member does); AUC = U / (n1 n0)."""
    s = dd.DUP_MEMBERS.map(lambda m: any(code in memb[lev].get(x, []) for x in m.split(";"))).to_numpy()
    n1, n0 = int(s.sum()), int((~s).sum())
    if n1 < NSIZE:
        return None
    u, p = stats.mannwhitneyu(dd.STAT[s], dd.STAT[~s], alternative="greater")
    return n1, u / (n1 * n0), p


def by(p):
    m = len(p)
    return np.minimum(bh(p) * np.sum(1 / np.arange(1, m + 1)), 1)


rows_d, rows_a = [], []
for name in sys.argv[1:]:
    raw = f"{W}/{name}.ensembl.genes.raw"
    n, nm = convert_raw(f"{EN_WORK}/magma/{name}.maf01.genes.raw", raw)
    print(f"{name}: {n:,} genes, {nm:,} with a unique Ensembl ID", flush=True)
    g = run_drugs(raw, SETS, f"{W}/{name}.drug_mp0")
    d, corr = read_raw(raw)
    gp = pd.Series(stats.norm.sf(d.zstat.to_numpy()), index=d.gene)
    gpos = d.set_index("gene")[["chr", "start", "stop"]]
    sets = {}
    for ln in open(SETS):
        f = ln.rstrip("\n").split("\t")
        sets[f[0]] = set(f[1:])

    # ---- drug level ----
    dd = collapse(g)
    dd["FDR"] = bh(dd.P)
    top = [min(((gp[x], SYM.get(x, x)) for x in sets[s] if x in gp.index), default=(np.nan, "")) for s in dd.FULL_NAME]
    dd["top_target_gene"] = [t[1] for t in top]
    dd["top_target_gene_P"] = [t[0] for t in top]
    out = dd.merge(meta[["set.name", "drug_name", "max_phase", "approved", "atc3", "atc4"]], left_on="FULL_NAME",
                   right_on="set.name", how="left").drop(columns=["set.name"]).sort_values("P")
    out.insert(0, "gwas", name)
    rows_d.append(out)
    print(f"  drugs: {len(g):,} sets in MAGMA, {len(dd):,} unique tests with >= 2 genes; FDR < 0.05: {int((dd.FDR < 0.05).sum())} "
          f"(top targets: {', '.join(sorted(set(out[out.FDR < 0.05].top_target_gene)))})", flush=True)

    # ---- DRUGSETS correlation matrix (port of compute_corrs.r) ----
    P = projections(d, corr)
    cov = np.column_stack([d.nsnps, d.nparam, d.nsamp, 1 / d.mac]).astype(float)
    cov = cov[:, cov.var(axis=0) > 0]
    cov = np.column_stack([cov, np.log(cov)])
    cov = (cov - cov.mean(0)) / cov.std(0, ddof=1)
    resid = project(P, np.column_stack([np.ones(len(d)), cov]))
    z = project(P, d.zstat.to_numpy()[:, None])[:, 0]
    outcome = z - resid @ np.linalg.lstsq(resid, z, rcond=None)[0]
    names = list(g.FULL_NAME)
    gene_pos = {x: i for i, x in enumerate(d.gene)}
    S = np.zeros((len(d), len(names) + 1), dtype=np.float32)
    for j, s in enumerate(names + ["druggable"]):
        for x in sets[s]:
            if x in gene_pos:
                S[gene_pos[x], j] = 1
    S = project(P, S.astype(float))
    C = np.column_stack([resid[:, 0], S[:, -1]])
    S = S[:, :-1]
    ctc = np.linalg.inv(C.T @ C)
    cts = C.T @ S
    det = (S ** 2).sum(0) - (cts * (ctc @ cts)).sum(0)
    V = (S - C @ (ctc @ cts)) / det
    del S
    # check of the port: the projected coefficient of each drug (beta in compute_corrs.r) should track MAGMA's BETA
    print(f"  check: correlation of projected drug coefficients with MAGMA BETA {np.corrcoef(V.T @ outcome, g.BETA)[0, 1]:.4f}",
          flush=True)
    VV = V.T @ V
    del V
    sd = np.sqrt(np.diag(VV))
    lam, U = np.linalg.eigh(VV / np.outer(sd, sd))
    use = lam >= PRUNE
    Rinv = (U[:, use] / lam[use]) @ U[:, use].T
    info = pd.DataFrame({"set": names, "size": g.NGENES.to_numpy(float), "stat": (g.BETA / g.SE).to_numpy()})
    keep = np.where(info.set.isin(meta["set.name"]))[0]
    if len(keep) < len(info):
        print(f"  WARNING: {len(info) - len(keep)} drug sets without annotation dropped (inverse submatrix)")
    info, Ri = info.iloc[keep].reset_index(drop=True), Rinv[np.ix_(keep, keep)]

    def gls_test(inf, Rm, lev, code):
        s = np.array([code in memb[lev].get(x, []) for x in inf.set], float)
        if s.sum() < NSIZE:
            return None
        return int(s.sum()), class_test(inf.stat.to_numpy(), inf["size"].to_numpy(), s, Rm)

    # ---- drug classes ----
    cache = {}
    for lev, cl in codes.items():
        res = []
        for code in cl:
            a = auc_test(dd, lev, code)
            b = gls_test(info, Ri, lev, code)
            if a is None and b is None:
                continue
            res.append(dict(gwas=name, level=lev, group=code, n_drugs_unique=a[0] if a else np.nan,
                            AUC=a[1] if a else np.nan, P_auc=a[2] if a else np.nan,
                            n_drugs_gls=b[0] if b else np.nan, T_gls=b[1][2] if b else np.nan,
                            P_gls=b[1][4] if b else np.nan))
        r = pd.DataFrame(res)
        ok = r.P_auc.notna()
        r.loc[ok, "q_BY_auc"] = by(r.loc[ok, "P_auc"])
        ok = r.P_gls.notna()
        r.loc[ok, "P_gls_bonferroni"] = np.minimum(r.loc[ok, "P_gls"] * ok.sum(), 1)
        r = r.sort_values("P_auc").reset_index(drop=True)
        # leave-one-locus-out for classes significant with either test
        for i in r.index[(r.q_BY_auc < 0.05) | (r.P_gls_bonferroni < 0.05)]:
            code = r.at[i, "group"]
            mem = [x for x in info.set if code in memb[lev].get(x, [])]
            tg = sorted({x for dn in mem for x in sets[dn] if x in gpos.index})
            sub = gpos.loc[tg].assign(P=gp.loc[tg].to_numpy()).sort_values(["chr", "start"])
            lab, k, c0, end = [], -1, None, -1
            for c, st, sp in zip(sub.chr, sub.start, sub.stop):
                if c != c0 or st > end + GAP:
                    k, c0, end = k + 1, c, sp
                end = max(end, sp)
                lab.append(k)
            sub["locus"] = lab
            ra, rg = [], []
            for h_ in sub[sub.P < LOCUS_P].locus.unique():
                lg = sub[sub.locus == h_]
                c, lo, hi = lg.chr.iloc[0], lg.start.min() - FLANK, lg.stop.max() + FLANK
                drop = frozenset(gpos[(gpos.chr == c) & (gpos.stop >= lo) & (gpos.start <= hi)].index)
                if drop not in cache:
                    mf = f"{W}/{name}.lolo.sets.txt"
                    with open(mf, "w") as fh:
                        for sn, gl in sets.items():
                            kg = [x for x in gl if x not in drop]
                            if kg:  # MAGMA rejects empty sets
                                fh.write("\t".join([sn] + kg) + "\n")
                    cache[drop] = run_drugs(raw, mf, f"{W}/{name}.lolo")
                g2 = cache[drop]
                lbl = ",".join(sorted(SYM.get(e, e) for e in drop & set(tg)))
                a2 = auc_test(collapse(g2), lev, code)
                ra.append((a2[2] if a2 else 1.0, lbl))  # class untestable without the locus -> P 1
                gi2 = g2.set_index("FULL_NAME")
                okk = info.set.isin(gi2.index).to_numpy()
                inf2 = pd.DataFrame({"set": info.set[okk].to_numpy(),
                                     "size": gi2.NGENES.reindex(info.set[okk]).to_numpy(float),
                                     "stat": (gi2.BETA / gi2.SE).reindex(info.set[okk]).to_numpy()})
                b2 = gls_test(inf2, Ri[np.ix_(okk, okk)], lev, code)
                rg.append((b2[1][4] if b2 else 1.0, lbl))
            r.at[i, "n_loci_gene_P_1e3"] = len(ra)
            if ra:
                r.at[i, "P_auc_max_leave_one_locus_out"], r.at[i, "locus_max_P_auc"] = max(ra)
                r.at[i, "P_gls_max_leave_one_locus_out"], r.at[i, "locus_max_P_gls"] = max(rg)
        r["drugs"] = [",".join(sorted(x for x in info.set if c in memb[lev].get(x, []))[:40]) for c in r.group]
        rows_a.append(r)
        sig = r[(r.q_BY_auc < 0.05) | (r.P_gls_bonferroni < 0.05)]
        print(f"  {lev}: {len(r)} classes; AUC q_BY < 0.05: {int((r.q_BY_auc < 0.05).sum())}; GLS Bonferroni < 0.05: "
              f"{int((r.P_gls_bonferroni < 0.05).sum())}", flush=True)
        if len(sig):
            cols = [c for c in ["group", "n_drugs_unique", "AUC", "P_auc", "q_BY_auc", "P_gls", "P_gls_bonferroni",
                                "P_auc_max_leave_one_locus_out", "locus_max_P_auc", "P_gls_max_leave_one_locus_out",
                                "locus_max_P_gls"] if c in sig]
            print(sig[cols].to_string(index=False), flush=True)

D = pd.concat(rows_d)
D.to_csv(f"{OUT}/drugsets_drugs.tsv", sep="\t", index=False, float_format="%.4g")
A = pd.concat(rows_a)
A.to_csv(f"{OUT}/drugsets_atc.tsv", sep="\t", index=False, float_format="%.4g")
