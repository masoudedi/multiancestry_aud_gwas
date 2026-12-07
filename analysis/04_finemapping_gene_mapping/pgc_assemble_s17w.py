#!/usr/bin/env python3
"""
PGC-MDD 2025 gene tiers on the primary fine-mapping (PolyFun + SuSiE-RSS with AoU LD):

  Fine_mapping  (a)  the whole 95 % credible set of a reported signal lies in the gene body (s17w_positional.py)
  Enhancer      (a+) credible-set variants with alpha mass >= ENH_MASS (0.5) in ABC / ENCODE-rE2G elements linked to
                     the gene (s17w_positional.py; protein-coding genes). Marked separately ("positional (enhancer)")
  Expression    (b)  a TWAS feature with P < 3.685926e-8 (MHC excluded), FOCUS PIP > 0.5 in the 90 % credible set for
                     the same gene and panel (FOCUS on all panels, pgc_focus_all.tsv), and colocalisation of the gene
  Protein       (c)  plasma PWAS (ARIC EA, FUSION) P < 3.685926e-8 and colocalisation of the gene
  SMR_coloc     QTL-supported tier: SMR Bonferroni in any panel (smr_genes.tsv; HEIDI not used to decide) and
                colocalisation of the gene
Colocalisation of a gene = a ColocBoost colocalisation set with AUD and a molecular trait of the gene, assigned to a
reported signal (signal alpha mass in the set >= 0.5), or coloc-SuSiE PP4/(PP3+PP4) > 0.8 (p12 = 5e-6) between a
reported signal and a credible set of the gene (either method counts; COLOC=fallback uses coloc-SuSiE only where
ColocBoost failed). Each gene row says which method supported it.
high_confidence = Fine_mapping | Expression | Protein (PGC-MDD's rule); high_confidence_incl_enhancer adds (a+).

Correction for the AoU-PAU2 cross-study correlation: with OVERLAP_V = the null variance inflation of the meta-analysis
(results/ldsc/aou_ld/corrected_primary/summary.txt), TWAS / PWAS P are recomputed from TWAS.Z / sqrt(v) and SMR P from
the QTL z and the GWAS z / sqrt(v) before the thresholds. OVERLAP_V unset or 1 = uncorrected.

Usage: [OVERLAP_V=1.0392] python3 pgc_assemble_s17w.py AoU_PAU2_AUD_EUR
Outputs: results/finemapping/<meta>/pgc/<meta>.pgc_gene_table_s17w.tsv, .pgc_high_confidence_s17w.tsv,
.pgc_assemble_s17w.log
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

name = sys.argv[1]
OV = float(os.environ.get("OVERLAP_V", "1"))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RF = f"{REPO}/results/finemapping/{name}"
V2, PG, GM = f"{RF}/v2/{name}", f"{RF}/pgc/{name}", f"{RF}/gene_mapping/{name}"
GENES = os.path.expanduser("resources/gene_annotation/gencode_v39_genes_hg38.tsv")
TWAS_P = 3.685926e-8
ENH_MASS = 0.5
log = []


def rd(path):
    return pd.read_csv(path, sep="\t") if os.path.exists(path) and os.path.getsize(path) > 1 else None


G = pd.read_csv(GENES, sep="\t")
sym = G.drop_duplicates("gene_id").set_index("gene_id")["gene_symbol"]

# ---- (a) and (a+)
pos = rd(f"{V2}.s17w.positional.tsv")
gb = pos[pos["rule"] == "gene_body"]
fm = gb.groupby("gene")["signal_id"].apply(lambda x: ",".join(sorted(set(x)))).to_dict()
en = pos[(pos["rule"] != "gene_body") & pos["protein_coding"].astype(bool) & (pos["alpha_mass"] >= ENH_MASS)]
enh = en.sort_values("alpha_mass", ascending=False).groupby("gene").apply(
    lambda t: "; ".join(f"{r.signal_id} {r.rule}/{r['class']} {r.alpha_mass:.2f}" for _, r in t.drop_duplicates(["signal_id", "rule", "class"]).iterrows())).to_dict()
log.append(f"Fine_mapping (a): {len(fm)} genes; Enhancer (a+, alpha mass >= {ENH_MASS}): {len(enh)} genes")

# ---- colocalisation per gene
coloc = {}  # gene -> list of "method: detail"
coloc_sig = {}  # gene -> signal_ids whose colocalisation supports it
cb_cos = rd(f"{V2}.s17w.colocboost.cos.tsv")
cb_gs = rd(f"{V2}.s17w.colocboost.gene_status.tsv")
cb_sum = rd(f"{V2}.s17w.colocboost.summary.tsv")
if cb_cos is not None:
    m = cb_cos[cb_cos["signal_id"].fillna("") != ""]
    for (g, sid), t in m.groupby(["gene", "signal_id"]):
        ctx = ",".join(sorted(set(f"{s}:{c}:{q}" for s, c, q in zip(t["study"], t["context"], t["quant"])))[:4])
        coloc.setdefault(g, []).append(f"ColocBoost {sid} ({t['trait'].nunique()} traits; {ctx})")
        coloc_sig.setdefault(g, set()).update(sid.split(","))
# fallback: region x gene runs that failed / did not converge, and regions without a usable ColocBoost run
fallback_genes, fallback_regions = set(), set()
if cb_gs is not None and len(cb_gs):
    bad = cb_gs[cb_gs["status"].isin(["failed", "not_converged"])]
    fallback_genes = set(zip(bad["region_id"], bad["gene_id"]))
if cb_sum is not None:
    fallback_regions = set(cb_sum.loc[cb_sum["status"].isin(["failed", "not_converged", "not_run"]), "region_id"])
cs = rd(f"{V2}.s17w.coloc_susie.tsv")
n_fb = 0
if cs is not None and len(cs):
    cs = cs[cs["PP4_R500"] > 0.8]
    use = [(os.environ.get("COLOC", "both") != "fallback") or (w in fallback_regions) or ((w, gid) in fallback_genes)
           for w, gid in zip(cs["window"], cs["gene_id"])]
    for _, r in cs[use].iterrows():
        g = r["gene_symbol"] if isinstance(r["gene_symbol"], str) and r["gene_symbol"] else r["gene_id"]
        sid = f"{r['meta']}:{r['window']}:{r['gwas_cs'].replace('s17w_', '')}"
        coloc.setdefault(g, []).append(f"coloc-SuSiE {sid} ({r['study']} {r['tissue']} {r['quant']}, PP4 {r['PP4_R500']:.2f}, c {r['c']:.3f})")
        coloc_sig.setdefault(g, set()).add(sid)
        n_fb += 1
coloc = {g: "; ".join(sorted(set(v))) for g, v in coloc.items()}
log.append(f"Colocalisation: {len(coloc)} genes (ColocBoost {sum('ColocBoost' in v for v in coloc.values())}, "
           f"coloc-SuSiE {sum('coloc-SuSiE' in v for v in coloc.values())}; coloc-SuSiE rows {n_fb}; "
           f"fallback region x gene runs {len(fallback_genes)}, regions {len(fallback_regions)})")

# ---- (b) TWAS + FOCUS + colocalisation, (c) PWAS + colocalisation
tw = rd(f"{GM}.twas_significant.tsv")
fo = rd(f"{PG}.pgc_focus_all.tsv")
if tw is None:  # no TWAS run for this meta (EAS): tiers (b) and (c) empty
    tw = pd.DataFrame(columns=["panel", "GENE", "CHR", "P0", "P1", "TWAS.P"])
if fo is None:
    fo = pd.DataFrame(columns=["mol_name", "ref_name", "pips", "in_cred_set"])
if OV != 1 and len(tw):
    tw["TWAS.P_uncorrected"] = tw["TWAS.P"]
    tw["TWAS.P"] = 2 * norm.sf(np.abs(tw["TWAS.Z"].astype(float)) / np.sqrt(OV))
    log.append(f"overlap correction: TWAS/PWAS Z / sqrt({OV}); features at P < 3.69e-8 {int((tw['TWAS.P_uncorrected'] < TWAS_P).sum())} "
               f"-> {int((tw['TWAS.P'] < TWAS_P).sum())}")
mhc = (tw["CHR"].astype(str) == "6") & (tw["P1"] > 26e6) & (tw["P0"] < 34e6)
cand = tw[(tw["TWAS.P"] < TWAS_P) & ~mhc].copy()
pip = [c for c in fo.columns if c.startswith("pips")][0]
ins = [c for c in fo.columns if c.startswith("in_cred_set")][0]
fo = fo[fo["mol_name"] != "NULL"].copy()
best = fo.groupby(["mol_name", "ref_name"]).agg(pip=(pip, "max"), in_cs=(ins, lambda x: (x == 1).any())).reset_index()
best = best.rename(columns={"mol_name": "GENE", "ref_name": "panel_lc"})
cand["panel_lc"] = cand["panel"].str.lower()
cand = cand.merge(best, on=["GENE", "panel_lc"], how="left")
cand["focus_ok"] = (cand["pip"] > 0.5) & cand["in_cs"].fillna(False).astype(bool)
expr_c = cand[cand["focus_ok"] & ~cand["panel"].str.startswith("PWAS_")]
prot_c = cand[cand["panel"].str.startswith("PWAS_")]
twas_detail = {g: "; ".join(f"{r.panel} P {r['TWAS.P']:.2g} FOCUS {r.pip:.2f}" for _, r in t.sort_values("TWAS.P").head(3).iterrows())
               for g, t in expr_c.groupby("GENE")}
# PGC-MDD rule (c) has no FOCUS condition; the FOCUS PIP of the protein model is shown alongside (shared weights can give
# neighbouring proteins the same PWAS P, e.g. ADH5 / ADH6 in ARIC AA)
pwas_detail = {g: "; ".join(f"{r.panel} P {r['TWAS.P']:.2g} FOCUS {r.pip:.2f}" for _, r in t.sort_values("TWAS.P").iterrows()) for g, t in prot_c.groupby("GENE")}
expr = set(expr_c["GENE"]) & set(coloc)
prot = set(prot_c["GENE"]) & set(coloc)
log.append(f"TWAS P < {TWAS_P:.3g} (non-MHC): {cand['GENE'].nunique()} genes; + FOCUS PIP > 0.5 same panel: "
           f"{expr_c['GENE'].nunique()}; + colocalisation: {len(expr)} -> Expression (b)")
log.append(f"PWAS P < {TWAS_P:.3g}: {prot_c['GENE'].nunique()} genes; + colocalisation: {len(prot)} -> Protein (c)")

# ---- SMR + colocalisation
smr = rd(f"{GM}.smr_genes.tsv")
smr_g = set(smr["Gene_symbol"]) if smr is not None else set()
sig = rd(f"{GM}.smr_significant.tsv")
if OV != 1 and smr is not None and sig is not None:
    sig = sig[sig["significant"].astype(bool)].copy()
    zg, ze = sig["b_GWAS"] / sig["se_GWAS"] / np.sqrt(OV), sig["b_eQTL"] / sig["se_eQTL"]
    sig["p_SMR_corrected"] = chi2.sf(zg ** 2 * ze ** 2 / (zg ** 2 + ze ** 2), 1)
    ok = sig[sig["p_SMR_corrected"] < sig["p_threshold"]]
    keep_sym = set()
    for s in ok["Gene_symbol"].dropna().astype(str):
        keep_sym.update(x.strip() for x in s.split(";"))
        keep_sym.add(s)
    lost = {g for g in smr_g if not ({g} | set(str(g).split(";"))) & keep_sym}
    smr_g = smr_g - lost
    log.append(f"overlap correction: SMR Bonferroni genes {len(smr_g) + len(lost)} -> {len(smr_g)}; lost: {', '.join(sorted(lost))}")
smr_coloc = smr_g & set(coloc)
log.append(f"SMR Bonferroni: {len(smr_g)} genes; + colocalisation: {len(smr_coloc)} -> SMR_coloc")

# also listed (not tiers): TWAS + FOCUS genes and PWAS genes without colocalisation, SMR genes with colocalisation elsewhere
genes = sorted(set(fm) | set(enh) | expr | prot | smr_coloc | set(coloc) | set(expr_c["GENE"]) | set(prot_c["GENE"]))
T = pd.DataFrame({"Gene": genes})
T["Fine_mapping"] = T["Gene"].isin(fm)
T["Enhancer"] = T["Gene"].isin(enh)
T["Expression"] = T["Gene"].isin(expr)
T["Protein"] = T["Gene"].isin(prot)
T["Colocalisation"] = T["Gene"].isin(coloc)
T["SMR_coloc"] = T["Gene"].isin(smr_coloc)
T["TWAS_FOCUS"] = T["Gene"].isin(set(expr_c["GENE"]))  # TWAS P < 3.69e-8 + FOCUS PIP > 0.5 (before colocalisation)
T["PWAS_sig"] = T["Gene"].isin(set(prot_c["GENE"]))  # PWAS P < 3.69e-8 (before colocalisation)
T["SMR_bonferroni"] = T["Gene"].isin(smr_g)
T["high_confidence"] = T["Fine_mapping"] | T["Expression"] | T["Protein"]
T["high_confidence_incl_enhancer"] = T["high_confidence"] | T["Enhancer"]
T["fine_mapping_signals"] = T["Gene"].map(fm).fillna("")
T["enhancer_evidence"] = T["Gene"].map(enh).fillna("")
T["coloc_evidence"] = T["Gene"].map(coloc).fillna("")
T["coloc_signals"] = T["Gene"].map(lambda g: ",".join(sorted(coloc_sig.get(g, ())))).fillna("")
T["enhancer_signals"] = T["Gene"].map(lambda g: ",".join(sorted(set(en.loc[en["gene"] == g, "signal_id"])))).fillna("")
T["coloc_method"] = T["coloc_evidence"].map(lambda s: ",".join(m for m in ("ColocBoost", "coloc-SuSiE") if m in s))
T["twas_evidence"] = T["Gene"].map(twas_detail).fillna("")
T["pwas_evidence"] = T["Gene"].map(pwas_detail).fillna("")
T.to_csv(f"{PG}.pgc_gene_table_s17w.tsv", sep="\t", index=False)
H = T[T["high_confidence_incl_enhancer"] | T["SMR_coloc"]]
H.to_csv(f"{PG}.pgc_high_confidence_s17w.tsv", sep="\t", index=False)
hc = T[T["high_confidence"]]
log.append(f"high-confidence (a | b | c): {len(hc)} genes (fine-mapping {int(hc.Fine_mapping.sum())}, expression "
           f"{int(hc.Expression.sum())}, protein {int(hc.Protein.sum())}); incl. enhancer: {int(T.high_confidence_incl_enhancer.sum())}; "
           f"SMR + colocalisation tier: {int(T.SMR_coloc.sum())}")
log.append("  high-confidence: " + ", ".join(hc["Gene"]))
log.append("  enhancer only: " + ", ".join(T[T.Enhancer & ~T.high_confidence]["Gene"]))
log.append("  SMR + colocalisation, not high-confidence: " + ", ".join(T[T.SMR_coloc & ~T.high_confidence_incl_enhancer]["Gene"]))
open(f"{PG}.pgc_assemble_s17w.log", "w").write("\n".join(log) + "\n")
print("\n".join(log))
