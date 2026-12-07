#!/usr/bin/env python3
"""
Final gene call per reported credible set of the primary fine-mapping (EUR 97, AFR 3, EAS 2) and a row for each of
the four EUR loci without a credible set (R072, R098, R106, R112).

Evidence merged per signal:
  coding        missense / LoF / splice (SpliceAI >= 0.2) variant on a canonical protein-coding transcript, alpha
                >= 0.1 (listed); alpha >= 0.5 decides a call (s17w_coding.py)
  gene_body     PGC-MDD rule (a): the whole 95 % credible set inside a protein-coding gene (s17w_positional.py)
  enhancer      alpha mass >= 0.5 in ABC / ENCODE-rE2G elements linked to a protein-coding gene (s17w_positional.py)
  colocalisation  ColocBoost set assigned to the signal (alpha mass >= 0.5; s29_collect.py) or coloc-SuSiE PP4 > 0.8
                (s19_coloc_susie.py)
  PGC tiers     pgc_assemble_s17w.py: high-confidence = (a) gene body | (b) TWAS P < 3.69e-8 + FOCUS PIP > 0.5 +
                colocalisation | (c) plasma PWAS P < 3.69e-8 + colocalisation; QTL tier = SMR (Bonferroni) +
                colocalisation. A gene is attached to a signal through its gene-body or colocalisation signal
  FLAMES        (EUR) gene called by FLAMES and its estimated precision (symbol renamed to GENCODE v39 by Ensembl ID)
  locus genes   TWAS + FOCUS, PWAS and SMR genes whose body lies in the fine-mapping region (listed, not deciding)
  tissue_bias   of the called gene: liver/GI-biased if max(liver, gut tissues) > 4 x max(brain regions) (GTEx v8),
                brain-biased if the reverse

Call (first rule that applies):
  1 coding      a coding variant with alpha >= 0.5 in the signal                                    -> that gene
  2 convergent  the FLAMES gene is also a PGC high-confidence, QTL-tier, colocalised or enhancer gene of the signal
  3 PGC         PGC-MDD high-confidence gene(s) of the signal (several: all named, FLAMES-ranked first)
  4 FLAMES      FLAMES gene only
  5 QTL/enhancer  the protein-coding gene with the most lines among colocalisation, SMR + colocalisation and
                enhancer (a tie: no call)
  6 unresolved  nearest protein-coding gene of the top variant shown, no call
The EAS set at rs3782886 (BRAP) is named ALDH2/BRAP (rs671 in ALDH2 is in LD and not separable).

Outputs: results/finemapping/<name>/v2/<name>.s17w.gene_calls.tsv (one per ancestry),
results/finemapping/S17W_gene_calls.tsv (all) and results/finemapping/S17W_GENE_PRIORITISATION_REPORT.md
Usage: python3 s17w_gene_calls.py
"""
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
WORK = os.environ.get("FM_WORK", os.path.expanduser("work/finemapping"))
REGIONS = f"{WORK}/aou_upload/finemap_regions_hg38.tsv"
GENES = os.path.expanduser("resources/gene_annotation/gencode_v39_genes_hg38.tsv")
NAMES = {"EUR": "AoU_PAU2_AUD_EUR", "AFR": "AoU_PAU2_AUD_AFR", "EAS": "AoU_PAU2_AUD_EAS"}
NO_SET = ["R072", "R098", "R106", "R112"]
CODING_CALL = 0.5
CONTROLS = {"ADH1B", "GCKR", "SLC39A8"}


def rd(path, **kw):
    return pd.read_csv(path, sep="\t", **kw) if os.path.exists(path) and os.path.getsize(path) > 1 else None


def join(x):
    return ",".join(x)


def genes_in(G, chrom, start, end):
    g = G[(G["chr"] == str(chrom)) & (G["start"] <= end) & (G["end"] >= start)]
    return set(g["gene_symbol"])


def nearest_pc(G, chrom, pos):
    g = G[(G["chr"] == str(chrom)) & (G["gene_type"] == "protein_coding")]
    d = np.maximum.reduce([g["start"] - pos, pos - g["end"], np.zeros(len(g))])
    return g.iloc[int(np.argmin(d))]["gene_symbol"] if len(g) else ""


def main():
    G = pd.read_csv(GENES, sep="\t", dtype={"chr": str})
    G["chr"] = G["chr"].str.replace("chr", "", regex=False)
    G = G.drop_duplicates("gene_id")
    PC = set(G.loc[G["gene_type"] == "protein_coding", "gene_symbol"])
    global ENS2SYM
    ENS2SYM = G.assign(gid=G["gene_id"].str.split(".").str[0]).drop_duplicates("gid").set_index("gid")["gene_symbol"]
    regions = pd.read_csv(REGIONS, sep="\t").set_index("region_id")
    rep = pd.read_csv(f"{R}/S17W_credible_sets_reported.tsv", sep="\t")
    allrows = []
    for anc, name in NAMES.items():
        V2, PG, GM = f"{R}/{name}/v2/{name}", f"{R}/{name}/pgc/{name}", f"{R}/{name}/gene_mapping/{name}"
        sig = pd.read_csv(f"{V2}.s17w.signals.tsv.gz", sep="\t", dtype={"CHR": str})
        cod = rd(f"{V2}.s17w.coding.tsv")
        pos = rd(f"{V2}.s17w.positional.tsv")
        cb = rd(f"{V2}.s17w.colocboost.cos.tsv")
        cs = rd(f"{V2}.s17w.coloc_susie.tsv")
        pgc = rd(f"{PG}.pgc_gene_table_s17w.tsv")
        ra = rd(f"{PG}.pgc_route_a_s17w.tsv")
        fl = rd(f"{V2}.s17w.flames.preds.tsv")
        flr = rd(f"{V2}.s17w.flames.raw.tsv")
        # FLAMES names genes with its own (older) symbols, e.g. MARCH1 for MARCHF1 and CCRN4L for NOCT; every other
        # source here uses GENCODE v39, so rename by Ensembl ID or a FLAMES gene never matches its other evidence
        for f_ in (fl, flr):
            if f_ is not None:
                v39 = f_["ensg"].map(ENS2SYM)
                f_["symbol"] = v39.where(v39.notna() & ~v39.fillna("").str.startswith("ENSG"), f_["symbol"])
        for c in ("Fine_mapping", "Expression", "Protein", "SMR_coloc", "TWAS_FOCUS", "PWAS_sig", "SMR_bonferroni", "high_confidence"):
            pgc[c] = pgc[c].astype(bool)
        status = ra.set_index("signal")["locus_status"].to_dict() if ra is not None else {}

        def attached(g_row, sid):
            return sid in str(g_row["coloc_signals"]).split(",") or sid in str(g_row["fine_mapping_signals"]).split(",")

        r_anc = rep[rep["ancestry"] == anc]
        for _, c in r_anc.iterrows():
            sid = f"{anc}:{c['region_id']}:{c['cs']}"
            s = sig[(sig["signal_id"] == sid) & sig["in_cs"]]
            reg = regions.loc[c["region_id"]]
            chrom = str(reg["chr"]).replace("chr", "") if "chr" in reg else s["CHR"].iloc[0]
            # coding
            cd = cod[cod["signal_id"] == sid] if cod is not None else pd.DataFrame()
            cd_list = [f"{r.gene_symbol} {r.rsid} {r['class']} {r.alpha:.2f}" for _, r in cd.drop_duplicates(["rsid", "gene_symbol"]).iterrows()]
            cd_call = cd[cd["alpha"] >= CODING_CALL].sort_values("alpha", ascending=False)
            # positional
            p = pos[pos["signal_id"] == sid]
            gb = sorted(set(p.loc[p["rule"] == "gene_body", "gene"]))
            en = p[(p["rule"] != "gene_body") & p["protein_coding"].astype(bool) & (p["alpha_mass"] >= 0.5)]
            enh = sorted(set(en["gene"]))
            # colocalisation (ColocBoost assigned to this signal)
            cbg = sorted(set(cb.loc[cb["signal_id"].fillna("").str.split(",").apply(lambda x: sid in x), "gene"])) if cb is not None else []
            csx = cs[(cs["window"] == c["region_id"]) & (cs["gwas_cs"] == f"s17w_{c['cs']}") & (cs["PP4_R500"] > 0.8)] if cs is not None else pd.DataFrame()
            cs_all = sorted(set(csx["gene_symbol"].fillna(csx["gene_id"]))) if len(csx) else []
            # PGC tiers attached to this signal
            att = pgc[[attached(r, sid) for _, r in pgc.iterrows()]]
            hc = att[att["high_confidence"]]
            tier = {g: "+".join(t for t, col in (("a", "Fine_mapping"), ("b", "Expression"), ("c", "Protein")) if r[col])
                    for g, r in hc.set_index("Gene").iterrows()}
            smrc = sorted(set(att.loc[att["SMR_coloc"], "Gene"]))
            coloc_used = sorted(set(att.loc[att["coloc_signals"].fillna("").str.split(",").apply(lambda x: sid in x), "Gene"]))
            # locus genes (region body overlap; listed only)
            lg = genes_in(G, chrom, int(reg["start"]), int(reg["end"]))
            twf = sorted(set(pgc.loc[pgc["TWAS_FOCUS"] & pgc["Gene"].isin(lg), "Gene"]))
            pw = sorted(set(pgc.loc[pgc["PWAS_sig"] & pgc["Gene"].isin(lg), "Gene"]))
            smr_file = rd(f"{GM}.smr_genes.tsv")
            smr = sorted(set(smr_file["Gene_symbol"]) & lg) if smr_file is not None else []
            # FLAMES
            f_gene, f_prec, f_top = "", np.nan, ""
            if fl is not None:
                x = fl[fl["signal_id"] == sid]
                if len(x):
                    f_gene, f_prec = x["symbol"].iloc[0], float(x["estimated_cumulative_precision"].iloc[0])
            if flr is not None:
                x = flr[flr["signal_id"] == sid].sort_values("FLAMES_scaled", ascending=False)
                if len(x):
                    f_top = f"{x['symbol'].iloc[0]} {x['FLAMES_scaled'].iloc[0]:.2f}"
            near = re.sub(r" \(.*\)$", "", str(c["nearest_gene_top"]))  # "TMEM38A (2 kb)" -> TMEM38A
            support = set(hc["Gene"]) | set(smrc) | set(coloc_used) | set(enh) | set(cbg)
            # rule 5: the protein-coding gene with the most lines among colocalisation, SMR + colocalisation and enhancer;
            # a tie names no gene (the candidates stay in their columns)
            lines = {g: (g in set(coloc_used) | set(cbg)) + (g in set(smrc)) + (g in set(enh)) for g in support & PC}
            top5 = sorted(lines.items(), key=lambda x: -x[1])
            best5 = top5[0][0] if top5 and (len(top5) == 1 or top5[0][1] > top5[1][1]) else ""
            # call (rule 1 first; the same rules without rule 1 give gene_call_without_coding)
            nc_call = ""
            for skip_coding in (True, False):
                if not skip_coding and len(cd_call):
                    call, basis = cd_call["gene_symbol"].iloc[0], "1 coding"
                    break
                if f_gene and f_gene in support:
                    call, basis = f_gene, "2 convergent (FLAMES + " + ",".join(
                        k for k, s_ in (("PGC high-confidence", set(hc["Gene"])), ("SMR+coloc", set(smrc)),
                                        ("colocalisation", set(coloc_used) | set(cbg)), ("enhancer", set(enh))) if f_gene in s_) + ")"
                elif len(hc):
                    order = sorted(hc["Gene"], key=lambda g: (g != f_gene, g))
                    call, basis = "/".join(order), "3 PGC high-confidence" + (" (several)" if len(hc) > 1 else "")
                elif f_gene:
                    call, basis = f_gene, "4 FLAMES only"
                elif best5:
                    call, basis = best5, "5 QTL/enhancer only"
                else:
                    call, basis = "", "6 unresolved" + (" (several QTL/enhancer genes)" if support & PC else "")
                if skip_coding:
                    nc_call = call
            note = []
            if anc == "EAS" and c["region_id"].startswith("R093"):
                call, note = "ALDH2/BRAP", ["set is BRAP rs3782886; rs671 (ALDH2) in LD, not separable"]
            if c["region_id"].startswith("R038") and not (len(cd_call) and cd_call["rsid"].iloc[0] in ("rs1229984", "rs2066702")):
                note.append("ADH1B-region secondary set: interpret cautiously")
            allrows.append({
                "signal_id": sid, "ancestry": anc, "region_id": c["region_id"], "cs": c["cs"], "size": int(c["size"]),
                "top_rsid": c["top_rsid"], "top_PIP": c["top_PIP"], "locus_status": status.get(sid, ""),
                "nearest_gene": near, "gene_call": call, "call_basis": basis, "gene_call_without_coding": nc_call,
                "coding": "; ".join(cd_list), "gene_body": join(gb), "enhancer_ge0.5": join(enh),
                "colocboost": join(cbg), "coloc_susie_pp4_0.8": join(cs_all),
                "pgc_high_confidence": "; ".join(f"{g} ({t})" for g, t in tier.items()),
                "smr_coloc": join(smrc), "flames_gene": f_gene, "flames_precision": f_prec, "flames_top_scaled": f_top,
                "locus_twas_focus": join(twf), "locus_pwas": join(pw), "locus_smr": join(smr),
                "call_is_nearest": bool(call) and near in call.split("/"),
                "flames_is_high_conf": bool(f_gene) and f_gene in set(hc["Gene"]),
                "flames_is_nearest": bool(f_gene) and f_gene == near, "note": "; ".join(note)})
        if anc == "EUR":
            summ = pd.read_csv(f"{V2}.s17w.summary.tsv.gz", sep="\t")
            for rid in NO_SET:
                x = summ[summ["region_id"].str.startswith(rid + "_")].iloc[0]
                reg = regions.loc[x["region_id"]]
                ch, p38 = x["lead"].split(":")[0].replace("chr", ""), int(x["lead"].split(":")[1])
                lg = genes_in(G, ch, int(reg["start"]), int(reg["end"]))
                smr_file = rd(f"{GM}.smr_genes.tsv")
                allrows.append({"signal_id": f"EUR:{x['region_id']}:none", "ancestry": "EUR", "region_id": x["region_id"],
                                "cs": "", "size": 0, "top_rsid": x["lead"], "nearest_gene": nearest_pc(G, ch, p38),
                                "gene_call": "", "call_basis": "no credible set",
                                "locus_twas_focus": join(sorted(set(pgc.loc[pgc["TWAS_FOCUS"] & pgc["Gene"].isin(lg), "Gene"]))),
                                "locus_pwas": join(sorted(set(pgc.loc[pgc["PWAS_sig"] & pgc["Gene"].isin(lg), "Gene"]))),
                                "locus_smr": join(sorted(set(smr_file["Gene_symbol"]) & lg)), "note": "no reported credible set (weak locus)"})
    T = pd.DataFrame(allrows)
    # tissue bias of the called gene (GTEx v8 mean expression per tissue, FLAMES resource): liver/GI-biased if the
    # largest of liver and the gut tissues exceeds 4x the largest brain region, brain-biased if the reverse
    gx = pd.read_csv(os.path.expanduser("resources/finemapping/flames/gtex_v8_ts_avg_log2TPM.txt"), sep="\t",
                     index_col=0)
    gx.index = gx.index.str.split(".").str[0]
    tpm = 2 ** gx - 1
    brain = tpm[[c for c in tpm.columns if c.startswith("Brain_")]].max(axis=1)
    gut = tpm[[c for c in tpm.columns if c.startswith(("Liver", "Colon_", "Esophagus_", "Stomach", "Small_Intestine"))]].max(axis=1)
    sym2id = G.drop_duplicates("gene_symbol").set_index("gene_symbol")["gene_id"]

    def bias(call):
        gid = sym2id.get(call) if call and "/" not in call else None
        if gid is None or gid not in tpm.index:
            return ""
        b, g = brain[gid], gut[gid]
        return "liver/GI-biased" if g > 4 * max(b, 0.1) else "brain-biased" if b > 4 * max(g, 0.1) else "neither"
    T["tissue_bias"] = T["gene_call"].fillna("").map(bias)
    for anc, name in NAMES.items():
        T[T["ancestry"] == anc].to_csv(f"{R}/{name}/v2/{name}.s17w.gene_calls.tsv", sep="\t", index=False)
    T.to_csv(f"{R}/S17W_gene_calls.tsv", sep="\t", index=False)
    report(T)


def report(T):
    L = ["# Gene prioritisation of the fine-mapped signals", "",
         "Source: `S17W_gene_calls.tsv` (one row per reported signal, plus the 4 EUR loci without a credible set); "
         "per ancestry `<name>/v2/<name>.s17w.gene_calls.tsv`. Rules: `analysis/04_finemapping_gene_mapping/s17w_gene_calls.py` docstring.", ""]
    S = T[T["call_basis"] != "no credible set"]
    for anc in ["EUR", "AFR", "EAS"]:
        d = S[S["ancestry"] == anc]
        called = d[d["gene_call"] != ""]
        L += [f"## {anc}: {len(d)} signals at {d['region_id'].nunique()} loci", "",
              "| Call basis | Signals |", "|---|---|"]
        for k, v in d["call_basis"].str.split(" \\(").str[0].value_counts().sort_index().items():
            L.append(f"| {k} | {v} |")
        L += ["", f"Signals with a gene call: {len(called)}; distinct genes: "
              f"{called['gene_call'].str.split('/').explode().nunique()}; call = nearest gene: {int(called['call_is_nearest'].sum())}.", ""]
        if anc == "EUR":
            f = d[d["flames_gene"].fillna("") != ""]
            L.append(f"FLAMES gene in {len(f)} signals; FLAMES gene = PGC high-confidence gene in "
                     f"{int(f['flames_is_high_conf'].sum())}; = nearest gene in {int(f['flames_is_nearest'].sum())}.")
            L.append("")
        ctl = d[d["gene_call"].str.split("/").apply(lambda x: bool(set(x) & CONTROLS))]
        L.append("Positive controls called: " + ", ".join(f"{r.gene_call} ({r.signal_id}, {r.call_basis})" for _, r in ctl.iterrows()))
        L.append("")
    L += ["## All calls", "", "| Signal | Size | Call | Basis | Nearest | FLAMES | PGC high-confidence | Note |", "|---|---|---|---|---|---|---|---|"]
    for _, r in T.iterrows():
        fp = "" if pd.isna(r.get("flames_precision")) else f" ({r['flames_precision']:.2f})"
        L.append(f"| {r['signal_id']} | {r['size']} | {r['gene_call']} | {r['call_basis']} | {r['nearest_gene']} | "
                 f"{r.get('flames_gene', '') or ''}{fp} | {r.get('pgc_high_confidence', '') or ''} | {r.get('note', '') or ''} |")
    open(f"{R}/S17W_GENE_PRIORITISATION_REPORT.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L[:60]))


if __name__ == "__main__":
    main()
