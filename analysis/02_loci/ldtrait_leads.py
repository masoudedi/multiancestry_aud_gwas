#!/usr/bin/env python3
"""
Lead variants of the meta-analyses and AoU GWAS (AUD and AUD-R) for LDtrait (ldtrait_query.py).

Sources (independent_loci.py, loci_vs_pau2*.py, gws_outside_loci.py; results/independent/per_ancestry/ and
results/comparison/vs_pau2/[AUD_inout/]):
  locus_lead          lead_SNP of every COJO locus (<run>.loci.tsv)
  cojo_independent    the other COJO-selected variants of a locus (independent_SNPs)
  separate_clump_lead clump leads COJO dropped that are >= 1 Mb from every selected variant (separate_by_distance,
                      per-ancestry metas: <anc>/independent_loci_dropped_leads.tsv)
  gws_outside_loci    lead of each group of GWS variants outside every locus and clump (gws_outside_loci.tsv): what the
                      LD reference cannot see (e.g. EAS-only ALDH2 in the cross-ancestry metas)
LD population for LDtrait (1000 Genomes, LDlink codes):
  ALL for every lead, plus the matched population:
  EUR, AFR, AMR, EAS for the per-ancestry runs; EUR for the cross-ancestry metas and the pooled AoU GWAS (the reference
  their loci were defined with); for a gws_outside_loci signal carried by one study (Direction), that study's ancestry.
Lead P, position and nearest gene come from the GWS file of the run and RefSeq Select (hg38); the status against PAU2
from the comparison tables.

Outputs (--outdir): lead_snps.tsv (one row per run x variant x role), lead_snps_queries.tsv (one row per rsID x LD
population, with the runs), lead_snps.log.
Usage (repo root): python analysis/02_loci/ldtrait_leads.py --outdir results/ldtrait
"""
import argparse
import os

import numpy as np
import pandas as pd

I = "results/independent/per_ancestry"
IN = f"{I}/inputs"
C = "results/comparison/vs_pau2"
G = "results/gwas_aou/gwas_AUD_AUD_inout_bt_2026-10-24"
DIRS = {"cross": ["EUR", "AFR", "EAS", "AMR", "SAS"], "cross_noAMR_SAS": ["EUR", "AFR", "EAS"],
        "aou_cross": ["EUR", "AFR", "AMR", "EAS", "SAS"]}  # PROCESS order of the METAL scripts (metal logs)


def runs(ph):
    comp = C if ph == "AUD" else f"{C}/AUD_inout"
    r = []
    for anc in ["EUR", "AFR", "EAS"]:
        r.append(dict(run=f"{ph}_AoU_PAU2_{anc}", label=f"AoU + PAU2 {anc}", kind="meta", anc=anc, ld=anc,
                      gws=f"{IN}/{ph}_AoU_PAU2_{anc.lower()}_QCed_hetstd.rsid.gws.tsv.gz", fmt="metal",
                      dropped=f"{comp}/{anc.lower()}/independent_loci_dropped_leads.tsv",
                      status=f"{comp}/{anc.lower()}/independent_loci_vs_pau2.tsv", dirs=None))
    r += [dict(run=f"{ph}_AoU_PAU2_cross_EURref", label="AoU + PAU2 cross-ancestry (5 ancestries)", kind="meta",
               anc="cross", ld="EUR", gws=f"{IN}/{ph}_AoU_PAU2_cross_ancestry_QCed_hetstd.rsid.gws.tsv.gz", fmt="metal",
               dropped=None, status="cross", dirs=DIRS["cross"]),
          dict(run=f"{ph}_AoU_PAU2_cross_noAMR_SAS_EURref", label="AoU + PAU2 cross-ancestry without AoU AMR + SAS",
               kind="meta", anc="cross", ld="EUR",
               gws=f"{IN}/{ph}_AoU_PAU2_cross_ancestry_noAMR_SAS_QCed_hetstd.rsid.gws.tsv.gz", fmt="metal",
               dropped=None, status="cross", dirs=DIRS["cross_noAMR_SAS"]),
          dict(run=f"{ph}_AoU_cross_EURref", label="AoU cross-ancestry (STDERR)", kind="meta", anc="cross", ld="EUR",
               gws=f"{IN}/{ph}_AoU_cross_ancestry_QCed.rsid.gws.tsv.gz", fmt="metal", dropped=None, status="cross",
               dirs=DIRS["aou_cross"])]
    for anc in ["EUR", "AFR", "AMR"]:
        r.append(dict(run=f"AoU_{ph}_{anc}", label=f"AoU {anc}", kind="aou", anc=anc, ld=anc,
                      gws=f"{G}_{anc.lower()}_Ancestry_3SD_ALL_{ph}_annotated.gws.tsv.gz", fmt="regenie", dropped=None,
                      status="cross", dirs=None))
    r.append(dict(run=f"AoU_{ph}_trans_EURref", label="AoU pooled (trans) GWAS", kind="aou", anc="trans", ld="EUR",
                  gws=f"{G}_trans_Ancestry_3SD_ALL_{ph}_annotated.gws.tsv.gz", fmt="regenie", dropped=None,
                  status="cross", dirs=None))
    for x in r:
        x["phenotype"], x["comp"] = ph, comp
    return r


def load_gws(f, fmt):
    d = pd.read_csv(f, sep="\t", low_memory=False)
    if fmt == "regenie":
        d = d.rename(columns={"CHROM": "CHR38", "GENPOS": "POS38", "RSID": "rsid", "ALLELE1": "EA", "ALLELE0": "OA",
                              "A1FREQ": "EAF"})
        d["P"] = 10 ** -d["LOG10P"]
        d["Direction"] = "."
    else:
        d = d.rename(columns={"CHR_hg38": "CHR38", "POS_hg38": "POS38", "MarkerName": "rsid", "Allele1": "EA",
                              "Allele2": "OA", "Freq1": "EAF", "P-value": "P"})
    d["CHR38"] = pd.to_numeric(d["CHR38"], errors="coerce").astype("Int64").astype(str)
    return d.sort_values("P").drop_duplicates("rsid").set_index("rsid")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--genes", default=os.path.expanduser("resources/gene_annotation/ncbiRefSeqSelect_hg38.txt.gz"))
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    log = []
    say = lambda m: (print(m), log.append(m))

    g = pd.read_csv(a.genes, sep="\t", header=None, usecols=[1, 2, 4, 5, 12])
    g.columns = ["acc", "chrom", "s", "e", "gene"]
    g = g[g.acc.str.startswith("NM_") & ~g.chrom.str.contains("_")].assign(CHR=lambda x: x.chrom.str.removeprefix("chr"))

    def nearest(c, p):
        t = g[g.CHR == str(c)]
        if not len(t) or pd.isna(p):
            return "."
        dd = np.where((t.s <= p) & (t.e >= p), 0, np.minimum((t.s - p).abs(), (t.e - p).abs()))
        t = t.assign(d=dd).sort_values("d")
        ins = t[t.d == 0].gene.unique()
        return "/".join(ins[:2]) if len(ins) else f"{t.iloc[0].gene} ({t.iloc[0].d / 1000:.0f} kb)"

    rows = []
    for ph in ["AUD", "AUD_inout"]:
        cross_status = pd.read_csv(f"{C if ph == 'AUD' else C + '/AUD_inout'}/cross/cross_and_aou_loci_vs_pau2.tsv",
                                   sep="\t")
        outside = pd.read_csv(f"{C if ph == 'AUD' else C + '/AUD_inout'}/cross/gws_outside_loci.tsv", sep="\t")
        for R in runs(ph):
            gws = load_gws(R["gws"], R["fmt"])
            loci = pd.read_csv(f"{I}/{R['run']}.loci.tsv", sep="\t", dtype={"CHR": str})
            if R["status"] == "cross":
                st = cross_status[cross_status.run == {"AoU + PAU2 cross-ancestry (5 ancestries)": "AoU+PAU2 cross (5 anc)",
                                                       "AoU + PAU2 cross-ancestry without AoU AMR + SAS": "AoU+PAU2 cross (no AMR/SAS)",
                                                       "AoU cross-ancestry (STDERR)": "AoU cross (STDERR)",
                                                       "AoU pooled (trans) GWAS": "AoU trans (pooled GWAS)"}.get(R["label"], R["label"])]
                status = dict(zip(st["lead"], st["status"]))
            else:
                st = pd.read_csv(R["status"], sep="\t")
                status = dict(zip(st["lead_SNP"], st["status"]))
            items = []
            for _, L in loci.iterrows():
                items.append((L.lead_SNP, "locus_lead", int(L.locus), status.get(L.lead_SNP, ".")))
                for s in str(L.independent_SNPs).split(","):
                    if s and s != L.lead_SNP:
                        items.append((s, "cojo_independent", int(L.locus), status.get(L.lead_SNP, ".") + " (locus)"))
            if R["dropped"] and os.path.exists(R["dropped"]):
                dr = pd.read_csv(R["dropped"], sep="\t")
                for _, x in dr[dr.separate_by_distance.astype(str) == "True"].iterrows():
                    items.append((x.lead_SNP, "separate_clump_lead", np.nan, x.status))
            for _, x in outside[outside.run == R["run"]].iterrows():
                items.append((x.lead, "gws_outside_loci", np.nan, "."))
            for rs, role, locus, stat in items:
                v = gws.loc[rs] if rs in gws.index else None
                pops = ["ALL", R["ld"]]
                if role == "gws_outside_loci" and R["dirs"] and v is not None:
                    present = [anc for anc, ch in zip(R["dirs"], str(v["Direction"])) if ch != "?"]
                    if len(present) == 1:
                        pops.append(present[0])
                rows.append(dict(phenotype=ph, run=R["run"], run_label=R["label"], run_kind=R["kind"],
                                 run_ancestry=R["anc"], role=role, locus=locus, rsid=rs,
                                 CHR_hg38=v["CHR38"] if v is not None else ".",
                                 POS_hg38=int(v["POS38"]) if v is not None and pd.notna(v["POS38"]) else np.nan,
                                 EA=v["EA"] if v is not None else ".", OA=v["OA"] if v is not None else ".",
                                 EAF=v["EAF"] if v is not None else np.nan, P=v["P"] if v is not None else np.nan,
                                 Direction=v["Direction"] if v is not None else ".",
                                 nearest_gene=nearest(v["CHR38"], v["POS38"]) if v is not None else ".",
                                 status_vs_pau2=stat, ld_pops=",".join(dict.fromkeys(pops))))
            say(f"{R['run']}: {len(items)} lead variants ({pd.Series([i[1] for i in items]).value_counts().to_dict()})")
    d = pd.DataFrame(rows)
    miss = d[d.CHR_hg38 == "."]
    if len(miss):
        say(f"WARNING: {len(miss)} leads not found in their GWS file: {miss.rsid.tolist()}")
    bad = d[~d.rsid.astype(str).str.match(r"^rs\d+$")]
    say(f"Leads without an rsID (cannot be queried): {len(bad)} {bad.rsid.tolist()}")
    d.to_csv(f"{a.outdir}/lead_snps.tsv", sep="\t", index=False)
    q = (d[d.rsid.astype(str).str.match(r"^rs\d+$")].assign(ld_pop=d.ld_pops.str.split(",")).explode("ld_pop")
         .groupby(["rsid", "ld_pop"]).agg(runs=("run", lambda s: ",".join(sorted(set(s)))),
                                          roles=("role", lambda s: ",".join(sorted(set(s)))),
                                          nearest_gene=("nearest_gene", "first")).reset_index())
    q.to_csv(f"{a.outdir}/lead_snps_queries.tsv", sep="\t", index=False)
    say(f"Total rows {len(d):,}; unique rsIDs {d.rsid.nunique():,}; queries (rsID x population) {len(q):,}: "
        f"{q.ld_pop.value_counts().to_dict()}")
    with open(f"{a.outdir}/lead_snps.log", "w") as fh:
        fh.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
