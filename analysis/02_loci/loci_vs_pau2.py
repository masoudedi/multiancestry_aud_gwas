#!/usr/bin/env python3
"""
Compare independent_loci.py loci of an AoU + PAU2 meta-analysis with everything PAU2 reported.

For each of our loci (lead = smallest P; region = clumped region, hg38 as in the LD reference):
  * PAU2 AUD loci of the same ancestry, found with the SAME pipeline (independent_loci.py on the
    PAU2 file, same reference): overlap of the regions +/- --window-kb
  * GWS SNPs (P < 5e-8) within +/- --window-kb in ANY PAU2 file (results/external/PAU2/significant/,
    hg19; our regions are placed on hg19 through the hg19 positions of their meta GWS SNPs)
  * PAU2 Supp. Table 1 lead variants (157; EUR PAU, cross-ancestry PAU, AFR/EAS/LA AUD, SAS PAU)
  * AoU-alone and PAU2-alone P of the lead (compare_with_pau2.py gws_snps_annotated.tsv.gz)
  * distance to the nearest GWS SNP of any PAU2 file (hg19)
  * nearest protein-coding gene (RefSeq Select, hg38) and the genes inside the region
Status:
  known_pau2_aud    PAU2 AUD file of the same ancestry has a GWS SNP in the window
  known_pau2_other  only another PAU2 file (PAU, cross-ancestry, other ancestry) or a Supp. Table 1 lead
  new_vs_pau2       no GWS SNP in the window in any PAU2 file and no PAU2 lead
Tier of the new loci: 1 = AoU P < 1e-3 and PAU2 P < 1e-5, same direction;
2 = AoU P < 0.01; 3 = carried by PAU2 (AoU P >= 0.01); AoU_only = lead not in PAU2.

Clump leads that COJO did not select are annotated the same way (<..>_dropped_leads.tsv), with their
conditional P (pC) and the distance to the nearest selected variant. A dropped lead at least
--merge-kb from every selected variant and outside the MHC (chr6:25-34 Mb) is "separate_by_distance":
a GWS clump of its own that COJO dropped only because its conditional P rose above 5e-8 (with SNPs
megabases away, mostly chance LD in the reference). These are reported apart from the COJO loci.
Meta GWS SNPs that clumping never saw (no rsID, or not in the LD reference) and that lie outside every
locus and clump are listed too (<..>_unassigned_gws.tsv).

Usage (repo root):
  python analysis/02_loci/loci_vs_pau2.py --anc eur --ours results/independent/per_ancestry/AUD_AoU_PAU2_EUR \
      --pau2-loci results/independent/PAU2_AUD_EUR --pau2-file AUD_EUR_Aug2023 \
      --meta results/independent/per_ancestry/inputs/AUD_AoU_PAU2_eur_QCed_hetstd.rsid.gws.tsv.gz \
      --genes resources/gene_annotation/ncbiRefSeqSelect_hg38.txt.gz
Writes <--comp>/<anc>/independent_loci_vs_pau2.tsv,
.._dropped_leads.tsv, .._unassigned_gws.tsv and .._summary.txt.
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

GWS = 5e-8
HERE = os.path.dirname(os.path.abspath(__file__))
S01 = os.path.join(HERE, "..", "..", "resources", "published", "pau2", "S01_independent_variants.tsv")
PAU2_FILES = ["AUD_EUR_Aug2023", "AUD_AFR_Aug2023", "AUD_EAS_2023Aug", "PAU_EUR_Aug2023", "PAU_SAS_Aug2023",
              "PAU_trans_ancestry_Aug2023"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--anc", required=True, help="eur, eas, ... (output folder)")
    p.add_argument("--ours", required=True, help="independent_loci.py prefix of the meta-analysis")
    p.add_argument("--pau2-loci", required=True, help="independent_loci.py prefix of the PAU2 AUD file, same ancestry")
    p.add_argument("--pau2-file", required=True, help="PAU2 AUD file of the same ancestry, e.g. AUD_EUR_Aug2023")
    p.add_argument("--meta", required=True, help="post_meta_qc.py GWS file (CHR/POS hg19, CHR_hg38/POS_hg38)")
    p.add_argument("--annotated", default=None, help="compare_with_pau2.py gws_snps_annotated.tsv.gz (default: <comp>/<anc>/)")
    p.add_argument("--genes", required=True, help="UCSC ncbiRefSeqSelect (hg38) table")
    p.add_argument("--sigdir", default="results/external/PAU2/significant")
    p.add_argument("--comp", default="results/comparison/vs_pau2")
    p.add_argument("--window-kb", type=int, default=500)
    p.add_argument("--merge-kb", type=int, default=1000, help="locus merge distance of independent_loci.py (default 1 Mb)")
    return p.parse_args()


def read_genes(path):
    g = pd.read_csv(path, sep="\t", header=None, usecols=[1, 2, 4, 5, 12], names=["tx", "chrom", "start", "end", "gene"])
    g = g[g["tx"].str.startswith("NM_") & g["chrom"].str.fullmatch(r"chr(\d+|X)")]  # protein-coding, primary chromosomes
    g["CHR"] = g["chrom"].str.removeprefix("chr")
    return g.groupby(["CHR", "gene"], as_index=False).agg(start=("start", "min"), end=("end", "max"))


def nearest_gene(genes, chrom, pos):
    g = genes[genes["CHR"] == chrom]
    if g.empty:
        return ".", np.nan
    d = np.where((g["start"] <= pos) & (g["end"] >= pos), 0, np.minimum((g["start"] - pos).abs(), (g["end"] - pos).abs()))
    i = int(np.argmin(d))
    return g["gene"].iloc[i], int(d[i])


def main():
    a = parse_args()
    w = a.window_kb * 1000
    out = os.path.join(a.comp, a.anc)
    os.makedirs(out, exist_ok=True)

    loci = pd.read_csv(f"{a.ours}.loci.tsv", sep="\t", dtype={"CHR": str})
    pl = pd.read_csv(f"{a.pau2_loci}.loci.tsv", sep="\t", dtype={"CHR": str})
    meta = pd.read_csv(a.meta, sep="\t", dtype={"CHR": str, "CHR_hg38": str})
    meta = meta[meta["P-value"] < GWS]
    ann = pd.read_csv(a.annotated or os.path.join(a.comp, a.anc, "gws_snps_annotated.tsv.gz"), sep="\t",
                      usecols=["MarkerName", "log10P_aou", "P_pau2", "Z_aou", "Z_pau2"]).set_index("MarkerName")
    genes = read_genes(a.genes)
    s01 = pd.read_csv(S01, sep="\t", dtype={"Chr": str})
    sig = {}
    for name in PAU2_FILES:
        f = glob.glob(os.path.join(a.sigdir, f"{name}_P5e-8.tsv.gz"))[0]
        d = pd.read_csv(f, sep="\t", low_memory=False)
        d = d.rename(columns={"Chrosome": "CHR", "Position": "POS", "PValue": "P", "chr": "CHR", "pos": "POS", "Pvalue": "P"})
        d["CHR"] = d["CHR"].astype(str).str.removeprefix("chr")
        sig[name] = d[["CHR", "POS", "P"]]

    def annotate(c, start, end, snp, bp):
        """PAU2 status, AoU / PAU2 P, tier and genes of one region (hg38) with lead `snp`."""
        inreg = meta[(meta["CHR_hg38"] == c) & meta["POS_hg38"].between(start, end)]
        lead = meta[meta["MarkerName"] == snp].iloc[0]
        lo19, hi19 = inreg["POS"].min() - w, inreg["POS"].max() + w
        c19 = str(lead["CHR"])
        files = {n: d.loc[(d["CHR"] == c19) & d["POS"].between(lo19, hi19), "P"].min() for n, d in sig.items()}
        files = {n: x for n, x in files.items() if pd.notna(x)}
        leads = s01[(s01["Chr"] == c19) & s01["Pos"].between(lo19, hi19)]
        on = [d.loc[d["CHR"] == c19, "POS"] for d in sig.values()]
        on = pd.concat(on) if on else pd.Series(dtype=float)
        gap = np.maximum(0, np.maximum(inreg["POS"].min() - on, on - inreg["POS"].max())).min() if len(on) else np.nan
        same = pl[(pl["CHR"] == c) & (pl["start"] - w <= end) & (pl["end"] + w >= start)]
        status = ("known_pau2_aud" if a.pau2_file in files else
                  "known_pau2_other" if files or len(leads) else "new_vs_pau2")
        x = ann.loc[snp] if snp in ann.index else None
        p_aou = 10 ** -x["log10P_aou"] if x is not None and pd.notna(x["log10P_aou"]) else np.nan
        p_pau2 = x["P_pau2"] if x is not None else np.nan
        concord = x is not None and pd.notna(x["Z_aou"]) and pd.notna(x["Z_pau2"]) and np.sign(x["Z_aou"]) == np.sign(x["Z_pau2"])
        tier = "."
        if status == "new_vs_pau2":  # Direction: PAU2 first, AoU second
            tier = ("AoU_only" if lead["Direction"][0] == "?" else
                    "PAU2_only" if lead["Direction"][1] == "?" else
                    "1" if p_aou < 1e-3 and p_pau2 < 1e-5 and concord else
                    "2" if p_aou < 0.01 and concord else "3")
        gene, dist = nearest_gene(genes, c, int(bp))
        g = genes[(genes["CHR"] == c) & (genes["end"] >= start) & (genes["start"] <= end)]
        return dict(
            CHR=c, start_hg38=start, end_hg38=end, lead_SNP=snp, lead_POS_hg38=bp, lead_POS_hg19=lead["POS"],
            P_meta=lead["P-value"], n_gws_snps=len(inreg), EA=lead["Allele1"], EAF=lead["Freq1"],
            Direction=lead["Direction"], HetISq=lead["HetISq"], FLAG_LOW_NEFF=lead["FLAG_LOW_NEFF"],
            P_aou_alone=p_aou, P_pau2_alone=p_pau2, same_direction=concord,
            nearest_gene=gene, nearest_gene_kb=round(dist / 1000, 1) if pd.notna(dist) else np.nan,
            genes_in_region=",".join(g.sort_values("start")["gene"].head(8)) or ".",
            nearest_pau2_gws_kb=round(gap / 1000) if pd.notna(gap) else np.nan,
            pau2_aud_locus_same_pipeline=",".join(same["lead_SNP"]) or ".",
            pau2_files_gws_in_window=";".join(f"{n}({x:.1e})" for n, x in sorted(files.items(), key=lambda t: t[1])) or ".",
            pau2_s01_leads_in_window=";".join(f"{r}({gn},{an})" for r, gn, an in zip(leads["rsID"], leads["nearestGene"], leads["analysis"])) or ".",
            status=status, tier=tier)

    res = pd.DataFrame([{"locus": L["locus"], **annotate(L["CHR"], L["start"], L["end"], L["lead_SNP"], L["lead_BP"]),
                         "n_independent": L["n_independent"], "independent_SNPs": L["independent_SNPs"]}
                        for _, L in loci.iterrows()]).sort_values("P_meta")
    res.to_csv(os.path.join(out, "independent_loci_vs_pau2.tsv"), sep="\t", index=False)

    # clump leads that COJO did not select
    cl = pd.read_csv(f"{a.ours}.clumps.tsv", sep="\t", dtype={"CHR": str})
    cj = pd.read_csv(f"{a.ours}.cojo.tsv", sep="\t", dtype={"CHR": str})
    cma = pd.read_csv(f"{a.ours}_work/cojo_leads.cma.cojo", sep="\t").set_index("SNP")["pC"]
    rows = []
    for _, r in cl[~cl["SNP"].isin(cj["SNP"])].iterrows():
        s = cj[cj["CHR"] == r["CHR"]]
        i = (s["BP"] - r["BP"]).abs().idxmin() if len(s) else None
        dist = abs(s.at[i, "BP"] - r["BP"]) if i is not None else np.inf
        in_locus = res[(res["CHR"] == r["CHR"]) & (res["start_hg38"] - w <= r["end"]) & (res["end_hg38"] + w >= r["start"])]
        mhc = r["CHR"] == "6" and 25_000_000 <= r["BP"] <= 34_000_000
        rows.append({**annotate(r["CHR"], r["start"], r["end"], r["SNP"], r["BP"]),
                     "pC_cojo": cma.get(r["SNP"], np.nan), "nearest_selected": s.at[i, "SNP"] if i is not None else ".",
                     "nearest_selected_kb": round(dist / 1000), "overlaps_locus": ",".join(in_locus["locus"].astype(str)) or ".",
                     "separate_by_distance": bool(dist >= a.merge_kb * 1000 and not mhc)})
    drop = pd.DataFrame(rows).sort_values("P_meta")
    drop.to_csv(os.path.join(out, "independent_loci_dropped_leads.tsv"), sep="\t", index=False)
    sep = drop[drop["separate_by_distance"]]

    # meta GWS SNPs outside every locus and every clump (+/- window): never seen by clumping
    m38 = meta.dropna(subset=["CHR_hg38", "POS_hg38"]).copy()
    near = np.zeros(len(m38), bool)
    for c, lo, hi in list(zip(loci["CHR"], loci["start"], loci["end"])) + list(zip(cl["CHR"], cl["start"], cl["end"])):
        near |= ((m38["CHR_hg38"] == c) & m38["POS_hg38"].between(lo - w, hi + w)).to_numpy()
    un = m38[~near].sort_values(["CHR_hg38", "POS_hg38"])
    if len(un):
        un["group"] = ((un["CHR_hg38"] != un["CHR_hg38"].shift()) | (un["POS_hg38"].diff() > w)).cumsum()
        un = pd.DataFrame([dict(CHR=g["CHR_hg38"].iloc[0], start_hg38=g["POS_hg38"].min(), end_hg38=g["POS_hg38"].max(),
                                n_gws_snps=len(g), lead=g.loc[g["P-value"].idxmin(), "MarkerName"], P_meta=g["P-value"].min(),
                                Direction=g.loc[g["P-value"].idxmin(), "Direction"], ids=",".join(g["MarkerName"].head(5)))
                           for _, g in un.groupby("group")]).sort_values("P_meta")
        un["nearest_gene"] = [nearest_gene(genes, c, int(x))[0] for c, x in zip(un["CHR"], un["start_hg38"])]
    un.to_csv(os.path.join(out, "independent_loci_unassigned_gws.tsv"), sep="\t", index=False)

    lost = pl[[not ((loci["CHR"] == r["CHR"]) & (loci["start"] - w <= r["end"]) & (loci["end"] + w >= r["start"])).any()
               for _, r in pl.iterrows()]]
    with open(os.path.join(out, "independent_loci_vs_pau2_summary.txt"), "w") as fh:
        def say(x=""):
            print(x)
            fh.write(x + "\n")

        def line(r):
            return (f"  tier {r['tier']:8s} {r['lead_SNP']:12s} chr{r['CHR']}:{r['lead_POS_hg38']} {r['nearest_gene']:10s} "
                    f"P {r['P_meta']:.1e}  AoU {r['P_aou_alone']:.1e}  PAU2 {r['P_pau2_alone']:.1e}  {r['Direction']}  I2 {r['HetISq']}  "
                    f"PAU2 GWS {r['nearest_pau2_gws_kb']:.0f} kb")
        say(f"{a.anc.upper()}: {len(res)} loci, {res['n_independent'].sum()} independent variants ({a.ours})")
        say(f"PAU2 {a.pau2_file}, same pipeline: {len(pl)} loci; found in ours: {len(pl) - len(lost)}; not found: {len(lost)}"
            + (f" ({', '.join(lost['lead_SNP'])})" if len(lost) else ""))
        say(f"Status: {res['status'].value_counts().to_dict()}")
        new = res[res["status"] == "new_vs_pau2"]
        say(f"New vs all PAU2 files and leads: {len(new)}; tiers {new['tier'].value_counts().to_dict()}")
        for _, r in new.iterrows():
            say(line(r))
        other = res[res["status"] == "known_pau2_other"]
        say(f"Known only from other PAU2 analyses (not PAU2 AUD {a.anc.upper()}): {len(other)}")
        for _, r in other.iterrows():
            say(f"  {r['lead_SNP']:12s} chr{r['CHR']}:{r['lead_POS_hg38']} {r['nearest_gene']:10s} P {r['P_meta']:.1e}  "
                f"PAU2: {r['pau2_files_gws_in_window']} {r['pau2_s01_leads_in_window']}")
        say(f"Clump leads not selected by COJO: {len(drop)}; >= {a.merge_kb} kb from every selected variant and outside "
            f"the MHC (separate_by_distance): {len(sep)}, status {sep['status'].value_counts().to_dict()}")
        for _, r in sep.iterrows():
            say(line(r) + f"  pC {r['pC_cojo']:.1e}  {r['nearest_selected_kb']} kb from {r['nearest_selected']}  [{r['status']}]")
        say(f"Meta GWS SNPs outside all loci and clumps (+/-{a.window_kb} kb; no rsID or not in the reference): "
            f"{int(un['n_gws_snps'].sum()) if len(un) else 0} SNPs in {len(un)} groups")
        for _, r in un.iterrows():
            say(f"  chr{r['CHR']}:{r['start_hg38']}-{r['end_hg38']} {r['nearest_gene']:10s} {r['n_gws_snps']} SNPs, "
                f"lead {r['lead']} P {r['P_meta']:.1e} {r['Direction']}")

if __name__ == "__main__":
    main()
