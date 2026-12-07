#!/usr/bin/env python3
"""
Collect the exploratory cross-ancestry SuSiEx fine-mapping (workbench notebook 11) and compare it with the primary
within-ancestry fine-mapping (PolyFun + SuSiE-RSS with AoU LD; S17W_credible_sets_reported.tsv).

SuSiEx (Yuan et al. 2024) settings: populations EUR, AFR, AMR, EAS (in that order); z from the AoU + PAU2
meta-analyses for EUR / AFR / EAS (the inputs of the primary fine-mapping: variants in both studies, N >= 0.8 x
region max) and from the AoU GWAS alone for AMR; LD from the AoU panels (EUR 50,000, AFR 30,000, AMR 30,000, EAS
12,068); n = region median N per population; up to 5 signals, 95 % sets, purity >= 0.5, MAF >= 0.5 %; uniform prior;
all fine-mapping regions; regions that fail are rerun with --mult-step.

Input: the Workbench export, unpacked (--export <dir> holding susiex/).
Reported sets (as for the primary fine-mapping): MHC excluded; sets whose strongest member association in every
population has |z| < 3 (-log10 P < 2.57) dropped. A population carries a set when its SuSiEx posterior probability is
>= 0.8 (0.5 = the variant is missing in that population: uninformative).

Outputs (results/finemapping/AoU_PAU2_AUD_cross_noSAS/v2/):
  AoU_PAU2_AUD_cross_noSAS.susiex.status.tsv         region status (CS / NULL; mult-step)
  AoU_PAU2_AUD_cross_noSAS.susiex.cs_variants.tsv.gz every member variant of every set (per-population stats, CS_PIP)
  AoU_PAU2_AUD_cross_noSAS.susiex.credible_sets.tsv  one row per set, annotated, with `reported` and the match to the
                                                     primary sets
  AoU_PAU2_AUD_cross_noSAS.susiex_vs_s17w.tsv        one row per region: SuSiEx vs the primary EUR / AFR / EAS sets
  results/finemapping/SUSIEX_credible_sets_reported.tsv   the reported sets
Usage: python3 analysis/04_finemapping_gene_mapping/susiex_collect.py --export <dir>
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
META = os.path.expanduser("work/finemapping/aou_upload")
GENES = os.path.expanduser("resources/gene_annotation/gencode_v39_genes_hg38.tsv")
POPS = ["EUR", "AFR", "AMR", "EAS"]
MHC = (6, 25_000_000, 34_000_000)
Z3 = 2.57  # -log10 P of |z| = 3
OUT = f"{R}/AoU_PAU2_AUD_cross_noSAS/v2"


def trim(a, b):
    while len(a) > 1 and len(b) > 1 and a[-1] == b[-1]:
        a, b = a[:-1], b[:-1]
    while len(a) > 1 and len(b) > 1 and a[0] == b[0]:
        a, b = a[1:], b[1:]
    return a, b


def key(c, p, a, b):
    return f"{str(c).replace('chr', '')}:{int(p)}:{':'.join(sorted(trim(str(a).upper(), str(b).upper())))}"


def rsid_map():
    out = {}
    for anc in ["eur", "afr", "eas"]:
        m = pd.read_csv(f"{META}/meta_{anc}_regions.tsv.gz", sep="\t",
                        usecols=["Allele1", "Allele2", "CHR_hg38", "POS_hg38", "RSID"], dtype={"CHR_hg38": str})
        m = m.dropna(subset=["CHR_hg38", "POS_hg38", "RSID"])
        out.update({key(c, p, a, b): r for c, p, a, b, r in zip(m["CHR_hg38"], m["POS_hg38"], m["Allele1"], m["Allele2"], m["RSID"])})
    return out


def id_key(i):
    c, p, r, a = i.split(":")[:4]
    return key(c, p, r, a)


def nearest_gene(genes, chrom, pos):
    g = genes[genes["chr"] == str(chrom)]
    d = np.where((g["start"] <= pos) & (g["end"] >= pos), 0, np.minimum(abs(g["start"] - pos), abs(g["end"] - pos)))
    i = int(np.argmin(d))
    return f"{g['gene_symbol'].iloc[i]}" + ("" if d[i] == 0 else f" ({d[i] / 1000:.0f} kb)")


def split4(s):
    return [np.nan if x == "NA" else float(x) for x in str(s).split(",")]


def read_block(f):
    lines = open(f).read().splitlines()
    hdr = [i for i, l in enumerate(lines) if l.startswith("CS_ID")]
    return pd.read_csv(f, sep="\t", skiprows=hdr[0]) if hdr else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True)
    a = ap.parse_args()
    sx = f"{a.export}/susiex"
    os.makedirs(OUT, exist_ok=True)
    regions = pd.read_csv(f"{META}/finemap_regions_hg38.tsv", sep="\t").set_index("region_id")
    genes = pd.read_csv(GENES, sep="\t", dtype={"chr": str})
    genes = genes[genes["gene_type"] == "protein_coding"]
    rs = rsid_map()
    status = pd.read_csv(f"{sx}/susiex_status.tsv", sep="\t", keep_default_na=False)
    status.to_csv(f"{OUT}/AoU_PAU2_AUD_cross_noSAS.susiex.status.tsv", sep="\t", index=False)

    # member variants of every set (.cs files)
    mem = []
    for f in sorted(glob.glob(f"{sx}/*.cs")):
        t = read_block(f)
        if t is None or t.empty:
            continue
        t.insert(0, "region_id", os.path.basename(f)[:-3])
        mem.append(t)
    mem = pd.concat(mem, ignore_index=True)
    lp = np.array([split4(x) for x in mem["-LOG10P"]])
    for i, p in enumerate(POPS):
        mem[f"log10p_{p}"] = lp[:, i]
    mem["rsid"] = [rs.get(id_key(i), "") for i in mem["SNP"]]
    mem.to_csv(f"{OUT}/AoU_PAU2_AUD_cross_noSAS.susiex.cs_variants.tsv.gz", sep="\t", index=False)

    s17w = pd.read_csv(f"{R}/S17W_credible_sets_reported.tsv", sep="\t")
    s17w["varset"] = s17w["variants"].str.split(",").apply(set)
    rows = []
    for f in sorted(glob.glob(f"{sx}/*.summary")):
        reg = os.path.basename(f)[:-8]
        t = read_block(f)
        if t is None or t.empty:
            continue
        r = regions.loc[reg]
        mhc = (r["chr"] == MHC[0]) and (r["end"] >= MHC[1]) and (r["start"] <= MHC[2])
        for _, c in t.iterrows():
            m = mem[(mem["region_id"] == reg) & (mem["CS_ID"] == c["CS_ID"])]
            ids = set(m["rsid"].replace("", np.nan).dropna()) | set(m["SNP"])
            post = [float(c[f"POST-HOC_PROB_POP{i + 1}"]) for i in range(4)]
            toplp = split4(c["-LOG10P"])
            maxlp = float(np.nanmax(m[[f"log10p_{p}" for p in POPS]].values))
            carriers = [p for p, x in zip(POPS, post) if x >= 0.8]
            match = []
            for anc in ["EUR", "AFR", "EAS"]:
                s = s17w[(s17w["ancestry"] == anc) & (s17w["region_id"] == reg)]
                for _, q in s.iterrows():
                    k = len(q["varset"] & ids)
                    if k:
                        match.append((anc, q["cs"], int(q["size"]), k))
            top = c["MAX_PIP_SNP"]
            rows.append({
                "region_id": reg, "cs": int(c["CS_ID"]), "size": int(c["CS_LENGTH"]), "purity": round(float(c["CS_PURITY"]), 3),
                "top_ID": top, "top_rsid": rs.get(id_key(top), ""), "top_PIP": round(float(c["MAX_PIP"]), 4),
                **{f"log10p_top_{p}": toplp[i] for i, p in enumerate(POPS)},
                **{f"post_{p}": round(post[i], 3) for i, p in enumerate(POPS)},
                "carried_by": ",".join(carriers) if carriers else "none >= 0.8",
                "n_carriers": len(carriers), "max_log10p_in_set": round(maxlp, 2),
                "weak_marginal": maxlp < Z3, "mhc": bool(mhc),
                "nearest_gene_top": nearest_gene(genes, int(r["chr"]), int(c["BP"])),
                "s17w_match": ";".join(f"{x[0]}:{x[1]}(size {x[2]}, {x[3]} shared)" for x in match),
                "s17w_eur_min_size": min([x[2] for x in match if x[0] == "EUR"], default=np.nan),
                "variants": ",".join((m["rsid"].where(m["rsid"] != "", m["SNP"])).tolist()),
            })
    cs = pd.DataFrame(rows)
    cs["reported"] = ~cs["mhc"] & ~cs["weak_marginal"]
    cs.to_csv(f"{OUT}/AoU_PAU2_AUD_cross_noSAS.susiex.credible_sets.tsv", sep="\t", index=False)
    rep = cs[cs["reported"]].drop(columns=["reported"])
    rep.to_csv(f"{R}/SUSIEX_credible_sets_reported.tsv", sep="\t", index=False)

    # per region vs the primary fine-mapping
    reg_rows = []
    for reg in regions.index:
        x = rep[rep["region_id"] == reg]
        row = {"region_id": reg, "susiex_status": status.set_index("region_id").loc[reg, "susiex_status"],
               "susiex_n_cs": len(x), "susiex_sizes": ",".join(map(str, sorted(x["size"])))}
        for anc in ["EUR", "AFR", "EAS"]:
            s = s17w[(s17w["ancestry"] == anc) & (s17w["region_id"] == reg)]
            row[f"s17w_{anc}_n_cs"] = len(s)
            row[f"s17w_{anc}_sizes"] = ",".join(map(str, sorted(s["size"])))
        reg_rows.append(row)
    pr = pd.DataFrame(reg_rows)
    pr.to_csv(f"{OUT}/AoU_PAU2_AUD_cross_noSAS.susiex_vs_s17w.tsv", sep="\t", index=False)
    report(cs, rep, pr, status, s17w)


def report(cs, rep, pr, status, s17w):
    print("SuSiEx (exploratory; EUR, AFR, AMR, EAS; AoU LD)")
    print(f"regions: {len(status)}; status {status['susiex_status'].value_counts().to_dict()}")
    print(f"credible sets: {len(cs)} in {cs['region_id'].nunique()} regions; MHC {int(cs['mhc'].sum())}; "
          f"no marginal support (max |z| < 3 in every population) {int((cs['weak_marginal'] & ~cs['mhc']).sum())}")
    print(f"REPORTED: {len(rep)} sets in {rep['region_id'].nunique()} regions; median size {rep['size'].median():.0f}; "
          f"size 1 {int((rep['size'] == 1).sum())}; <= 5 {int((rep['size'] <= 5).sum())}; <= 10 {int((rep['size'] <= 10).sum())}; "
          f"top PIP >= 0.5 {int((rep['top_PIP'] >= 0.5).sum())}, >= 0.95 {int((rep['top_PIP'] >= 0.95).sum())}; median purity {rep['purity'].median():.2f}")
    print("\nWhich populations carry each reported set (post-hoc probability >= 0.8):")
    print("  " + str(rep["carried_by"].value_counts().to_dict()))
    print(f"  carried by >= 2 populations: {int((rep['n_carriers'] >= 2).sum())}; by one: {int((rep['n_carriers'] == 1).sum())} "
          f"({rep.loc[rep['n_carriers'] == 1, 'carried_by'].value_counts().to_dict()}); by none: {int((rep['n_carriers'] == 0).sum())}")
    eur_regs = set(s17w.loc[s17w["ancestry"] == "EUR", "region_id"])
    e = rep[rep["region_id"].isin(eur_regs)]
    m = e.dropna(subset=["s17w_eur_min_size"])
    print(f"\nRegions with an EUR primary set ({len(eur_regs)}): SuSiEx sets {len(e)} (primary EUR {int((s17w['ancestry'] == 'EUR').sum())}); "
          f"SuSiEx sets sharing variants with an EUR primary set {len(m)}")
    narrower = int((m["size"] < m["s17w_eur_min_size"]).sum())
    same = int((m["size"] == m["s17w_eur_min_size"]).sum())
    wider = int((m["size"] > m["s17w_eur_min_size"]).sum())
    print(f"  matched pairs: SuSiEx narrower {narrower}, same {same}, wider {wider}; median size SuSiEx {m['size'].median():.0f} "
          f"vs primary {m['s17w_eur_min_size'].median():.0f}")
    s17_ids = s17w[s17w["ancestry"] == "EUR"]
    hit = sum(any(len(q & set(v.split(','))) for v in e.loc[e['region_id'] == r_, 'variants'])
              for r_, q in zip(s17_ids['region_id'], s17_ids['varset']))
    print(f"  EUR primary sets found again by SuSiEx (share >= 1 variant): {hit}/{len(s17_ids)}")
    new = e[e["s17w_match"] == ""]
    print(f"  SuSiEx sets at these regions with no EUR primary counterpart: {len(new)}; carried by "
          f"{new['carried_by'].value_counts().to_dict()}")
    other = rep[~rep["region_id"].isin(eur_regs)]
    print(f"\nRegions without an EUR primary set: {other['region_id'].nunique()} with {len(other)} SuSiEx sets; carried by "
          f"{other['carried_by'].value_counts().to_dict()}")
    print(f"  of which in regions without any genome-wide significant EUR/AFR/EAS primary fit: see the per-set table")
    for reg in ["R038_chr4_98767674", "R093_chr12_111141585", "R115_chr19_16641746"]:
        x = cs[cs["region_id"] == reg]
        print(f"\n{reg}:")
        for t in x.itertuples():
            print(f"  CS{t.cs} size {t.size} top {t.top_rsid or t.top_ID} PIP {t.top_PIP:.2f} post EUR/AFR/AMR/EAS "
                  f"{t.post_EUR:.2f}/{t.post_AFR:.2f}/{t.post_AMR:.2f}/{t.post_EAS:.2f} carried {t.carried_by}; "
                  f"{'reported' if t.reported else 'DROPPED'}; primary {t.s17w_match or '-'}; {t.nearest_gene_top}")


if __name__ == "__main__":
    main()
