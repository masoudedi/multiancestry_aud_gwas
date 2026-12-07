#!/usr/bin/env python3
"""
Loci of a PAU meta-analysis (AoU AUD + PAU2 PAU; independent_loci.py) compared with
(1) every PAU2 release and (2) our AUD meta of the same design, locus by locus.

For each of our loci (independent_loci.py <prefix>.loci.tsv; region hg38 as in the LD reference):
  hg19 region   from the hg19 positions of the meta GWS SNPs inside the hg38 region (as loci_vs_pau2.py)
  pau2_files    PAU2 files with a GWS SNP within +/- --window-kb (hg19; results/external/PAU2/significant/)
  pau2_lead     a PAU2 Supp. Table 1 lead variant within the window (resources/published/pau2/S01_independent_variants.tsv)
  status        known_pau2_pau (the PAU2 PAU file given with --pau2-main has a GWS SNP in the window),
                known_pau2_other (only another PAU2 file or a Supp. Table 1 lead), new_vs_pau2 (neither)
  aud_locus     our AUD locus (--aud-loci) whose region overlaps ours +/- the window: shared vs PAU-only
  pau2_locus    optional (--pau2-loci): PAU2's own file through the same pipeline, region overlap +/- the window
  nearest gene  RefSeq Select (hg38)
Our AUD loci that no PAU locus overlaps are listed as AUD-only (<out>_aud_only.tsv).
Usage (repo root):
  python analysis/02_loci/pau_loci_compare.py --loci results/independent/pau/PAU_AoU_PAU2_EUR \
      --gws results/meta/pau/inputs/PAU_AoU_PAU2_eur_QCed_hetstd.rsid.gws.tsv.gz \
      --aud-loci results/independent/per_ancestry/AUD_AoU_PAU2_EUR --pau2-main PAU_EUR_Aug2023 \
      --pau2-loci results/independent/PAU2_PAU_EUR --out results/comparison/pau/PAU_EUR
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

PAU2_FILES = ["AUD_EUR_Aug2023", "AUD_AFR_Aug2023", "AUD_EAS_2023Aug", "PAU_EUR_Aug2023", "PAU_SAS_Aug2023",
              "PAU_trans_ancestry_Aug2023"]


def regions_overlap(c, s, e, other, w):
    o = other[(other.CHR == c) & (other.end >= s - w) & (other.start <= e + w)]
    return ";".join(o.lead_SNP.astype(str))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci", required=True, help="independent_loci.py prefix of the PAU meta")
    ap.add_argument("--gws", required=True, help="rsID-keyed GWS table of the PAU meta (CHR/POS hg19, CHR_hg38/POS_hg38)")
    ap.add_argument("--aud-loci", required=True, help="independent_loci.py prefix of our AUD meta of the same design")
    ap.add_argument("--pau2-main", required=True, help="the PAU2 PAU file this meta corresponds to, e.g. PAU_EUR_Aug2023")
    ap.add_argument("--pau2-loci", default=None, help="independent_loci.py prefix of that PAU2 file (optional)")
    ap.add_argument("--sigdir", default="results/external/PAU2/significant")
    ap.add_argument("--genes", default=os.path.expanduser("resources/gene_annotation/ncbiRefSeqSelect_hg38.txt.gz"))
    ap.add_argument("--window-kb", type=int, default=500)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    w = a.window_kb * 1000
    os.makedirs(os.path.dirname(a.out), exist_ok=True)

    rd = lambda p: pd.read_csv(f"{p}.loci.tsv", sep="\t", dtype={"CHR": str})
    loci, aud = rd(a.loci), rd(a.aud_loci)
    pl = rd(a.pau2_loci) if a.pau2_loci else None
    g = pd.read_csv(a.gws, sep="\t", low_memory=False, dtype={"CHR": str, "CHR_hg38": str})
    g["CHR"] = g["CHR"].str.removesuffix(".0")
    g["CHR_hg38"] = g["CHR_hg38"].str.removesuffix(".0")
    sig = {}
    for n in PAU2_FILES:
        d = pd.read_csv(glob.glob(f"{a.sigdir}/{n}_P5e-8.tsv.gz")[0], sep="\t", low_memory=False)
        d = d.rename(columns={"Chrosome": "CHR", "Position": "POS", "chr": "CHR", "pos": "POS"})
        d["CHR"] = d["CHR"].astype(str).str.removeprefix("chr")
        sig[n] = d[["CHR", "POS"]]
    s01 = pd.read_csv("resources/published/pau2/S01_independent_variants.tsv", sep="\t", dtype={"Chr": str})
    genes = pd.read_csv(a.genes, sep="\t", header=None, usecols=[1, 2, 4, 5, 12])
    genes.columns = ["acc", "chrom", "s", "e", "gene"]
    genes = genes[genes.acc.str.startswith("NM_") & ~genes.chrom.str.contains("_")].assign(CHR=lambda x: x.chrom.str.removeprefix("chr"))

    def nearest(c, p):
        t = genes[genes.CHR == str(c)]
        d = np.where((t.s <= p) & (t.e >= p), 0, np.minimum((t.s - p).abs(), (t.e - p).abs()))
        t = t.assign(d=d).sort_values("d")
        ins = t[t.d == 0].gene.unique()
        return "/".join(ins[:2]) if len(ins) else f"{t.iloc[0].gene} ({t.iloc[0].d / 1000:.0f} kb)"

    rows = []
    for _, L in loci.iterrows():
        c, s, e = L.CHR, int(L.start), int(L.end)
        inside = g[(g.CHR_hg38 == c) & g.POS_hg38.between(s, e)]
        lead = g[g.MarkerName == L.lead_SNP]
        c19 = inside.CHR.mode().iloc[0] if len(inside) else None
        lo19, hi19 = (int(inside.POS.min()), int(inside.POS.max())) if len(inside) else (None, None)
        files, main, lead_s01 = [], False, ""
        if c19 is not None:
            for n, d in sig.items():
                if ((d.CHR == c19) & d.POS.between(lo19 - w, hi19 + w)).any():
                    files.append(n)
            main = a.pau2_main in files
            ld = s01[(s01.Chr == c19) & s01.Pos.between(lo19 - w, hi19 + w)]
            lead_s01 = ";".join(f"{r.analysis}:{r.rsID}" for _, r in ld.iterrows())
        status = "known_pau2_pau" if main else ("known_pau2_other" if (files or lead_s01) else "new_vs_pau2")
        rows.append(dict(locus=L.locus, CHR=c, start_hg38=s, end_hg38=e, lead_SNP=L.lead_SNP, lead_p=L.lead_p,
                         n_independent=L.n_independent, direction=lead.Direction.iloc[0] if len(lead) else "",
                         nearest_gene=nearest(c, int(L.lead_BP)), status=status, pau2_files=";".join(files),
                         pau2_s01_leads=lead_s01, aud_locus=regions_overlap(c, s, e, aud, w),
                         pau2_pipeline_locus=regions_overlap(c, s, e, pl, w) if pl is not None else "",
                         hg19=f"{c19}:{lo19}-{hi19}" if c19 is not None else ""))
    r = pd.DataFrame(rows)
    r.to_csv(f"{a.out}_loci_vs_pau2_and_aud.tsv", sep="\t", index=False)
    aud_only = aud[[not regions_overlap(x.CHR, int(x.start), int(x.end), loci, w) for _, x in aud.iterrows()]]
    aud_only.to_csv(f"{a.out}_aud_only.tsv", sep="\t", index=False)

    print(f"{a.loci}: {len(r)} loci")
    print("  status vs PAU2:", r.status.value_counts().to_dict())
    print(f"  shared with our AUD meta ({len(aud)} loci): {(r.aud_locus != '').sum()}; PAU-only: {(r.aud_locus == '').sum()}; "
          f"AUD-only (no PAU locus): {len(aud_only)}")
    if pl is not None:
        print(f"  overlapping PAU2's own {a.pau2_main} loci (same pipeline, {len(pl)}): {(r.pau2_pipeline_locus != '').sum()}")
    new = r[r.status == "new_vs_pau2"]
    print(f"  new vs PAU2 ({len(new)}): " + ", ".join(f"{x.nearest_gene} {x.lead_SNP} P={x.lead_p:.1e}"
                                                    + (" [AUD locus]" if x.aud_locus else "") for _, x in new.iterrows()))


if __name__ == "__main__":
    main()
