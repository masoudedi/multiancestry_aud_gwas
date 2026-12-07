#!/usr/bin/env python3
"""
AUD vs AUDIT-P at the EUR lead variants: which loci are AUD-specific, which come from the questionnaire part of PAU?

PAU2's PAU EUR file = its AUD EUR file (9 cohorts, same per-variant N) + 2 cohorts with N 149,899 (UK Biobank AUDIT-P),
in Direction positions 2 and 3 (removing them gives the AUD Direction for every variant). In an N-weighted Z meta Z_PAU sqrt(N_PAU) =
Z_AUD sqrt(N_AUD) + Z_X sqrt(N_X), so the AUDIT-P component is
  Z_X = (Z_PAU sqrt(N_PAU) - Z_AUD sqrt(N_AUD)) / sqrt(N_PAU - N_AUD)       (Z from P with the sign of Effect)
It is compared with our AUD EUR meta (AoU + PAU2 AUD; results/meta/per_ancestry, _QCed_hetstd).
Effects on the standardised scale (Zhu 2016, as post_meta_qc.py): b = Z / sqrt(2pq(N + Z^2)), se = 1 / sqrt(2pq(N + Z^2)).
The two phenotypes have different scales and heritabilities, so AUDIT-P effects are expected to be k x AUD effects; k is
estimated (inverse-variance regression through the origin) on the leads GWS in both our AUD and our PAU meta. Per lead:
  d = b_X - k b_AUD, z_d = d / sqrt(se_X^2 + k^2 se_AUD^2), P_diff (two-sided). Negative z_d = weaker in AUDIT-P than
  expected from AUD (AUD-leaning); positive = AUDIT-P-leaning. Bonferroni over the leads tested.
Caveats: leads were selected on AUD or PAU significance (winner's curse inflates the selecting phenotype's effect, so
selection alone pushes AUD-only leads towards negative z_d); k ignores its own uncertainty. P_X (AUDIT-P alone) is given
too: an AUD lead with no AUDIT-P signal at all is the more direct evidence.
Sample overlap AUD vs AUDIT-P: the correlation of Z_AUD(PAU2) and Z_X at SNPs with |Z| < 1 in both (as METAL OVERLAP)
is printed; it should be ~0 if UK Biobank is not in PAU2's AUD cohorts.
Usage (repo root): python analysis/02_loci/pau_aud_contrast.py --out results/comparison/pau/aud_vs_auditp
"""
import argparse

import numpy as np
import pandas as pd
from scipy.stats import norm

P2 = "results/external/PAU2/full"
AUD_META = "results/meta/per_ancestry/full/AUD_AoU_PAU2_eur_QCed_hetstd.tsv.gz"
LOCI = {"AUD": "results/comparison/vs_pau2/eur/independent_loci_vs_pau2.tsv",
        "PAU": "results/comparison/pau/PAU_EUR_loci_vs_pau2_and_aud.tsv"}
CHUNK = 2_000_000


def zstat(effect, p):
    return np.sign(effect) * norm.isf(np.clip(p, 1e-300, 1) / 2)


def std_beta(z, n, f):
    v = 2 * f * (1 - f) * (n + z ** 2)
    return z / np.sqrt(v), 1 / np.sqrt(v)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    aud_l = pd.read_csv(LOCI["AUD"], sep="\t")
    pau_l = pd.read_csv(LOCI["PAU"], sep="\t")
    leads = pd.concat([aud_l[["lead_SNP", "nearest_gene"]].assign(selected="AUD"),
                       pau_l[["lead_SNP", "nearest_gene"]].assign(selected="PAU")])
    sel = leads.groupby("lead_SNP").agg(gene=("nearest_gene", "first"), selected=("selected", lambda s: "+".join(sorted(set(s)))))
    # locus-level membership: an AUD lead whose region is a PAU locus too (and vice versa) counts as "both"
    shared_aud = set(pau_l.aud_locus.dropna().str.split(";").explode())
    shared_pau = set(pau_l.loc[pau_l.aud_locus.notna(), "lead_SNP"])
    sel["locus_in"] = ["both" if (s in shared_aud or s in shared_pau) else r for s, r in zip(sel.index, sel.selected)]
    ids = set(sel.index)

    # PAU2 AUD and PAU EUR: leads + a null sample for the overlap check
    def read(f, keep):
        out, null = [], []
        for ch in pd.read_csv(f, sep="\t", chunksize=CHUNK, usecols=["SNP_ID", "Allele1", "Allele2", "EAF", "SampleSize",
                                                                       "Effect", "PValue"]):
            out.append(ch[ch.SNP_ID.isin(keep)])
            null.append(ch[pd.util.hash_pandas_object(ch.SNP_ID, index=False) % 20 == 0])  # same rsIDs in both files
        return pd.concat(out), pd.concat(null)
    pa, pa0 = read(f"{P2}/AUD_EUR_Aug2023.txt.gz", ids)
    pp, pp0 = read(f"{P2}/PAU_EUR_Aug2023.txt.gz", ids)

    def x_component(pa, pp):
        m = pa.merge(pp, on=["SNP_ID", "Allele1", "Allele2"], suffixes=("_A", "_P"))
        m["N_X"] = m.SampleSize_P - m.SampleSize_A
        m = m[m.N_X > 1e5].copy()
        m["Z_A2"] = zstat(m.Effect_A, m.PValue_A)
        zp = zstat(m.Effect_P, m.PValue_P)
        m["Z_X"] = (zp * np.sqrt(m.SampleSize_P) - m.Z_A2 * np.sqrt(m.SampleSize_A)) / np.sqrt(m.N_X)
        return m
    x0 = x_component(pa0, pp0)
    nul = x0[(x0.Z_A2.abs() < 1) & (x0.Z_X.abs() < 1)]
    rho = np.corrcoef(nul.Z_A2, nul.Z_X)[0, 1]
    print(f"Overlap check, PAU2 AUD vs AUDIT-P component: corr(Z) at |Z| < 1 in both = {rho:.4f} (n = {len(nul):,}; "
          f"METAL's OVERLAP estimator; ~0 = no shared samples); all SNPs corr = {np.corrcoef(x0.Z_A2, x0.Z_X)[0, 1]:.4f}")
    x = x_component(pa, pp)
    x["P_X"] = 2 * norm.sf(x.Z_X.abs())
    x["b_X"], x["se_X"] = std_beta(x.Z_X, x.N_X, x.EAF_P)

    # our AUD EUR meta (AoU + PAU2 AUD)
    am = []
    for ch in pd.read_csv(AUD_META, sep="\t", chunksize=CHUNK, usecols=["RSID", "Allele1", "Allele2", "Freq1", "Weight",
                                                                        "Zscore", "P-value"]):
        am.append(ch[ch.RSID.isin(ids)])
    am = pd.concat(am).sort_values("P-value").drop_duplicates("RSID")
    am["b_A"], am["se_A"] = std_beta(am.Zscore, am.Weight, am.Freq1)

    d = am.merge(x, left_on="RSID", right_on="SNP_ID")
    d["flip"] = np.where(d.Allele1_x.str.upper() == d.Allele1_y.str.upper(), 1,
                         np.where(d.Allele1_x.str.upper() == d.Allele2_y.str.upper(), -1, 0))
    n_bad = int((d.flip == 0).sum())
    d = d[d.flip != 0].copy()
    d["b_X"] *= d.flip
    d["Z_X"] *= d.flip
    # orient every lead to the AUD risk-increasing allele, so z_diff < 0 always means "weaker in AUDIT-P than expected"
    o = np.sign(d.b_A)
    for c in ["b_A", "Zscore", "b_X", "Z_X"]:
        d[c] *= o
    d = d.join(sel, on="RSID")

    cal = d[d.locus_in == "both"]
    k = (cal.b_A * cal.b_X / cal.se_X ** 2).sum() / (cal.b_A ** 2 / cal.se_X ** 2).sum()
    for _ in range(5):
        w = 1 / (cal.se_X ** 2 + k ** 2 * cal.se_A ** 2)
        k = (w * cal.b_A * cal.b_X).sum() / (w * cal.b_A ** 2).sum()
    d["z_diff"] = (d.b_X - k * d.b_A) / np.sqrt(d.se_X ** 2 + k ** 2 * d.se_A ** 2)
    d["P_diff"] = 2 * norm.sf(d.z_diff.abs())
    bonf = 0.05 / len(d)
    d["call"] = np.where(d.P_diff < bonf, np.where(d.z_diff < 0, "AUD-leaning", "AUDIT-P-leaning"), "")
    cols = ["RSID", "gene", "selected", "locus_in", "P-value", "Zscore", "b_A", "se_A", "Z_X", "P_X", "b_X", "se_X", "N_X",
            "z_diff", "P_diff", "call"]
    d = d[cols].rename(columns={"P-value": "P_AUD_meta", "Zscore": "Z_AUD_meta"}).sort_values("P_diff")
    d.to_csv(f"{a.out}.tsv", sep="\t", index=False)

    print(f"Leads: {len(ids)} (AUD EUR {len(aud_l)}, PAU EUR {len(pau_l)}); tested {len(d)} "
          f"(not in both PAU2 files or allele mismatch: {len(ids) - len(d)}; allele mismatch {n_bad})")
    print(f"k (AUDIT-P effect per AUD effect, standardised scale) from {len(cal)} leads at shared loci: {k:.3f}")
    print(f"Bonferroni P_diff < {bonf:.1e}: AUD-leaning {(d.call == 'AUD-leaning').sum()}, "
          f"AUDIT-P-leaning {(d.call == 'AUDIT-P-leaning').sum()}")
    for grp in ["AUD", "PAU", "both"]:
        g = d[d.locus_in == grp]
        print(f"  loci in {grp:4s}: n={len(g):3d}; median z_diff {g.z_diff.median():+.2f}; P_X < 0.05 in {(g.P_X < 0.05).mean():.0%}")
    pd.set_option("display.width", 220)
    print(d[d.P_diff < 0.01][["RSID", "gene", "locus_in", "P_AUD_meta", "P_X", "z_diff", "P_diff", "call"]].to_string(index=False))


if __name__ == "__main__":
    main()
