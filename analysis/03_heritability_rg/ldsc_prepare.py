#!/usr/bin/env python3
"""
LDSC input (SNP A1 A2 Z N) from our summary statistics, with the filters of LDSC's munge_sumstats.py, keyed on rsID and
restricted to the SNPs of the ancestry's Pan-UKB LD scores (HapMap3). Every filter is counted in <out>.log.

Formats (found from the header):
  regenie  AoU annotated REGENIE (annotate_regenie.py): RSID, ALLELE1 (effect), ALLELE0, A1FREQ, INFO, BETA, CHISQ, N_EFF.
           Z = sign(BETA) * sqrt(CHISQ) (the test statistic REGENIE reports, Firth where used); N = N_EFF.
  meta     post_meta_qc.py / het_retest.py kept file (METAL SAMPLESIZE): RSID, Allele1 (effect), Allele2, Freq1,
           Zscore, Weight. Z = Zscore; N = Weight (summed N_eff).
  pau2     PAU2 public files: SNP_ID (rsID), Allele1 (= EA), Allele2, EAF, SampleSize (N_eff), Effect, SE.
           Z = Effect / SE (PAU2's Effect/SE are back-calculated from Z, so this gives Z exactly).
  std      external traits (rgx_fetch_opengwas.sh / rgx_external.py: OpenGWAS VCFs, PGC/GSCAN/CTG/GWAS Catalog files): SNP, A1 (effect), A2, FRQ,
           BETA, SE, N; or Z instead of BETA/SE. FRQ and N may be missing ("NA"): a missing N is replaced by --n-default
           (the study's N), a missing FRQ skips the MAF filter for that SNP (all LD-score SNPs are common in UKB).
N is the effective sample size everywhere, so the liability conversion needs --samp-prev 0.5.

Filters, in order (as munge_sumstats.py, defaults): missing or non-finite Z/N/freq; no rsID; INFO < 0.9 (REGENIE only;
AoU is WGS, INFO = 1); MAF < 0.01; not a SNV (alleles other than A/C/G/T); strand-ambiguous (A/T, C/G); not in the LD
scores; alleles differ from the LD-score reference (as --merge-alleles); duplicated rsID (the row with the largest N
kept); N < 90th percentile / 1.5.

Usage: python ldsc_prepare.py --in FILE --ld-scores UKBB.EUR.rsid.l2.ldscore.gz --out DIR/name
Writes DIR/name.sumstats.gz and DIR/name.log.
"""
import argparse
import gzip
import sys

import numpy as np
import pandas as pd

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--ld-scores", required=True, help="Pan-UKB UKBB.<pop>.rsid.l2.ldscore.gz (its SNP column)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--maf-min", type=float, default=0.01)
    ap.add_argument("--info-min", type=float, default=0.9)
    ap.add_argument("--n-default", type=float, default=None, help="std format: N for SNPs without one")
    ap.add_argument("--no-nmin", action="store_true",
                    help="skip the N < 90th percentile / 1.5 filter (PAU2's LDSC setting; sensitivity analysis only)")
    a = ap.parse_args()
    log = []

    def say(msg):
        print(msg, flush=True)
        log.append(msg)

    with gzip.open(a.inp, "rt") as fh:
        head = fh.readline()
    sep = "\t" if "\t" in head else " "
    cols = head.rstrip("\n").split(sep)
    if {"RSID", "ALLELE1", "ALLELE0", "CHISQ", "N_EFF"} <= set(cols):
        fmt, use = "regenie", ["RSID", "ALLELE1", "ALLELE0", "A1FREQ", "INFO", "BETA", "CHISQ", "N_EFF"]
    elif {"RSID", "Allele1", "Allele2", "Zscore", "Weight"} <= set(cols):
        fmt, use = "meta", ["RSID", "Allele1", "Allele2", "Freq1", "Zscore", "Weight"]
    elif {"SNP_ID", "Allele1", "Allele2", "SampleSize", "Effect", "SE"} <= set(cols):
        fmt, use = "pau2", ["SNP_ID", "Allele1", "Allele2", "EAF", "SampleSize", "Effect", "SE"]
    elif {"SNP", "A1", "A2", "FRQ", "N"} <= set(cols) and ({"BETA", "SE"} <= set(cols) or "Z" in cols):
        fmt, use = "std", ["SNP", "A1", "A2", "FRQ", "N"] + (["Z"] if "Z" in cols else ["BETA", "SE"])
    else:
        sys.exit(f"ERROR: unknown format: {cols[:12]}")
    say(f"Input: {a.inp} (format {fmt})")

    # LD-score SNPs and their alleles (the equivalent of munge_sumstats.py --merge-alleles): for a Pan-UKB rsID file
    # the alleles come from its chr:pos:ref:alt twin (UKBB.<pop>.l2.ldscore.gz, same rows in the same order; checked
    # here); for a .snplist (SNP A1 A2, e.g. w_hm3.snplist) from its columns. A SNP whose alleles differ from the
    # reference's (allowing a strand flip) is removed; otherwise LDSC --rg stops with "Incompatible alleles".
    if a.ld_scores.endswith(".rsid.l2.ldscore.gz"):
        r = pd.read_csv(a.ld_scores, sep="\t", usecols=["CHR", "SNP", "BP"])
        twin = pd.read_csv(a.ld_scores.replace(".rsid.l2.ldscore.gz", ".l2.ldscore.gz"), sep="\t", usecols=["CHR", "SNP", "BP"])
        if len(r) != len(twin) or not ((r.CHR.values == twin.CHR.values).all() and (r.BP.values == twin.BP.values).all()):
            sys.exit("ERROR: the rsID and chr:pos:ref:alt LD-score files are not row-aligned")
        al = twin.SNP.str.split(":", expand=True)
        ref = dict(zip(r.SNP, zip(al[2], al[3])))
    else:
        r = pd.read_csv(a.ld_scores, sep="\t")
        ref = dict(zip(r.SNP, zip(r.A1, r.A2)))
    ld = set(ref)
    say(f"LD-score SNPs: {len(ld):,} ({a.ld_scores}); alleles from "
        f"{'the chr:pos:ref:alt LD-score file' if a.ld_scores.endswith('.rsid.l2.ldscore.gz') else 'the SNP list'}")

    def alleles_match(snp, a1, a2):
        x = ref.get(snp)
        if x is None:
            return False
        s1, s2 = {a1, a2}, set(x)
        return s1 == s2 or {COMP.get(a1), COMP.get(a2)} == s2

    n = {}
    parts = []
    for ch in pd.read_csv(a.inp, sep=sep, usecols=use, dtype=str, chunksize=2_000_000, keep_default_na=False):
        num = lambda c: pd.to_numeric(ch[c], errors="coerce")
        if fmt == "regenie":
            d = pd.DataFrame({"SNP": ch["RSID"], "A1": ch["ALLELE1"], "A2": ch["ALLELE0"], "F": num("A1FREQ"),
                              "INFO": num("INFO"), "Z": np.sign(num("BETA")) * np.sqrt(num("CHISQ")), "N": num("N_EFF")})
        elif fmt == "meta":
            d = pd.DataFrame({"SNP": ch["RSID"], "A1": ch["Allele1"], "A2": ch["Allele2"], "F": num("Freq1"),
                              "INFO": np.nan, "Z": num("Zscore"), "N": num("Weight")})
        elif fmt == "pau2":
            d = pd.DataFrame({"SNP": ch["SNP_ID"], "A1": ch["Allele1"], "A2": ch["Allele2"], "F": num("EAF"),
                              "INFO": np.nan, "Z": num("Effect") / num("SE"), "N": num("SampleSize")})
        else:
            z = num("Z") if "Z" in ch else num("BETA") / num("SE")
            nn = num("N")
            if a.n_default is not None:
                n["N missing, set to --n-default"] = n.get("N missing, set to --n-default", 0) + int(nn.isna().sum())
                nn = nn.fillna(a.n_default)
            f = num("FRQ")
            n["frequency missing (MAF filter skipped)"] = n.get("frequency missing (MAF filter skipped)", 0) + int(f.isna().sum())
            d = pd.DataFrame({"SNP": ch["SNP"], "A1": ch["A1"], "A2": ch["A2"], "F": f.fillna(0.5),
                              "INFO": np.nan, "Z": z, "N": nn})
        d["A1"], d["A2"] = d["A1"].str.upper(), d["A2"].str.upper()
        steps = [
            ("rows", np.ones(len(d), bool)),
            ("missing or non-finite Z, N or frequency", np.isfinite(d["Z"]) & np.isfinite(d["N"]) & (d["N"] > 0) & np.isfinite(d["F"])),
            ("no rsID", d["SNP"].str.match(r"^rs\d+$", na=False)),
            (f"INFO < {a.info_min}", ~(d["INFO"] < a.info_min)),
            (f"MAF < {a.maf_min}", np.minimum(d["F"], 1 - d["F"]) >= a.maf_min),
            ("not a SNV", d["A1"].isin(list("ACGT")) & d["A2"].isin(list("ACGT"))),
            ("strand-ambiguous (A/T, C/G)", d["A1"].map(COMP) != d["A2"]),
            ("not in the LD scores", d["SNP"].isin(ld)),
            ("alleles differ from the LD-score reference (merge-alleles)",
             np.fromiter((alleles_match(x, y, z) for x, y, z in zip(d["SNP"], d["A1"], d["A2"])), bool, len(d))),
        ]
        keep = np.ones(len(d), bool)
        for name, ok in steps:
            ok = np.asarray(ok, bool)
            n[name] = n.get(name, 0) + int((keep & ~ok).sum()) if name != "rows" else n.get(name, 0) + len(d)
            keep &= ok
        parts.append(d.loc[keep, ["SNP", "A1", "A2", "Z", "N"]])
    d = pd.concat(parts, ignore_index=True)
    for name, k in n.items():
        if name == "rows" or "missing," in name or "MAF filter skipped" in name:
            say(f"  {name}: {k:,}")
        else:
            say(f"  removed, {name}: {k:,}")
    d = d.sort_values("N", ascending=False)
    dup = d["SNP"].duplicated()
    say(f"  removed, duplicated rsID (largest N kept): {int(dup.sum()):,}")
    d = d[~dup]
    n_min = d["N"].quantile(0.9) / 1.5
    low = d["N"] < n_min
    if a.no_nmin:
        say(f"  N filter skipped (--no-nmin); would have removed N < {n_min:,.1f}: {int(low.sum()):,}")
        low[:] = False
    else:
        say(f"  removed, N < 90th percentile / 1.5 = {n_min:,.1f}: {int(low.sum()):,}")
    d = d[~low]
    say(f"SNPs written: {len(d):,}; N median {d['N'].median():,.1f}, max {d['N'].max():,.1f}; "
        f"mean chi2 {np.mean(d['Z'] ** 2):.4f}; lambda_GC {np.median(d['Z'] ** 2) / 0.4549364:.4f}")
    d.to_csv(f"{a.out}.sumstats.gz", sep="\t", index=False, float_format="%.6g",
             compression={"method": "gzip", "compresslevel": 6})
    with open(f"{a.out}.log", "w") as fh:
        fh.write("\n".join(log) + "\n")
    print(f"Wrote {a.out}.sumstats.gz, {a.out}.log")


if __name__ == "__main__":
    main()
