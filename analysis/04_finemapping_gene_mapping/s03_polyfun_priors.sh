#!/usr/bin/env bash
# S3. Functional priors with PolyFun "approach 2" (as PGC-MDD 2025): L2-regularised S-LDSC on the genome-wide summary
# statistics with the 187 baselineLF2.2.UKB annotations and UK Biobank LD scores, --no-partitions -> per-SNP
# heritabilities (snpvar_ridge_constrained), used as prior causal probabilities. Priors for odd chromosomes are fitted
# on even ones and vice versa (PolyFun's scheme). The regression uses a random subset of SNPs (FM_S3_MAX_SNPS, default
# 2 M; s03_regression_ref.py) to fit in memory; fm_memguard stops it above FM_MEM_GB (18).
# Also writes PolyFun "approach 1" priors (precomputed from 15 UK Biobank traits) for the same variants.
#
#   s03_polyfun_priors.sh <name>                 inputs from $FM_WORK/<name>/s01, outputs to $FM_WORK/<name>/s03
#
# Outputs ($FM_WORK/<name>/s03/):
#   <name>.munged.parquet                     PolyFun munge (MAF > 0.001, MHC chr6:28-34 Mb removed)
#   regref/                                   regression-SNP subset of the LD scores and weights (+ symlinks)
#   <name>.<chr>.snpvar_ridge_constrained.gz  PolyFun output, per chromosome
#   <name>.annot_coeff_ridge.<chr>.txt        annotation coefficients (S-LDSC taus, per fit)
#   <name>.priors.tsv.gz                      CHR BP SNP A1 A2 SNPVAR (approach 2, all chromosomes)
#   <name>.priors_ukb_meta.tsv.gz             CHR BP SNP A1 A2 SNPVAR (approach 1; variants not in UKB dropped)
#   <name>.s03.log
# Variants that are not among the ~19 M UK Biobank annotated variants get no prior here (--allow-missing); the
# fine-mapping gives them the median prior of their region.
set -euo pipefail
source "$(dirname "$0")/fm_config.sh"

name=${1:?usage: s03_polyfun_priors.sh <name>}
in=$FM_WORK/$name/s01/$name.polyfun_in.tsv.gz
out=$FM_WORK/$name/s03
mkdir -p "$out"
log=$out/$name.s03.log
[ -s "$in" ] || { echo "missing $in (run S1)"; exit 1; }
[ -e "$POLYFUN_LD.1.l2.ldscore.parquet" ] || { echo "missing PolyFun LD scores: $POLYFUN_LD.1.l2.ldscore.parquet"; exit 1; }
WLD=$(dirname "$POLYFUN_LD")/weights.UKB.
[ -e "${WLD}1.l2.ldscore.parquet" ] || { echo "missing PolyFun weights: ${WLD}1.l2.ldscore.parquet"; exit 1; }

{
fm_log "S3 PolyFun priors for $name"
fm_log "PolyFun $(git -C "$POLYFUN_DIR" log -1 --format='%h %cd' --date=short)"

# 1. munge (computes nothing new: Z and N come from S1; MAF filter and MHC removal as PolyFun does)
"$FM_PY" "$POLYFUN_DIR/munge_polyfun_sumstats.py" --sumstats "$in" --out "$out/$name.munged.parquet" \
    --min-info 0 --min-maf 0.001

# 2. L2-regularised S-LDSC, no SNP bins (approach 2). Regression SNPs: a random subset (FM_S3_MAX_SNPS, default
#    2 M) of the sumstats SNPs in UKB, because the full set needs > 55 GB (s03_regression_ref.py explains);
#    the priors are still computed for every UKB SNP from the full annotation files.
"$FM_PY" "$(dirname "$0")/s03_regression_ref.py" --ref "$POLYFUN_LD" --sumstats "$out/$name.munged.parquet" \
    --out "$out/regref" --max-snps "${FM_S3_MAX_SNPS:-2e6}"
fm_memguard "${FM_MEM_GB:-18}" "$FM_PY" "$POLYFUN_DIR/polyfun.py" --compute-h2-L2 --no-partitions --allow-missing \
    --output-prefix "$out/$name" --sumstats "$out/$name.munged.parquet" \
    --ref-ld-chr "$out/regref/$(basename "$POLYFUN_LD")." --w-ld-chr "$out/regref/weights.UKB."

# 3. approach 1 (precomputed UKB meta-analysis priors) for the same variants
"$FM_PY" "$POLYFUN_DIR/extract_snpvar.py" --allow-missing \
    --sumstats "$out/$name.munged.parquet" --out "$out/$name.priors_ukb_meta.tsv.gz"

# 4. one table + checks
"$FM_PY" - "$out" "$name" "$POLYFUN_LD" <<'EOF'
import glob, sys
import pandas as pd
out, name = sys.argv[1], sys.argv[2]
p = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{out}/{name}.*.snpvar_ridge_constrained.gz"))])
p = p[["CHR", "BP", "SNP", "A1", "A2", "SNPVAR"]].sort_values(["CHR", "BP"])
p.to_csv(f"{out}/{name}.priors.tsv.gz", sep="\t", index=False, float_format="%.5g")
m = pd.read_parquet(f"{out}/{name}.munged.parquet")
print(f"munged variants: {len(m):,}; with an approach-2 prior: {len(p):,} ({len(p) / len(m):.1%}); "
      f"chromosomes: {p['CHR'].nunique()}")
print(f"SNPVAR: min {p['SNPVAR'].min():.3g}, median {p['SNPVAR'].median():.3g}, max {p['SNPVAR'].max():.3g}; "
      f"max / median {p['SNPVAR'].max() / p['SNPVAR'].median():.1f}")
# check: per-SNP h2 of coding / conserved SNPs relative to all SNPs (should be > 1; PAU2 EUR: 4.5 and 7.9)
import pyarrow.parquet as pq
ld = sys.argv[3]
cols = ["BP", "A1", "A2", "Coding_UCSC_common", "Coding_UCSC_lowfreq", "Conserved_LindbladToh_common",
        "Conserved_LindbladToh_lowfreq"]
def k(d):  # position + alleles in either order
    return d["BP"].astype(str) + ":" + d[["A1", "A2"]].min(axis=1) + ":" + d[["A1", "A2"]].max(axis=1)
rows = []
for c in range(1, 23):
    an = pq.read_table(f"{ld}.{c}.annot.parquet", columns=cols).to_pandas()
    pc = p[p["CHR"] == c]
    rows.append(pc.assign(_k=k(pc)).merge(an.assign(_k=k(an)).drop(columns=["BP", "A1", "A2"]), on="_k"))
m = pd.concat(rows)
cod = (m["Coding_UCSC_common"] + m["Coding_UCSC_lowfreq"]) > 0
con = (m["Conserved_LindbladToh_common"] + m["Conserved_LindbladToh_lowfreq"]) > 0
mean = m["SNPVAR"].mean()
print(f"mean per-SNP h2 relative to all SNPs ({len(m):,} matched to the annotations): coding "
      f"{m.loc[cod, 'SNPVAR'].mean() / mean:.2f} ({cod.sum():,} SNPs), conserved "
      f"{m.loc[con, 'SNPVAR'].mean() / mean:.2f} ({con.sum():,} SNPs); should be > 1")
print("SNPVAR quantiles / minimum:", (p["SNPVAR"].quantile([.5, .75, .9, .99, 1]) / p["SNPVAR"].min()).round(1).to_dict())
EOF
fm_log "S3 done"
} 2>&1 | tee "$log"
