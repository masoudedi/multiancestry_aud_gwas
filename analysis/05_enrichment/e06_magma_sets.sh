#!/usr/bin/env bash
# E06. MAGMA competitive gene-set analysis of the top-10 % specific genes of each tissue / cell type (PGC-MDD 2025):
# gene results from E01 (MAF >= 1 %, 35/10 kb, 1000G EUR, NCBI37.3), sets from E04 (Entrez IDs), MAGMA defaults
# (gene size, density and their logs as covariates; one-sided test, beta > 0).
#   e06_magma_sets.sh <gwas name> <dataset> [<dataset> ...]
set -euo pipefail
source "$(dirname "$0")/../../analysis/04_finemapping_gene_mapping/fm_config.sh"
EN_WORK=${EN_WORK:-work/enrichment}
name=$1; shift
raw=$EN_WORK/magma/$name.maf01.genes.raw
[ -s "$raw" ] || { echo "missing $raw (run E01)"; exit 1; }
mkdir -p "$EN_WORK/magma_sets"
for ds in "$@"; do
  "$MAGMA" --gene-results "$raw" --set-annot "$EN_WORK/annot/$ds/magma_sets.txt" --out "$EN_WORK/magma_sets/$name.$ds" > /dev/null
  echo "$name $ds: $(grep -vc '^#' "$EN_WORK/magma_sets/$name.$ds.gsa.out") lines"
done
