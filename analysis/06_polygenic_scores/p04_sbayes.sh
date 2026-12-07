#!/bin/bash
# SBayesR and SBayesRC weights (PGC-MDD 2025 EUR-arm methods), GCTB 2.5.5 with the UKB EUR HapMap3 eigen-decomposed
# LD reference (ukbEUR_HM3, the GCTB-recommended reference; PGC-MDD used the older banded sbr_ldmatrix) and, for
# SBayesRC, the 96 baseline-LD v2.2 functional annotations.
#   input SNP set = EUR-arm set: N_eff >= 0.8 max and MAF > 0.05 (p02 flags), effects on the N_eff standardised scale
#   1. --impute-summary   (GCTB's recommended QC + imputation of reference SNPs missing from the GWAS)
#   2. --sbayes R  and  --sbayes RC --annot annot_baseline2.2.txt
#   b and se of the imputed .ma are multiplied by SCALE = 1000 before step 2 (z unchanged; GCTB estimates the phenotypic
#   variance from b, se, N and freq, so the joint effects are scaled by the same factor). GCTB prints A1Effect with 6
#   decimals, and on the N_eff-standardised scale per-allele effects are ~1e-6..1e-3: unscaled, ~30 % of SNPs printed as
#   0.000000 and the rest keep 1-2 significant digits. p04b divides by SCALE.
#   3. weights for scoring: p04b_sbayes_weights.py (all snpRes SNPs, incl. imputed)
# Usage: bash p04_sbayes.sh <train name> <harmonised.tsv.gz> <outdir> [threads]
set -euo pipefail
TRAIN=$1; H=$2; OUT=$3; TH=${4:-8}
SCALE=1000   # must match p04b --scale
R=resources/finemapping/gctb
GCTB=${GCTB:-gctb}
LDM=$R/ukbEUR_HM3
ANNOT=$R/annot_baseline2.2.txt
PY=python
mkdir -p $OUT; cd $OUT
ts() { date '+%F %T'; }

echo "$(ts) [$TRAIN] .ma input (N80 & MAF05)"
gzip -dc $H | awk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; print "SNP","A1","A2","freq","b","se","p","N"; next}
  $c["N80"]==1 && $c["MAF05"]==1 {print $c["SNP"],$c["EA"],$c["OA"],$c["EAF"],$c["BETA"],$c["SE"],$c["P"],$c["N"]}' > ${TRAIN}.ma
echo "  $(($(wc -l < ${TRAIN}.ma) - 1)) SNPs"

echo "$(ts) [$TRAIN] impute-summary"
[ -s ${TRAIN}.imputed.ma ] || $GCTB --ldm-eigen $LDM --gwas-summary ${TRAIN}.ma --impute-summary --out ${TRAIN} --thread $TH > ${TRAIN}.impute.log 2>&1

echo "$(ts) [$TRAIN] b, se x $SCALE"
awk -v OFS='\t' -v s=$SCALE 'NR==1{$1=$1; print; next}{$5=$5*s; $6=$6*s; print}' ${TRAIN}.imputed.ma > ${TRAIN}.imputed.x${SCALE}.ma

echo "$(ts) [$TRAIN] SBayesR"
[ -s ${TRAIN}_SBayesR.snpRes ] || $GCTB --ldm-eigen $LDM --gwas-summary ${TRAIN}.imputed.x${SCALE}.ma --sbayes R --out ${TRAIN}_SBayesR --thread $TH > ${TRAIN}_SBayesR.log 2>&1

echo "$(ts) [$TRAIN] SBayesRC"
[ -s ${TRAIN}_SBayesRC.snpRes ] || $GCTB --ldm-eigen $LDM --gwas-summary ${TRAIN}.imputed.x${SCALE}.ma --sbayes RC --annot $ANNOT --out ${TRAIN}_SBayesRC --thread $TH > ${TRAIN}_SBayesRC.log 2>&1

echo "$(ts) [$TRAIN] done"
