#!/bin/bash
# Popcorn cross-population scores (Brown et al. 2016 AJHG 99:76; Python 3 port, github.com/brielin/Popcorn commit
# 20a29e8) for the cross-ancestry genetic correlation of AUD. Repo root:  bash analysis/03_heritability_rg/popcorn_scores.sh
# Reference: 1000 Genomes hg38 (resources/1000g_ref/1kg_hg38_<POP>_maf005; EUR 525, AFR 680, AMR 351, EAS 506 people),
#   biallelic SNVs, MAF >= 5 % in the population, MHC (chr6:25-34 Mb) excluded, per chromosome
#   (resources/ld_reference/popcorn_1kg_hg38_common/chr/). Scores over all such SNPs (LD with all common SNPs, as LDSC);
#   the fit uses the HapMap3 SNPs of the summary statistics.
# Settings: --maf 0.05 (Popcorn default and the paper's), 1,000 kb window (default), both genetic-effect (--gen_effect,
#   pge) and genetic-impact (pgi) scores, as PAU2 reported both.
# Pairs: EUR-AFR, EUR-AMR, AFR-AMR, EUR-EAS. Output: resources/ld_reference/popcorn_scores/<POP1>_<POP2>_<ge|gi>.cscore
set -euo pipefail
PC=popcorn
REF=resources/ld_reference/popcorn_1kg_hg38_common/chr
OUT=resources/ld_reference/popcorn_scores
mkdir -p $OUT/chr $OUT/logs
jobs=()
for pair in EUR:AFR EUR:AMR AFR:AMR EUR:EAS; do
  p1=${pair%:*}; p2=${pair#*:}
  for t in ge gi; do
    for c in $(seq 1 22); do
      f=$OUT/chr/${p1}_${p2}_${t}_chr$c.cscore
      [ -s "$f" ] && continue
      flag=""; [ $t = ge ] && flag="--gen_effect"
      jobs+=("$PC compute -v 1 $flag --maf 0.05 --SNPs_to_store 50000 --bfile1 $REF/${p1}_chr$c --bfile2 $REF/${p2}_chr$c $f > $OUT/logs/${p1}_${p2}_${t}_chr$c.log 2>&1")
    done
  done
done
echo "$(date '+%F %T') ${#jobs[@]} chromosome jobs"
J=$(mktemp -d)  # one script per job (macOS xargs -I limits the replacement to 255 bytes)
i=0; for j in "${jobs[@]}"; do i=$((i+1)); echo "$j" > $J/job_$i.sh; done
ls $J/job_*.sh 2>/dev/null | xargs -P 6 -n 1 bash
for pair in EUR_AFR EUR_AMR AFR_AMR EUR_EAS; do
  for t in ge gi; do
    n=$(ls $OUT/chr/${pair}_${t}_chr*.cscore 2>/dev/null | wc -l)
    [ "$n" -eq 22 ] || { echo "MISSING chromosomes for ${pair}_${t}: $n of 22"; continue; }
    for c in $(seq 1 22); do cat $OUT/chr/${pair}_${t}_chr$c.cscore; done > $OUT/${pair}_${t}.cscore
    echo "$(date '+%F %T') ${pair}_${t}: $(wc -l < $OUT/${pair}_${t}.cscore) SNPs"
  done
done
echo "$(date '+%F %T') done"
