#!/bin/bash
# dsub job (one per chromosome): AUD PRS for the AoU target groups from the srWGS ACAF BGEN (17.PRS.ipynb).
#   1. one pass over the chromosome's BGEN: the target individuals of all groups and the union of scoring variants
#      -> temporary pgen (the expensive BGEN read happens once, not once per group; as ldref_extract.sh in 16)
#   2. per target group: plink2 --score with that group's weight file, every score column in one pass, score sums
#      (the notebook adds the 22 chromosomes)
# dsub inputs: bgen, sample, prs_in (folder: prs_keep_<anc>.txt, prs_weights_<anc>.tsv.gz, prs_extract_ids.txt)
# env: chrom, ancs ("eur afr amr eas"). Output: out_path/prs_chr<chrom>_<anc>.{sscore,sscore.vars,log}
set -o errexit
set -o nounset
set -o pipefail

mkdir -p /mnt/data/work && cd /mnt/data/work   # the boot disk is 100 GB
echo "chr${chrom} start: $(date); $(df -h /mnt/data | tail -1)"
cat "${prs_in}"/prs_keep_*.txt | sort -u > union_keep.txt
wc -l union_keep.txt

plink2 \
  --bgen "${bgen}" ref-first \
  --sample "${sample}" \
  --keep union_keep.txt \
  --extract "${prs_in}/prs_extract_ids.txt" \
  --threads 8 \
  --memory 45000 \
  --make-pgen \
  --out "union_chr${chrom}"

for anc in ${ancs}; do
  w="${prs_in}/prs_weights_${anc}.tsv.gz"
  ncol=$( (zcat "${w}" || true) | awk -F'\t' 'NR==1{print NF; exit}')   # || true: SIGPIPE under pipefail
  plink2 \
    --pfile "union_chr${chrom}" \
    --keep "${prs_in}/prs_keep_${anc}.txt" \
    --score "${w}" 1 2 header-read cols=scoresums list-variants \
    --score-col-nums 3-${ncol} \
    --threads 8 \
    --memory 45000 \
    --out "${out_path}/prs_chr${chrom}_${anc}"
  echo "${anc}: $(($(wc -l < "${out_path}/prs_chr${chrom}_${anc}.sscore") - 1)) individuals, $(wc -l < "${out_path}/prs_chr${chrom}_${anc}.sscore.vars") variants used"
done
rm -f union_chr${chrom}.*
echo "chr${chrom} done: $(date)"
