#!/bin/bash
# Meta-SAIGE on the package's example data (2 cohorts, chr7, GCK only), as in its README. Expect a table with
# lof / missense_lof rows at MAF 0.01 and 0.001 plus a Cauchy row, all with numeric P values.
set -o errexit -o nounset
cd /app
t=extdata/test_input
Rscript inst/scripts/RV_meta_GC.R \
  --num_cohorts 2 --trait_type binary --chr 7 --col_co 10 \
  --info_file_path ${t}/cohort1/LD_mat/cohort1_chr_7.marker_info.txt ${t}/cohort2/LD_mat/cohort2_chr_7.marker_info.txt \
  --gene_file_prefix ${t}/cohort1/LD_mat/cohort1_chr_7_ ${t}/cohort2/LD_mat/cohort2_chr_7_ \
  --gwas_path ${t}/cohort1/GWAS_summary/t2d_cohort1_step2_res_7.txt ${t}/cohort2/GWAS_summary/t2d_cohort2_step2_res_7.txt \
  --output_prefix /tmp/smoke_GCK.txt --verbose FALSE \
  --groupfile ${t}/groupfiles/UKBexomeOQFE_chr7.gene.anno.hg38_PlinkMatch_v2.txt \
  --annotation lof missense_lof --mafcutoff 0.01 0.001 --selected_genes GCK > /tmp/smoke.log 2>&1
cat /tmp/smoke_GCK.txt
