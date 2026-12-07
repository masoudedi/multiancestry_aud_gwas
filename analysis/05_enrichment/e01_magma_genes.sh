#!/usr/bin/env bash
# E01. MAGMA gene analysis for the tissue / cell-type enrichment, PGC-MDD 2025 settings:
# SNPs with MAF >= 1 % (INFO is not available for the meta-analyses), genes = body + 35 kb up / 10 kb down,
# 1000G phase 3 EUR reference (MAGMA's g1000_eur, hg19) with NCBI37.3 gene locations (Entrez IDs), SNP-wise mean model.
# Same as S11 of analysis/04_finemapping_gene_mapping (s11_magma.sh) apart from the MAF filter (S11 uses all SNPs).
#
#   e01_magma_genes.sh <name>          name = AoU_PAU2_AUD_EUR | AoU_PAU2_AUD_cross_noSAS
# Input:  $FM_WORK/<name>/s01/<name>.std.tsv.gz (s01_prepare_inputs.py output)
# Output: $EN_WORK/magma/<name>.maf01.genes.{raw,out}
set -euo pipefail
source "$(dirname "$0")/../../analysis/04_finemapping_gene_mapping/fm_config.sh"
EN_WORK=${EN_WORK:-work/enrichment}
name=${1:?name}
out=$EN_WORK/magma; mkdir -p "$out"
std=$FM_WORK/$name/s01/$name.std.tsv.gz
pval=$out/$name.maf01.pval.tsv
"$FM_PY" -I - "$std" "$pval" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t", usecols=["SNP", "MAF", "P", "N"])
n0 = len(d)
d = d[d["SNP"].str.startswith("rs", na=False) & (d["MAF"] >= 0.01)]
n1 = len(d)
d = d.sort_values(["SNP", "N", "P"], ascending=[True, False, True]).drop_duplicates("SNP")
d[["SNP", "P", "N"]].to_csv(sys.argv[2], sep="\t", index=False)
print(f"rows {n0:,}; rsID and MAF >= 0.01: {n1:,}; unique rsIDs written: {len(d):,}")
EOF
bfile=$(g1000_prefix EUR)
annot=$FM_WORK/magma_annot/$(basename "$bfile").$(basename "$MAGMA_GENE_LOC" .gene.loc).35_10
[ -s "$annot.genes.annot" ] || "$MAGMA" --annotate window=35,10 --snp-loc "$bfile.bim" --gene-loc "$MAGMA_GENE_LOC" --out "$annot"
"$MAGMA" --bfile "$bfile" --gene-annot "$annot.genes.annot" --pval "$pval" use=SNP,P ncol=N --out "$out/$name.maf01" > /dev/null
grep -iE "valid SNP|genes containing|warning" "$out/$name.maf01.log" | head -5
echo "E01 done $name"
