#!/usr/bin/env bash
# S11. MAGMA gene analysis (SNP-wise mean model) with genes = gene body
# + 35 kb upstream / 10 kb downstream, and gene-set analyses for any set files given.
#
#   s11_magma.sh <name> <ancestry> [gene-set file ...]
#
# GWAS: $FM_WORK/<name>/s01/<name>.magma.tsv (SNP P N; per-SNP N = Weight / N_eff). LD reference: the MAGMA 1000G
# reference of the ancestry ($G1000_DIR, hg19; its .synonyms file maps merged rsIDs), with NCBI37.3 gene locations.
# MAGMA_BFILE=<plink prefix> and MAGMA_GENE_LOC=<gene.loc> override them (the build of the .bim and the gene
# locations must agree; e.g. 1000G hg38 + NCBI38.gene.loc). Gene-set files: MAGMA --set-annot format (one set per
# line: name gene IDs, Entrez IDs as in the gene locations), e.g. MSigDB, SynGO.
#
# Outputs ($FM_WORK/<name>/s11/): <name>.genes.out/.genes.raw (MAGMA), <name>.genes.tsv (symbol, P, Bonferroni),
# <name>.<set file stem>.gsa.out, <name>.s11.log. The SNP-to-gene annotation is cached per reference in
# $FM_WORK/magma_annot/.
set -euo pipefail
source "$(dirname "$0")/fm_config.sh"

name=${1:?usage: s11_magma.sh <name> <ancestry> [gene-set file ...]}
anc=${2:?ancestry}
shift 2
bfile=${MAGMA_BFILE:-$(g1000_prefix "$anc")}
geneloc=$MAGMA_GENE_LOC
pval=$FM_WORK/$name/s01/$name.magma.tsv
out=$FM_WORK/$name/s11
annot_dir=$FM_WORK/magma_annot
mkdir -p "$out" "$annot_dir"
[ -s "$pval" ] || { echo "missing $pval (run S1)"; exit 1; }
[ -e "$bfile.bed" ] || { echo "missing LD reference $bfile.bed (download g1000_$anc or set MAGMA_BFILE)"; exit 1; }
annot=$annot_dir/$(basename "$bfile").$(basename "$geneloc" .gene.loc).35_10

{
fm_log "S11 MAGMA for $name ($anc); reference $bfile; genes $geneloc; $("$MAGMA" --version 2>&1 | head -1)"
if [ ! -s "$annot.genes.annot" ]; then
    "$MAGMA" --annotate window=35,10 --snp-loc "$bfile.bim" --gene-loc "$geneloc" --out "$annot" >/dev/null
    fm_log "annotation: $(grep -m1 -i 'genes' "$annot.log" || true)"
fi
"$MAGMA" --bfile "$bfile" --gene-annot "$annot.genes.annot" --pval "$pval" use=SNP,P ncol=N \
    --out "$out/$name" >/dev/null
grep -iE "SNPs in data|valid SNP|genes|warning" "$out/$name.log" | head -8
for set in "$@"; do
    s=$(basename "$set"); s=${s%.*}
    "$MAGMA" --gene-results "$out/$name.genes.raw" --set-annot "$set" --out "$out/$name.$s" >/dev/null
    fm_log "gene sets $s: $(grep -c -v '^#' "$out/$name.$s.gsa.out" || true) lines in $out/$name.$s.gsa.out"
done
"$FM_PY" - "$out/$name.genes.out" "$geneloc" "$out/$name.genes.tsv" <<'EOF'
import sys
import pandas as pd
g = pd.read_csv(sys.argv[1], sep=r"\s+")
loc = pd.read_csv(sys.argv[2], sep=r"\s+", header=None, usecols=[0, 5], names=["GENE", "SYMBOL"], dtype={"GENE": str})
g["GENE"] = g["GENE"].astype(str)
g = g.merge(loc, on="GENE", how="left")
g["P_bonferroni"] = (g["P"] * len(g)).clip(upper=1)
g = g.sort_values("P")
g.to_csv(sys.argv[3], sep="\t", index=False, float_format="%.4g")
thr = 0.05 / len(g)
print(f"genes tested: {len(g):,}; Bonferroni threshold {thr:.2e}; significant: {(g['P'] < thr).sum()}")
print("top 25:", ", ".join(f"{s} ({p:.1e})" for s, p in zip(g["SYMBOL"].head(25), g["P"].head(25))))
ctl = ["ADH1B", "ADH1C", "ADH4", "GCKR", "SLC39A8", "FTO", "DRD2", "KLB", "ALDH2"]
c = g[g["SYMBOL"].isin(ctl)][["SYMBOL", "NSNPS", "ZSTAT", "P"]]
print("positive-control genes:\n" + c.to_string(index=False))
EOF
fm_log "S11 done"
} 2>&1 | tee "$out/$name.s11.log"
