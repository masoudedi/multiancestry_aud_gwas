#!/usr/bin/env bash
# S9. TWAS / PWAS with FUSION (Gusev et al. 2016) against every panel of config/fusion_panels.tsv of the GWAS ancestry,
# one FUSION.assoc_test.R run per panel and chromosome; then s09_collect.py: one table, per-panel and all-panel
# Bonferroni, gene symbols. FUSION's own coloc option is not used for the gene calls.
#
#   s09_fusion.sh <name> <ancestry> [panel regex]
#
# GWAS: $FM_WORK/<name>/s01/<name>.fusion.sumstats (SNP A1 A2 Z; rsIDs, hg19). FUSION matches SNPs by rsID and
# flips alleles against the LD reference; --max_impute 0.5 and --min_r2pred 0.7 (defaults).
# FUSION_JOBS parallel R processes (default 6).
#
# Outputs: $FM_WORK/<name>/s09/<panel>/chr<c>.dat (+ .log); $FM_WORK/<name>/s09/<name>.twas_all.tsv.gz,
# <name>.twas_significant.tsv, <name>.s09.log.
set -euo pipefail
source "$(dirname "$0")/fm_config.sh"

name=${1:?usage: s09_fusion.sh <name> <ancestry> [panel regex]}
anc=${2:?ancestry}
only=${3:-.}
gwas=$FM_WORK/$name/s01/$name.fusion.sumstats
out=$FM_WORK/$name/s09
jobs=${FUSION_JOBS:-6}
coloc_p=${FUSION_COLOC_P:-1e-4}
panels=${FUSION_PANELS:-$FM_REPO/analysis/04_finemapping_gene_mapping/config/fusion_panels.tsv}
fusion=${FUSION_DIR:-$FM_RES/src/fusion_twas}/FUSION.assoc_test.R
case $anc in EUR|trans) panel_anc=EUR ;; *) panel_anc=$anc ;; esac
panel_anc=${FUSION_PANEL_ANC:-$panel_anc}
mkdir -p "$out"
[ -s "$gwas" ] || { echo "missing $gwas (run S1)"; exit 1; }
gwasn=$(awk 'NR>1{print $3}' "$FM_WORK/$name/s01/$name.magma.tsv" | sort -g | awk '{a[NR]=$1} END{printf "%d", a[int((NR+1)/2)]}')

split_gwas() {
    mkdir -p "$out/gwas_chr"
    [ -s "$out/gwas_chr/$name.chr22.sumstats" ] && return 0
    "$FM_PY" - "$gwas" "$FM_WORK/$name/s01/$name.std.tsv.gz" "$out/gwas_chr/$name" <<'PY'
import sys
import pandas as pd
g = pd.read_csv(sys.argv[1], sep="\t")
chrom = pd.read_csv(sys.argv[2], sep="\t", usecols=["SNP", "CHR"]).drop_duplicates("SNP").set_index("SNP")["CHR"]
g["_c"] = g["SNP"].map(chrom)
for c, x in g.groupby("_c"):
    x.drop(columns="_c").to_csv(f"{sys.argv[3]}.chr{int(c)}.sumstats", sep="\t", index=False)
PY
}

{
split_gwas
fm_log "S9 FUSION for $name ($anc; $panel_anc panels); GWAS N for coloc (median) $gwasn; coloc for TWAS P < $coloc_p"
tasks=$out/tasks.txt; : >"$tasks"
grep -v '^#' "$panels" | tail -n +2 | awk -F'\t' -v re="$only" '$1 ~ re' | \
while IFS=$'\t' read -r panel qtl tissue wdir pos ldref panc source pn; do
    [ "$panc" = "$panel_anc" ] || continue
    [ -s "$FM_RES/$pos" ] || { fm_log "$panel: weights not extracted yet ($pos), skipped"; continue; }
    mkdir -p "$out/$panel" "$out/pos"
    # coloc needs the eQTL N: if the .pos has no N column, write a copy with N = the config's n
    if head -1 "$FM_RES/$pos" | tr '\t' '\n' | grep -qx N; then posf=$FM_RES/$pos
    else posf=$out/pos/$panel.pos; awk -v n="$pn" 'BEGIN{OFS="\t"} NR==1{print $0,"N"; next} {print $0,n}' "$FM_RES/$pos" >"$posf"; fi
    # ldref is under $FM_RES, or under $FM_WORK when written "FM_WORK:<path>" (dense 1000G split by chromosome)
    case $ldref in FM_WORK:*) ldref=$FM_WORK/${ldref#FM_WORK:} ;; *) ldref=$FM_RES/$ldref ;; esac
    for c in $(seq 1 22); do
        [ -s "$out/$panel/chr$c.dat" ] && continue
        echo "$panel $c $FM_RES/$wdir $posf $ldref" >>"$tasks"
    done
done
fm_log "$(wc -l <"$tasks" | tr -d ' ') panel-chromosome runs to do"
export FM_RSCRIPT fusion name out gwasn coloc_p
# FUSION finds its utils/ with here(), so it runs from its own (git) folder
cd "$(dirname "$fusion")"
xargs -P "$jobs" -L 1 bash -c '
    panel=$0; c=$1; wdir=$2; pos=$3; ldref=$4
    "$FM_RSCRIPT" "$fusion" --sumstats "$out/gwas_chr/$name.chr$c.sumstats" --weights "$pos" --weights_dir "$wdir" --ref_ld_chr "$ldref" \
        --chr "$c" --coloc_P "$coloc_p" --GWASN "$gwasn" --out "$out/$panel/chr$c.dat.tmp" \
        >"$out/$panel/chr$c.log" 2>&1 && mv "$out/$panel/chr$c.dat.tmp" "$out/$panel/chr$c.dat" \
        || echo "FAILED $panel chr$c (see $out/$panel/chr$c.log)"
' <"$tasks"
"$FM_PY" "$FM_REPO/analysis/04_finemapping_gene_mapping/s09_collect.py" --name "$name" --dir "$out" --panels "$panels" \
    --genemap "$FM_RES/gene_map/gene_map_hg38_hg19.txt"
fm_log "S9 done"
} 2>&1 | tee -a "$out/$name.s09.log"
