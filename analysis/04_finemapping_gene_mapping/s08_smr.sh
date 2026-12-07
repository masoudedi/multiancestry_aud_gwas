#!/usr/bin/env bash
# S8. SMR + HEIDI of the GWAS against every xQTL panel of config/smr_panels.tsv (eQTL, sQTL, mQTL, caQTL, pQTL), then
# one table with the thresholds (s08_collect.py).
#
#   s08_smr.sh <name> <ancestry> [panel regex]
#
# GWAS: $FM_WORK/<name>/s01/<name>.ma (S1; b/se = BETA/SE). LD reference for HEIDI: the MAGMA 1000G reference of
# the ancestry ($G1000_DIR, hg19, rsIDs; SMR matches SNPs by rsID), or SMR_BFILE=<plink prefix>.
# Settings (SMR defaults unless noted): top cis-QTL P < 5e-8 (--peqtl-smr), HEIDI with up to 20 SNPs at
# P_QTL < 1.57e-3, cis window 2 Mb, allele frequency check --diff-freq 0.2 with --diff-freq-prop $SMR_DIFF_PROP
# (default 0.1).
# Panels whose BESD path has {chr} are run per chromosome and concatenated. Only panels of the GWAS ancestry are
# run (EUR and cross-ancestry GWAS: EUR panels; EAS: EAS; SMR_PANEL_ANC=EUR forces EUR panels).
#
# Outputs: $FM_WORK/<name>/s08/<panel>.smr (+ logs) and the collected tables
#   $FM_WORK/<name>/s08/<name>.smr_all.tsv.gz and <name>.smr_significant.tsv
set -euo pipefail
source "$(dirname "$0")/fm_config.sh"

name=${1:?usage: s08_smr.sh <name> <ancestry> [panel regex]}
anc=${2:?ancestry}
only=${3:-.}
gwas=$FM_WORK/$name/s01/$name.ma
bfile=${SMR_BFILE:-$(g1000_prefix "$anc")}
out=$FM_WORK/$name/s08
threads=${FM_THREADS:-8}
diffprop=${SMR_DIFF_PROP:-0.1}
# panels of the GWAS ancestry only (SMR / HEIDI assume the same LD in the QTL and GWAS samples); trans -> EUR
case $anc in
    EUR|trans) panel_anc=EUR ;;
    *) panel_anc=$anc ;;
esac
panel_anc=${SMR_PANEL_ANC:-$panel_anc}
mkdir -p "$out"
[ -s "$gwas" ] || { echo "missing $gwas (run S1)"; exit 1; }
[ -e "$bfile.bed" ] || { echo "missing LD reference $bfile.bed (download g1000_$anc or set SMR_BFILE)"; exit 1; }

run_smr() {  # besd prefix, output prefix [, reference, GWAS]
    "$SMR" --bfile "${3:-$bfile}" --gwas-summary "${4:-$gwas}" --beqtl-summary "$1" --out "$2" \
        --thread-num "$threads" --diff-freq 0.2 --diff-freq-prop "$diffprop" >"$2.stdout" 2>&1
}

# Per-chromosome panels: SMR reads the whole reference and GWAS on every run (~1 min each), so both are split by
# chromosome once: the reference into $FM_WORK/smr_ref/ (cached across runs), the GWAS into $out/gwas_chr/.
split_by_chr() {
    local refdir=$FM_WORK/smr_ref
    mkdir -p "$refdir" "$out/gwas_chr"
    for c in $(seq 1 22); do
        [ -e "$refdir/$(basename "$bfile").chr$c.bed" ] || \
            "$PLINK2" --bfile "$bfile" --chr "$c" --make-bed --out "$refdir/$(basename "$bfile").chr$c" >/dev/null
    done
    [ -s "$out/gwas_chr/$name.chr22.ma" ] || "$FM_PY" - "$gwas" "$FM_WORK/$name/s01/$name.std.tsv.gz" "$out/gwas_chr/$name" <<'PY'
import sys
import pandas as pd
ma = pd.read_csv(sys.argv[1], sep="\t")
chrom = pd.read_csv(sys.argv[2], sep="\t", usecols=["SNP", "CHR"]).drop_duplicates("SNP").set_index("SNP")["CHR"]
ma["_c"] = ma["SNP"].map(chrom)
for c, g in ma.groupby("_c"):
    g.drop(columns="_c").to_csv(f"{sys.argv[3]}.chr{int(c)}.ma", sep="\t", index=False)
PY
}

{
fm_log "S8 SMR for $name ($anc; $panel_anc panels); reference $bfile; SMR $("$SMR" 2>&1 | grep -m1 -i 'version' | sed 's/^\* *//')"
grep -v '^#' "$SMR_PANELS" | tail -n +2 | awk -F'\t' -v re="$only" '$1 ~ re' | \
while IFS=$'\t' read -r panel qtl tissue besd panc n source; do
    besd=$FM_RES/$besd
    [ "$panc" = "$panel_anc" ] || continue
    if [ -s "$out/$panel.smr" ]; then fm_log "$panel: done already"; continue; fi
    if [[ $besd == *"{chr}"* ]]; then
        [ -e "${besd//\{chr\}/22}.besd" ] || { fm_log "$panel: not downloaded / extracted yet, skipped"; continue; }
        split_by_chr
        rm -f "$out/$panel.smr.tmp"
        for c in $(seq 1 22); do
            b=${besd//\{chr\}/$c}
            [ -e "$b.besd" ] || { fm_log "$panel: no $b.besd, skipped"; continue; }
            run_smr "$b" "$out/$panel.chr$c" "$FM_WORK/smr_ref/$(basename "$bfile").chr$c" "$out/gwas_chr/$name.chr$c.ma" \
                || { fm_log "$panel chr$c FAILED, see $out/$panel.chr$c.stdout"; continue; }
            if [ -s "$out/$panel.chr$c.smr" ]; then
                if [ -s "$out/$panel.smr.tmp" ]; then tail -n +2 "$out/$panel.chr$c.smr"; else cat "$out/$panel.chr$c.smr"; fi >>"$out/$panel.smr.tmp"
            fi
        done
        [ -s "$out/$panel.smr.tmp" ] && mv "$out/$panel.smr.tmp" "$out/$panel.smr"
    else
        [ -e "$besd.besd" ] || { fm_log "$panel: not downloaded / extracted yet, skipped"; continue; }
        run_smr "$besd" "$out/$panel" || { fm_log "$panel FAILED, see $out/$panel.stdout"; continue; }
    fi
    if [ -s "$out/$panel.smr" ]; then
        fm_log "$panel ($qtl, $tissue): $(( $(wc -l <"$out/$panel.smr") - 1 )) probes tested"
    else
        fm_log "$panel: no probe tested (no cis-QTL with P < 5e-8 shared with the GWAS?)"
    fi
done
# SingleBrain single-nucleus panels are collected into their own tables (<name>.singlebrain.smr_*), and the GTEx v8
# sQTL panels (GTEx_sQTL_*, run by s08_gtex_sqtl.sh) into <name>.gtex_sqtl.smr_*.
main_panels=$out/.panels_main.tsv; sb_panels=$out/.panels_singlebrain.tsv; gs_panels=$out/.panels_gtex_sqtl.tsv
awk -F'\t' '/^#/ {next} !h++ || $1 !~ /^(SingleBrain|GTEx_sQTL)_/' "$SMR_PANELS" > "$main_panels"   # header + the rest
awk -F'\t' '/^#/ {next} !h++ || $1 ~ /^SingleBrain_/' "$SMR_PANELS" > "$sb_panels"
awk -F'\t' '/^#/ {next} !h++ || $1 ~ /^GTEx_sQTL_/' "$SMR_PANELS" > "$gs_panels"
# SMR_COLLECT_MAIN=0 (set by s08_gtex_sqtl.sh) leaves the main and SingleBrain tables as they are
if [ "${SMR_COLLECT_MAIN:-1}" = 1 ]; then
"$FM_PY" "$(dirname "$0")/s08_collect.py" --name "$name" --dir "$out" --panels "$main_panels" --res "$FM_RES"
fi
if [ "${SMR_COLLECT_MAIN:-1}" = 1 ] && ls "$out"/SingleBrain_*.smr >/dev/null 2>&1; then
    "$FM_PY" "$(dirname "$0")/s08_collect.py" --name "$name.singlebrain" --dir "$out" --panels "$sb_panels" --res "$FM_RES"
fi
if ls "$out"/GTEx_sQTL_*.smr >/dev/null 2>&1; then
    "$FM_PY" "$(dirname "$0")/s08_collect.py" --name "$name.gtex_sqtl" --dir "$out" --panels "$gs_panels" --res "$FM_RES" \
        --symbols-from "$main_panels"
fi
fm_log "S8 done"
} 2>&1 | tee -a "$out/$name.s08.log"
