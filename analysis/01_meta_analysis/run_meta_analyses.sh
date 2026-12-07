#!/usr/bin/env bash
# Meta-analyses run outside the Workbench, on summary statistics (METAL 2011-03-25):
#   AUD_AoU_PAU2_cross_noSAS        primary cross-ancestry meta-analysis: the per-ancestry AoU + PAU2 meta-analyses of
#                                   EUR, AFR and EAS (Workbench notebook 05, raw METAL rows) + AoU AMR; SAMPLESIZE
#   AUD_inout_AoU_PAU2_cross_noSAS  the same for AUD-R
#   {AUD,AUD_inout}_AoU_cross_noSAS AoU alone, EUR AFR AMR EAS; STDERR (log-OR); TotalN = summed per-variant N_eff
#   PAU_AoU_PAU2_{eur,sas}          sensitivity: AoU AUD + PAU2 PAU (PAU2 PAU includes UK Biobank AUDIT-P)
#   PAU_AoU_PAU2_cross_noSAS        PAU EUR meta + AUD AFR, EAS metas + AoU AMR
#   PAU_AoU_PAU2_cross_ancestry     the same + the PAU SAS meta (sensitivity, with SAS)
# Each is followed by post_meta_qc.py, het_retest.py (SAMPLESIZE only) and the rsID-keyed GWS copies used by
# independent_loci.py. The per-ancestry AUD / AUD-R meta-analyses, the 5-group cross-ancestry meta-analysis with AoU
# SAS and the one without AoU AMR (sensitivity) are run on the Workbench (notebook 05, make_metal_inputs.py plan).
# Inputs:
#   $WS   Workbench per-ancestry meta-analyses: <name>_QCed.tsv.gz (kept rows, full/) and <name>_QCed.removed.tsv.gz
#   $G    annotated AoU GWAS files (annotate_regenie.py), prefix up to the ancestry
#   $P2   PAU2 summary statistics (AUD_{EUR,AFR}_Aug2023, AUD_EAS_2023Aug_rsids, PAU_{EUR,SAS}_Aug2023)
# Usage (repo root): bash analysis/01_meta_analysis/run_meta_analyses.sh
set -euo pipefail
S=analysis/01_meta_analysis
WB=workbench/scripts
METAL=${METAL:-metal}
PY=${PY:-python}
CHAIN=${CHAIN:-resources/liftover_chains/hg19ToHg38.over.chain.gz}
W=${W:-work/metal}
WS=${WS:-results/meta/per_ancestry}
G=${G:-results/gwas_aou/full/gwas_AUD_AUD_inout_bt_2026-10-24}
P2=${P2:-results/external/PAU2/full}
OUT=${OUT:-results/meta}
mkdir -p "$W" "$OUT/cross/inputs" "$OUT/pau/inputs"
METALCOLS=15   # MarkerName ... HetPVal: the first 15 columns of post_meta_qc.py outputs are METAL's

# 1. Inputs ----------------------------------------------------------------------------------------------------------
# raw per-ancestry meta-analyses = QCed kept rows + removed rows (METAL columns), and their positions
for ph in AUD AUD_inout; do for anc in eur afr eas; do
  n=${ph}_AoU_PAU2_${anc}
  { gzip -dc "$WS/full/${n}_QCed.tsv.gz" | cut -f1-$METALCOLS
    gzip -dc "$WS/${n}_QCed.removed.tsv.gz" | tail -n +2 | cut -f1-$METALCOLS; } > "$W/${n}_ws.tbl"
  gzip -dc "$WS/full/${n}_QCed.tsv.gz" |
    awk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; print "SNP","CHR","POS","CHR_hg38","POS_hg38","RSID"; next}
        {print $c["MarkerName"],$c["CHR"],$c["POS"],$c["CHR_hg38"],$c["POS_hg38"],$c["RSID"]}' | gzip -1 > "$W/${n}_ws.pos.tsv.gz"
done; done
# AoU METAL inputs (MAC >= 20 in cases and in controls) and position files
for ph in AUD AUD_inout; do for anc in eur afr amr eas sas; do
  $PY -I $WB/make_metal_inputs.py aou --min-mac-cc 20 --in "${G}_${anc}_Ancestry_3SD_ALL_${ph}_annotated.regenie.gz" \
      --out "$W/aou_${ph}_${anc}.metal_input"
done; done
for anc in eur afr amr eas sas; do
  $PY -I $S/aou_pos_file.py --in "${G}_${anc}_Ancestry_3SD_ALL_AUD_annotated.regenie.gz" --out "$W/aou_${anc}.pos.tsv.gz"
done
# PAU2 METAL inputs keyed as the AoU inputs (indels oriented by the AoU key)
for x in PAU_eur:PAU_EUR_Aug2023.txt.gz:eur PAU_sas:PAU_SAS_Aug2023.txt.gz:sas \
         AUD_afr:AUD_AFR_Aug2023.txt.gz:afr AUD_eas:AUD_EAS_2023Aug_rsids.txt.gz:eas; do
  IFS=: read -r name file anc <<< "$x"
  $PY -I $S/pau2_metal_input_nomap.py --in "$P2/$file" --aou-keys "$W/aou_AUD_${anc}.metal_input" \
      --out "$W/pau2_${name}.metal_input" --pos-out "$W/pau2_${name}.pos.tsv.gz"
done

# 2. METAL scripts ---------------------------------------------------------------------------------------------------
TBL="MARKERLABEL   MarkerName
ALLELELABELS  Allele1 Allele2
EFFECTLABEL   Zscore
PVALUELABEL   P-value
WEIGHTLABEL   Weight
FREQLABEL     Freq1"
INP="MARKERLABEL   SNP
ALLELELABELS  A1 A2
EFFECTLABEL   Beta
STDERRLABEL   SE
PVALUELABEL   P
WEIGHTLABEL   N
FREQLABEL     EAF"
head_() { printf '# %s\nGENOMICCONTROL OFF\nAVERAGEFREQ   ON\nMINMAXFREQ    ON\n' "$1"; }
tail_() { printf 'OUTFILE       %s .tbl\nANALYZE       HETEROGENEITY\nQUIT\n' "$1"; }
for ph in AUD AUD_inout; do
  n=${ph}_AoU_PAU2_cross_noSAS
  { head_ "$ph: AoU + PAU2 across ancestries without SAS, N_eff weighted; Direction = EUR, AFR, EAS, AMR"
    echo "SCHEME        SAMPLESIZE"; echo "$TBL"
    for anc in eur afr eas; do echo "PROCESS       $W/${ph}_AoU_PAU2_${anc}_ws.tbl"; done
    echo "$INP"; echo "PROCESS       $W/aou_${ph}_amr.metal_input"; tail_ "$W/$n"; } > "$W/$n.metal"
  n=${ph}_AoU_cross_noSAS
  { head_ "$ph: AoU alone across ancestries without SAS, inverse-variance (log-OR); Direction = EUR, AFR, AMR, EAS"
    echo "SCHEME        STDERR"; echo "$INP"; echo "CUSTOMVARIABLE TotalN"; echo "LABEL         TotalN AS N"
    for anc in eur afr amr eas; do echo "PROCESS       $W/aou_${ph}_${anc}.metal_input"; done; tail_ "$W/$n"; } > "$W/$n.metal"
done
for x in PAU:PAU_eur:eur PAU:PAU_sas:sas AUD:AUD_afr:afr AUD:AUD_eas:eas; do   # PAU2 processed first
  IFS=: read -r ph p2 anc <<< "$x"
  $PY -I $WB/make_metal_inputs.py script --pau2 "$W/pau2_${p2}.metal_input" --aou "$W/aou_AUD_${anc}.metal_input" \
      --out "$W/${ph}_AoU_PAU2_${anc}" > "$W/${ph}_AoU_PAU2_${anc}.metal"
done
n=PAU_AoU_PAU2_cross_noSAS
{ head_ "PAU: AoU + PAU2 across ancestries without SAS; Direction = EUR, AFR, EAS, AMR"
  echo "SCHEME        SAMPLESIZE"; echo "$TBL"
  for x in PAU_AoU_PAU2_eur AUD_AoU_PAU2_afr AUD_AoU_PAU2_eas; do echo "PROCESS       $W/${x}1.tbl"; done
  echo "$INP"; echo "PROCESS       $W/aou_AUD_amr.metal_input"; tail_ "$W/$n"; } > "$W/$n.metal"
n=PAU_AoU_PAU2_cross_ancestry
{ head_ "PAU: AoU + PAU2 across ancestries with SAS; Direction = EUR, AFR, EAS, AMR, SAS"
  echo "SCHEME        SAMPLESIZE"; echo "$TBL"
  for x in PAU_AoU_PAU2_eur AUD_AoU_PAU2_afr AUD_AoU_PAU2_eas; do echo "PROCESS       $W/${x}1.tbl"; done
  echo "$INP"; echo "PROCESS       $W/aou_AUD_amr.metal_input"
  echo "$TBL"; echo "PROCESS       $W/PAU_AoU_PAU2_sas1.tbl"; tail_ "$W/$n"; } > "$W/$n.metal"

# 3. METAL (the PAU cross-ancestry meta-analysis reads the per-ancestry outputs, so it runs last) ----------------------
for n in AUD_AoU_PAU2_cross_noSAS AUD_inout_AoU_PAU2_cross_noSAS AUD_AoU_cross_noSAS AUD_inout_AoU_cross_noSAS \
         PAU_AoU_PAU2_eur PAU_AoU_PAU2_sas AUD_AoU_PAU2_afr AUD_AoU_PAU2_eas PAU_AoU_PAU2_cross_noSAS \
         PAU_AoU_PAU2_cross_ancestry; do
  "$METAL" < "$W/$n.metal" > "$W/$n.metal.log" 2>&1
  grep -q "^## Completed meta-analysis" "$W/$n.metal.log" || { echo "METAL failed: $n"; exit 1; }
done

# 4. Post-meta-analysis QC, heterogeneity re-test, rsID-keyed GWS copies -----------------------------------------------
qc() {  # name, output folder, neff column ("" for SAMPLESIZE), position files...
  local n=$1 o=$2 nc=$3; shift 3
  local extra=; [ -n "$nc" ] && extra="--neff-col $nc"
  $PY -I $WB/post_meta_qc.py --in "$W/${n}1.tbl" --out "$W/${n}_QCed" $extra --pos-file "$@" --chain "$CHAIN"
  local final=${n}_QCed
  if [ -z "$nc" ]; then
    $PY -I $WB/het_retest.py test --metal-script "$W/$n.metal" --qc "$W/${n}_QCed"
    $PY -I $WB/het_retest.py apply --qc "$W/${n}_QCed" --out "$W/${n}_QCed_hetstd"
    final=${n}_QCed_hetstd
  fi
  cp "$W/$final".log "$W/$final.removed.tsv.gz" "$o/"; gzip -c "$W/$final.gws.tsv" > "$o/$final.gws.tsv.gz"
  $PY -I - "$o/$final.gws.tsv.gz" "$o/inputs/$final" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t", dtype={"CHR": str, "CHR_hg38": str}).rename(columns={"MarkerName": "KEY"})
d.insert(0, "MarkerName", d["RSID"])
d = d.dropna(subset=["MarkerName"]).sort_values("P-value").drop_duplicates("MarkerName")
d.to_csv(f"{sys.argv[2]}.rsid.gws.tsv.gz", sep="\t", index=False)
EOF
}
for ph in AUD AUD_inout; do
  qc ${ph}_AoU_PAU2_cross_noSAS "$OUT/cross" "" "$W"/${ph}_AoU_PAU2_{eur,afr,eas}_ws.pos.tsv.gz "$W/aou_amr.pos.tsv.gz"
  qc ${ph}_AoU_cross_noSAS "$OUT/cross" TotalN "$W"/aou_{eur,afr,amr,eas}.pos.tsv.gz
done
qc PAU_AoU_PAU2_cross_noSAS "$OUT/cross" "" "$W"/aou_{eur,afr,eas,amr}.pos.tsv.gz "$W"/pau2_{PAU_eur,AUD_afr,AUD_eas}.pos.tsv.gz
qc PAU_AoU_PAU2_eur "$OUT/pau" "" "$W/aou_eur.pos.tsv.gz" "$W/pau2_PAU_eur.pos.tsv.gz"
qc PAU_AoU_PAU2_sas "$OUT/pau" "" "$W/aou_sas.pos.tsv.gz" "$W/pau2_PAU_sas.pos.tsv.gz"
qc PAU_AoU_PAU2_cross_ancestry "$OUT/pau" "" "$W"/aou_{eur,afr,eas,amr,sas}.pos.tsv.gz \
    "$W"/pau2_{PAU_eur,AUD_afr,AUD_eas,PAU_sas}.pos.tsv.gz
