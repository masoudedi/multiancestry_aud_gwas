#!/bin/bash
# Step C of the external genetic-correlation screen: download one OpenGWAS dataset and make its LDSC input.
#   The VCF (GRCh37; effect allele = ALT; FORMAT ES:SE:LP:AF:SS:ID) is streamed, never stored: bcftools query
#   extracts rsID, ALT, REF, ES, SE, AF, SS; awk keeps the HapMap3 SNPs of the panel's Pan-UKB LD scores; then
#   ldsc_prepare.py (std format; N = SS, or the study N where SS is missing) writes <out>/munged/<id>.sumstats.gz.
#   One status line per dataset is appended to <out>/logs/fetch_status.tsv.
# Usage: bash rgx_fetch_opengwas.sh <out> <id> <panel EUR|AFR> <study N>
#   (called in parallel by run_heritability_rg.sh; signed download URLs come from POST /gwasinfo/files with the user's token)
set -uo pipefail
OUT=$1; ID=$2; PANEL=$3; NDEF=$4
PY=python
LD=resources/ld_reference/panukb/UKBB.ALL.ldscore/UKBB.$PANEL.rsid.l2.ldscore.gz
M=$OUT/munged/$PANEL; TMP=$OUT/tmp; mkdir -p $M $TMP $OUT/logs/munge
[ -s $M/$ID.sumstats.gz ] && exit 0
status() { printf '%s\t%s\t%s\t%s\n' "$(date '+%F %T')" "$ID" "$PANEL" "$1" >> $OUT/logs/fetch_status.tsv; }
TOKEN=$(cat ~/.config/opengwas/token)
URL=""
for k in 1 2 3; do
  URL=$(curl -s -m 120 -H "Authorization: Bearer $TOKEN" -X POST https://api.opengwas.io/api/gwasinfo/files -d "id=$ID" |
        python3 -c "import json,sys; d=json.load(sys.stdin); print(next(u for u in d[sys.argv[1]] if u.split('?')[0].endswith(sys.argv[1]+'.vcf.gz')))" "$ID" 2>/dev/null) && [ -n "$URL" ] && break
  sleep $((20 * k))
done
[ -z "$URL" ] && { status "FAIL no download URL"; exit 1; }
T=$TMP/$ID.$PANEL.tsv.gz
ok=0
for k in 1 2 3; do
  { printf 'SNP\tA1\tA2\tBETA\tSE\tFRQ\tN\n'
    curl -s -S --fail --retry 3 -m 3600 "$URL" |
      bcftools query -f '%ID\t%ALT\t%REF\t[%ES]\t[%SE]\t[%AF]\t[%SS]\n' 2>/dev/null |
      awk -F'\t' -v OFS='\t' 'NR==FNR{k[$1]=1;next} ($1 in k){for(i=4;i<=7;i++) if($i=="."||$i=="") $i="NA"; print}' \
        $OUT/ref/hm3_$PANEL.rsids - ; } | gzip -1 > $T
  rc=("${PIPESTATUS[@]}")
  n=$(gzip -dc $T | wc -l)
  [ "$n" -gt 100000 ] && { ok=1; break; }
  sleep $((30 * k))
done
[ $ok -eq 0 ] && { status "FAIL download (rows $n)"; rm -f $T; exit 1; }
if $PY -I analysis/03_heritability_rg/ldsc_prepare.py --in $T --ld-scores $LD --out $M/$ID --n-default $NDEF > /dev/null 2>$OUT/logs/munge/$ID.$PANEL.err; then
  mv $M/$ID.log $OUT/logs/munge/$ID.$PANEL.log; rm -f $OUT/logs/munge/$ID.$PANEL.err
  status "OK $(grep -o 'SNPs written: [0-9,]*' $OUT/logs/munge/$ID.$PANEL.log)"
else
  status "FAIL munge"
fi
rm -f $T
