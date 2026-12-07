#!/usr/bin/env bash
# SingleBrain single-nucleus brain eQTL panels for SMR and colocalisation: download the full associations (Zenodo
# 14908182, CC-BY 4.0) one cell type at a time, verify md5, convert with s08_make_singlebrain_besd.py (SMR BESD +
# extract for colocalisation), delete the raw file. Two cell types in parallel (SB_JOBS); finished ones are skipped.
#
#   bash s08_singlebrain_build.sh [celltype ...]
# Default cell types: the seven major ones (Ast End Ext IN MG OD OPC).
set -uo pipefail
source "$(dirname "$0")/fm_config.sh"
HERE=$(cd "$(dirname "$0")" && pwd)
D=$FM_RES/smr/singlebrain
mkdir -p "$D/raw"
EN=${EN_RES:-resources/enrichment}
WIN=$FM_WORK/AoU_PAU2_AUD_EUR/s02/windows.tsv
[ -s "$FM_WORK/AoU_PAU2_AUD_cross_noSAS/s02/windows.tsv" ] && WIN=$WIN,$FM_WORK/AoU_PAU2_AUD_cross_noSAS/s02/windows.tsv
CTS=${*:-Ast End Ext IN MG OD OPC}
API=https://zenodo.org/api/records/14908182
curl -s "$API" > "$D/zenodo14908182.json"

one() {
    local ct=$1 f=${1}_eqtl_full_assoc.tsv.gz
    [ -s "$D/SingleBrain_$ct.besd" ] && [ -s "$D/SingleBrain_$ct.coloc.tsv.gz" ] && { echo "[$ct] done already"; return 0; }
    local want got
    want=$("$FM_PY" -c "import json,sys;d=json.load(open(sys.argv[1]));print([x['checksum'].split(':')[1] for x in d['files'] if x['key']==sys.argv[2]][0])" "$D/zenodo14908182.json" "$f")
    echo "[$(date +%H:%M:%S)] [$ct] download"
    for try in 1 2 3; do
        curl -fL --retry 10 --retry-delay 10 --retry-all-errors -C - -s -S -o "$D/raw/$f" "$API/files/$f/content"
        got=$(md5 -q "$D/raw/$f")
        [ "$got" = "$want" ] && break
        echo "[$ct] md5 mismatch (try $try): got $got want $want"; rm -f "$D/raw/$f"
    done
    [ "$got" = "$want" ] || { echo "[$ct] FAILED download"; return 1; }
    echo "[$(date +%H:%M:%S)] [$ct] md5 OK, converting"
    if "$FM_PY" -I "$HERE/s08_make_singlebrain_besd.py" "$D/raw/$f" "$EN/sldsc_zenodo10515792/x/1000G_Phase3_frq" \
        "$EN/gene_maps/gencode.v47.basic.annotation.gtf.gz" "$WIN" "$D/SingleBrain_$ct" "$SMR"; then
        rm -f "$D/raw/$f"; echo "[$(date +%H:%M:%S)] [$ct] done"
    else
        echo "[$ct] FAILED conversion (raw file kept)"; return 1
    fi
}
export -f one; export D EN WIN API HERE FM_PY SMR
echo "[$(date +%H:%M:%S)] SingleBrain build: $CTS; windows $WIN"
printf '%s\n' $CTS | xargs -P "${SB_JOBS:-2}" -I{} bash -c 'one {}'
echo "[$(date +%H:%M:%S)] ALL DONE"
