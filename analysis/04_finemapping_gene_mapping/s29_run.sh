#!/usr/bin/env bash
# S29 ColocBoost driver: inputs (s29_colocboost_prep.py; UK Biobank LD downloads for EUR) and fits (s29_colocboost.R),
# FM_S29_PAR (3) fits at a time as soon as a region's inputs exist; then s29_collect.py.
#   s29_run.sh [ANC ...]          default EUR AFR EAS
#   S29_FIT_ONLY=1 s29_run.sh EUR  only fit regions whose inputs exist, polling until the input process
#                                  ('s29_colocboost_prep.py prep') ends
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source "$here/fm_config.sh"
ancs=${*:-EUR AFR EAS}
par=${FM_S29_PAR:-3}
S=$FM_WORK/s29
mkdir -p "$S"
[ "${S29_FIT_ONLY:-0}" = 1 ] || {
    "$FM_PY" -I "$here/s29_colocboost_prep.py" qtl > "$S/qtl.log" 2>&1
    for a in $ancs; do "$FM_PY" -I "$here/s29_colocboost_prep.py" prep --anc "$a" >> "$S/prep_all.log" 2>&1; done &
}
fit_ready() {
    for a in $ancs; do
        for d in "$S/$a"/*/; do
            d=${d%/}
            [ -s "$d/info.tsv" ] && [ ! -s "$d/cb_status.tsv" ] && [ ! -e "$d/.fitting" ] && echo "$d"
        done
    done
}
while :; do
    todo=$(fit_ready)
    if [ -n "$todo" ]; then
        for d in $todo; do
            while [ "$(jobs -rp | wc -l)" -ge "$par" ]; do sleep 5; done
            touch "$d/.fitting"
            ( "$FM_RSCRIPT" "$here/s29_colocboost.R" "$d" > "$d/fit.log" 2>&1; rm -f "$d/.fitting"; grep -E "^(EUR|AFR|EAS) " "$d/fit.log" ) &
        done
        continue
    fi
    pgrep -f "s29_colocboost_prep.py prep" > /dev/null || { wait; [ -z "$(fit_ready)" ] && break; continue; }
    sleep 60
done
wait
"$FM_PY" -I "$here/s29_collect.py" $ancs
fm_log "S29 done"
