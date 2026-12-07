#!/usr/bin/env bash
# S8, GTEx v8 cis-sQTL panels: SMR + HEIDI against the GTEx v8 sQTL BESD files of the 24 tissues of the GTEx eQTL
# panel (Qi et al. 2022; panels GTEx_sQTL_<tissue> in config/smr_panels.tsv). Each tissue archive is downloaded,
# checked (bytes, md5), extracted, run through s08_smr.sh and deleted; only its .epi probe file is kept. The next
# archive downloads while SMR runs.
#
#   s08_gtex_sqtl.sh <name> <ancestry>
#
# Outputs: $FM_WORK/<name>/s08/GTEx_sQTL_<tissue>.smr, collected into <name>.gtex_sqtl.smr_* by s08_smr.sh. A tissue
# whose .smr exists is skipped. Disk: an archive unpacks to about 3.1 times its size, so extraction waits until 3.3 x
# the archive + FM_SQTL_MARGIN_GB (default 4) is free.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source "$here/fm_config.sh"

name=${1:?usage: s08_gtex_sqtl.sh <name> <ancestry>}
anc=${2:?ancestry}
manifest=$here/../downloads/gtex_v8_sqtl.tsv
dir=$FM_RES/smr/gtex_v8_sqtl
out=$FM_WORK/$name/s08
margin=${FM_SQTL_MARGIN_GB:-4}
log=$out/$name.s08_gtex_sqtl.log
mkdir -p "$dir/epi" "$out"

stamp() { date '+%Y-%m-%d %H:%M:%S'; }
say() { echo "$(stamp) $*" | tee -a "$log"; }
free_gb() { df -g "$dir" | awk 'NR==2 {print $4}'; }
fetch() {  # archive of one tissue (resumes a partial download); 0 if it is there and checked
    [ -s "$dir/sQTL_$1.zip" ] && return 0
    FM_ONLY="^sQTL_$1[.]zip\$" FM_CONNS=${FM_CONNS:-16} "$here/s00_download.sh" fetch "$manifest" 1 >/dev/null 2>&1
    [ -s "$dir/sQTL_$1.zip" ]
}
done_already() { [ -s "$out/GTEx_sQTL_$1.smr" ]; }
zip_gb() { awk -F'\t' -v f="sQTL_$1.zip" '$2 == f {print int($4 / 1e9) + 1}' "$manifest"; }   # archive size, GB (rounded up)

tissues=(); later=()   # tissues whose archive is already on disk go first
while IFS= read -r t; do
    if [ -s "$dir/sQTL_$t.zip" ] || [ -e "$dir/sQTL_$t/.extracted" ]; then tissues+=("$t"); else later+=("$t"); fi
done < <(grep -v '^#' "$manifest" | tail -n +2 | cut -f2 | sed 's/^sQTL_//; s/[.]zip$//')
tissues+=("${later[@]}")
n=${#tissues[@]}
say "GTEx v8 sQTL SMR for $name ($anc): $n tissues; free disk $(free_gb) GB"

pf_pid=; pf_t=
for ((i = 0; i < n; i++)); do
    t=${tissues[$i]}; panel=GTEx_sQTL_$t
    if done_already "$t"; then say "$panel: done already"; continue; fi
    if [ -n "$pf_pid" ] && [ "$pf_t" = "$t" ]; then wait "$pf_pid"; fi
    pf_pid=; pf_t=
    if ! fetch "$t"; then say "$panel: download FAILED (see $FM_RES/logs/download_gtex_v8_sqtl.log); skipped"; continue; fi
    need=$(( $(zip_gb "$t") * 23 / 10 + margin ))   # unpacked ~3.1-3.3x, of which the archive itself is already on disk
    w=0
    while [ "$(free_gb)" -lt "$need" ] && [ $w -lt 6 ]; do say "$panel: waiting for disk ($(free_gb) GB free < $need)"; sleep 600; w=$((w + 1)); done
    if [ "$(free_gb)" -lt "$need" ]; then say "$panel: not enough disk after 1 h; skipped (archive kept)"; continue; fi
    FM_ONLY="^sQTL_$t[.]zip\$" "$here/s00_download.sh" extract "$manifest" >/dev/null 2>&1
    if [ ! -e "$dir/sQTL_$t/.extracted" ]; then say "$panel: extract FAILED; archive kept"; continue; fi
    rm -f "$dir/sQTL_$t.zip"
    # next tissue downloads while SMR runs, if it fits
    for ((j = i + 1; j < n; j++)); do
        nt=${tissues[$j]}
        done_already "$nt" && continue
        if [ "$(free_gb)" -ge $(( $(zip_gb "$nt") + margin )) ]; then fetch "$nt" & pf_pid=$!; pf_t=$nt
        else say "GTEx_sQTL_$nt: not prefetched ($(free_gb) GB free)"; fi
        break
    done
    say "$panel: SMR start ($(du -sh "$dir/sQTL_$t" | cut -f1) extracted)"
    SMR_COLLECT_MAIN=0 "$here/s08_smr.sh" "$name" "$anc" "^$panel\$" >/dev/null 2>&1
    if done_already "$t"; then
        say "$panel: $(( $(wc -l <"$out/$panel.smr") - 1 )) probes tested"
        find "$dir/sQTL_$t" -name '*.epi' -exec cp {} "$dir/epi/" \;
        rm -rf "$dir/sQTL_$t"
    else   # files deleted anyway (disk); a rerun downloads the archive again
        say "$panel: SMR FAILED (see $out/$panel.chr*.stdout); extracted files deleted"
        rm -rf "$dir/sQTL_$t"
    fi
done
[ -n "$pf_pid" ] && wait "$pf_pid"
missing=0; for t in "${tissues[@]}"; do done_already "$t" || { say "not done: GTEx_sQTL_$t"; missing=$((missing + 1)); }; done
say "finished: $((n - missing)) of $n tissues; free disk $(free_gb) GB"
