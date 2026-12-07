#!/usr/bin/env bash
# S22. PoPS (Weeks et al. 2023; FinucaneLab/pops v0.2) gene prioritisation scores.
# 1. the full feature matrix (PoPS.features.txt.gz, 18,383 genes x ~57k features) is split into 5,000-column files in
#    one streaming pass (PoPS's munger would otherwise load it whole);
# 2. munge_feature_directory.py -> .mat.*.npy chunks (once);
# 3. MAGMA on PoPS's gene annotation (Ensembl gene bodies, hg19, 1000G EUR; SNP-wise mean) per meta-analysis into
#    $FM_WORK/<name>/s22/<name>.magma_pops.genes.{out,raw};
# 4. pops.py with the default settings and PoPS's control features; leave-one-chromosome-out predictions.
#   bash s22_pops.sh AoU_PAU2_AUD_EUR [AoU_PAU2_AUD_cross_noSAS ...]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source "$here/fm_config.sh"
P=$FM_RES/pops
SRC=$FM_RES/src/pops
annot=$SRC/example/data/utils/gene_annot_jun10.txt
if [ ! -s "$P/munged/pops_features.rows.txt" ]; then
    mkdir -p "$P/features_raw" "$P/munged"
    fm_log "splitting the PoPS feature matrix"
    "$FM_PY" -I - "$P/PoPS.features.txt.gz" "$P/features_raw" <<'EOF'
import gzip, sys, os
src, out = sys.argv[1], sys.argv[2]
step = 5000
with gzip.open(src, "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    n = len(hdr) - 1
    chunks = [(i, min(i + step, n)) for i in range(0, n, step)]
    fhs = [open(os.path.join(out, f"features_{k:02d}.txt"), "w") for k in range(len(chunks))]
    for fh, (a, b) in zip(fhs, chunks):
        fh.write("\t".join([hdr[0]] + hdr[1 + a:1 + b]) + "\n")
    for line in f:
        t = line.rstrip("\n").split("\t")
        for fh, (a, b) in zip(fhs, chunks):
            fh.write("\t".join([t[0]] + t[1 + a:1 + b]) + "\n")
    for fh in fhs:
        fh.close()
print(n, "features in", len(chunks), "files")
EOF
    (cd "$SRC" && "$FM_PY" -I -W ignore munge_feature_directory.py --gene_annot_path "$annot" \
        --feature_dir "$P/features_raw/" --save_prefix "$P/munged/pops_features" --nan_policy zero --max_cols 5000)
    rm -rf "$P/features_raw"
fi
nchunk=$(ls "$P"/munged/pops_features.cols.*.txt | wc -l | tr -d ' ')
for name in "$@"; do
    W=$FM_WORK/$name/s22
    fm_log "PoPS $name ($nchunk feature chunks)"
    (cd "$SRC" && "$FM_PY" -I -W ignore pops.py --gene_annot_path "$annot" --feature_mat_prefix "$P/munged/pops_features" \
        --num_feature_chunks "$nchunk" --magma_prefix "$W/$name.magma_pops" \
        --control_features_path "$SRC/example/data/utils/features_jul17_control.txt" --out_prefix "$W/$name.pops")
    cp "$W/$name.pops.preds" "$W/$name.pops.coefs" "$FM_RESULTS/$name/v2/"
done
fm_log "S22 done"
