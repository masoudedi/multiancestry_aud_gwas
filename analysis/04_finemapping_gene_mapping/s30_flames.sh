#!/usr/bin/env bash
# S30. FLAMES v1.1.3 (Schipper et al. 2025) on the reported credible sets of the primary fine-mapping, one locus per
# signal (results/finemapping/<name>/v2/s17w_flames_in/<signal>.cred from s17w_signals.py: hg19 CHR:BP:A1:A2 and the
# signal's alpha).
#   1. MAGMA tissue relevance: gene-covar on the PoPS-annotation MAGMA (S22, Ensembl IDs, as PoPS and FLAMES use)
#      against GTEx v8 average log2 TPM per tissue (FLAMES resource gtex_v8_ts_avg_log2TPM.txt);
#   2. FLAMES annotate (hg19) with PoPS predictions (S22), MAGMA gene z (S22) and the tissue relevance; VEP and CADD
#      through the Ensembl / CADD REST APIs;
#   3. FLAMES scoring with the default model and weight (0.725 XGBoost, 0.275 PoPS);
#   4. <name>.s17w.flames.raw.tsv (all scored genes) and <name>.s17w.flames.preds.tsv (one prioritised gene per signal
#      where FLAMES makes a call: highest score and estimated cumulative precision >= 0.75, raw score > 0.134).
# FLAMES' Query_api.py was edited to use the CADD GRCh37-v1.7 API (the v1.6 endpoints return no data) and to retry
# CADD and VEP requests with time-outs. Loci without a protein-coding gene in the FLAMES window give no call.
#   bash s30_flames.sh AoU_PAU2_AUD_EUR
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source "$here/fm_config.sh"
n=$1
R=$(cd "$here/../.." && pwd)/results/finemapping/$n/v2
d=$FM_WORK/$n/s30
E=$FM_RES/envs/flames/bin/python
F=$FM_RES/src/FLAMES
mkdir -p "$d/annot" "$d/score"
if [ ! -s "$d/$n.magma_gtex_ts.gsa.out" ]; then
    "$MAGMA" --gene-results "$FM_WORK/$n/s22/$n.magma_pops.genes.raw" \
        --gene-covar "$FM_RES/flames/gtex_v8_ts_avg_log2TPM.txt" --out "$d/$n.magma_gtex_ts"
fi
# index with the annotated file of each signal (signals already annotated are skipped)
"$FM_PY" -I - "$R/s17w_flames_in/indexfile.txt" "$d" <<'EOF'
import os, sys
import pandas as pd
ix = pd.read_csv(sys.argv[1], sep="\t")
d = sys.argv[2]
ix["Annotfiles"] = [f"{d}/annot/FLAMES_annotated_{os.path.basename(f)[:-5]}.txt" for f in ix["Filename"]]
ix[["Filename", "Annotfiles", "signal_id"]].to_csv(f"{d}/indexfile.txt", sep="\t", index=False)
ix[[not os.path.exists(a) for a in ix["Annotfiles"]]][["Filename", "signal_id"]].to_csv(f"{d}/indexfile_todo.txt", sep="\t", index=False)
EOF
if [ "$(wc -l < "$d/indexfile_todo.txt")" -gt 1 ]; then
    (cd "$F" && "$E" FLAMES.py annotate -o "$d/annot" -a "$FM_RES/flames/Annotation_data/" -p "$R/$n.pops.preds" \
        -m "$FM_WORK/$n/s22/$n.magma_pops.genes.out" -mt "$d/$n.magma_gtex_ts.gsa.out" -id "$d/indexfile_todo.txt") \
        >> "$d/annotate.log" 2>&1
fi
(cd "$F" && "$E" FLAMES.py FLAMES -id "$d/indexfile.txt" -o "$d/score" -f "$n.s17w.flames") > "$d/score.log" 2>&1
"$FM_PY" -I - "$d" "$n" "$R" <<'EOF'
import sys
import pandas as pd
d, n, R = sys.argv[1:]
ix = pd.read_csv(f"{d}/indexfile.txt", sep="\t").set_index("Annotfiles")["signal_id"]
for src, dst in (("raw", "raw"), ("pred", "preds")):
    t = pd.read_csv(f"{d}/score/{n}.s17w.flames.{src}", sep="\t")
    t.insert(0, "signal_id", t["filename"].map(ix))
    t = t.drop(columns=["locus", "filename"])
    t.to_csv(f"{R}/{n}.s17w.flames.{dst}.tsv", sep="\t", index=False)
raw = pd.read_csv(f"{R}/{n}.s17w.flames.raw.tsv", sep="\t")
pr = pd.read_csv(f"{R}/{n}.s17w.flames.preds.tsv", sep="\t")
print(f"{n}: {len(ix)} signals; scored {raw['signal_id'].nunique()} (no protein-coding gene in window: "
      f"{', '.join(sorted(set(ix) - set(raw['signal_id'])))}); FLAMES call {len(pr)} signals, "
      f"{pr['symbol'].nunique()} genes; median estimated precision {pr['estimated_cumulative_precision'].median():.2f}")
EOF
fm_log "S30 done"
