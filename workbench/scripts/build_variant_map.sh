#!/usr/bin/env bash
# Build one AoU + PAU2 variant map (hg19 + hg38 positions, dbSNP 156 rsIDs, all AoU/PAU2 IDs, METAL key);
# see build_variant_map.py. Run on the Workbench:
#   JOBS=4 bash build_variant_map.sh WORKDIR DBSNP_VCF HG38TOHG19_CHAIN PAU2_POSITION_TABLE AOU_FILE...
# AOU_FILE: AoU variant IDs (chr:pos:ref:alt, hg38), either a plain list with one ID per line (e.g. the union of the
# ancestry QC snplists) or REGENIE results (column 3 = ID is read). Plain or gzip. Several files are merged.
# DBSNP_PREFIX=chr if the dbSNP VCF names contigs chr1..chr22 (check: bcftools index -s DBSNP_VCF | head -2).
# Resumable: steps 1-2 are skipped if WORKDIR/aou and WORKDIR/pau2 exist, and chromosomes whose map exists are
# skipped (delete WORKDIR/map to redo them all). A failed chromosome is reported at the end; rerun to retry it.
# Output: WORKDIR/variant_map_aou_pau2.tsv.gz (+ .log): one row per variant; WORKDIR/map/ has the per-chromosome parts.
set -euo pipefail
W=$1; DBSNP=$2; CHAIN=$3; PAU2=$4; shift 4
JOBS=${JOBS:-4}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$W/map"

if ls "$W"/aou/*.ids >/dev/null 2>&1; then
  echo "1. AoU IDs already split ($W/aou), reusing" >&2
else
  echo "1. Union of AoU variant IDs, split by chromosome" >&2
  mkdir -p "$W/aou"
  for f in "$@"; do
    echo "   $f" >&2
    gzip -dcf "$f" | awk 'NF == 1 { print $1; next } NR > 1 && $1 != "CHROM" { print $3 }'
  done | awk -F: -v d="$W/aou" '{ c = $1; sub(/^chr/, "", c); print > (d "/chr" c ".raw") }'
  for f in "$W"/aou/*.raw; do sort -u "$f" > "${f%.raw}.ids" && rm "$f"; done
  wc -l "$W"/aou/*.ids | tail -1 >&2
fi

if ls "$W"/pau2/*.tsv >/dev/null 2>&1; then
  echo "2. PAU2 table already split ($W/pau2), reusing" >&2
else
  echo "2. PAU2 position table split by hg38 chromosome (no hg38 -> none.tsv)" >&2
  mkdir -p "$W/pau2"
  gzip -dc "$PAU2" | awk -F'\t' -v d="$W/pau2" 'NR == 1 { h = $0; next }
    { f = d "/" (($6 == "NA" || $6 == "") ? "none" : "chr" $6) ".tsv"
      if (!(f in seen)) { print h > f; seen[f] = 1 }
      print > f }'
fi

echo "3. One map per chromosome ($JOBS in parallel)" >&2
run_chr() {
  local c=$1 args=() out="$W/map/chr$1.tsv.gz"
  if [ -s "$out" ]; then echo "[chr$c] done before, skipped" >&2; return 0; fi
  if [ "$c" = none ]; then
    python3 "$HERE/build_variant_map.py" --chrom none --pau2 "$W/pau2/none.tsv" --out "$out"
  else
    [ -f "$W/aou/chr$c.ids" ] && args+=(--aou-ids "$W/aou/chr$c.ids" --chain "$CHAIN")
    [ -f "$W/pau2/chr$c.tsv" ] && args+=(--pau2 "$W/pau2/chr$c.tsv")
    python3 "$HERE/build_variant_map.py" --chrom "$c" "${args[@]}" --dbsnp "$DBSNP" --dbsnp-contig "${DBSNP_PREFIX:-}$c" --out "$out"
  fi
}
export -f run_chr
export W CHAIN DBSNP HERE DBSNP_PREFIX
CHROMS=$( (ls "$W/aou"; ls "$W/pau2") | sed -n 's/^chr\([0-9XYM]*\)\..*/\1/p; s/^none\.tsv$/none/p' | sort -u)
printf '%s\n' $CHROMS | xargs -P "$JOBS" -I{} bash -c 'run_chr {}' || true

missing=$(for c in $CHROMS; do [ -s "$W/map/chr$c.tsv.gz" ] || printf 'chr%s ' "$c"; done)
if [ -n "$missing" ]; then
  echo "FAILED (see the messages above): $missing; rerun the same command to retry only these" >&2
  exit 1
fi

echo "4. One file" >&2
OUT="$W/variant_map_aou_pau2.tsv.gz"
FIRST=$(ls "$W"/map/*.tsv.gz | sort -V | head -1)
{
  gzip -dc "$FIRST" | sed -n 1p
  for f in $(ls "$W"/map/*.tsv.gz | sort -V); do gzip -dc "$f" | tail -n +2; done
} | gzip > "$OUT"
cat "$W"/map/*.log > "${OUT%.tsv.gz}.log"
dups=$(gzip -dc "$OUT" | tail -n +2 | cut -f1 | sort | uniq -d | wc -l)
echo "Variants: $(gzip -dc "$OUT" | tail -n +2 | wc -l); duplicated keys: $dups (should be 0)" | tee -a "${OUT%.tsv.gz}.log" >&2
echo "Wrote $OUT" >&2
