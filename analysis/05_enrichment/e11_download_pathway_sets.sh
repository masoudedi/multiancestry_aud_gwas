#!/usr/bin/env bash
# E11. Download the gene sets for the pathway, synaptic and drug-target analyses (E12-E14):
#   MSigDB 2026.2 (GO BP / CC / MF and the canonical pathways of C2: Reactome, KEGG legacy and MEDICUS, WikiPathways,
#   BioCarta, PID), Entrez IDs and symbols;
#   SynGO 1.3 (complete data release + the portal's "brain expressed" background, GTEx v7 brain);
#   HGNC complete set (symbol / Entrez / Ensembl mapping);
#   DRUGSETS (Bell et al., VU Amsterdam; drug and mechanism-of-action gene sets for MAGMA), pinned commit.
# Data go to $ROOT/pathways/<source>/ (outside the repo); a manifest with sizes and md5 is written for each run.
# Usage: bash analysis/05_enrichment/e11_download_pathway_sets.sh
set -uo pipefail
ROOT=${ROOT:-resources/enrichment}/pathways
TOOLS=${TOOLS:-tools}
MSIG_REL=2026.2.Hs
DRUGSETS_COMMIT=${DRUGSETS_COMMIT:-e8ef219ddd3db24194c067662aa4fe308daf1d63}  # pinned commit
mkdir -p "$ROOT"
FAIL=0

get() {  # get <dir> <url> [outname]
  local dir="$ROOT/$1" url="$2" out="${3:-$(basename "${2%%\?*}")}"
  mkdir -p "$dir"
  echo "[$(date +%H:%M:%S)] GET $1/$out"
  if ! curl -fL --retry 5 --retry-delay 10 --retry-all-errors -s -S -o "$dir/$out" "$url"; then
    echo "  FAILED $url"; FAIL=1
  fi
}

# ---------- 1. MSigDB ----------
M=https://data.broadinstitute.org/gsea-msigdb/msigdb/release/$MSIG_REL
for c in c5.go.bp c5.go.cc c5.go.mf c2.cp; do
  for id in entrez symbols; do get msigdb_$MSIG_REL "$M/$c.v${MSIG_REL%.Hs}.Hs.$id.gmt"; done
done

# ---------- 2. SynGO 1.3 ----------
get syngo1.3 https://www.syngoportal.org/data/syngo1.3_complete_data.zip
get syngo1.3 https://www.syngoportal.org/data/background_brain.json
(cd "$ROOT/syngo1.3" && rm -rf complete && mkdir complete && unzip -q -o syngo1.3_complete_data.zip -d complete) || FAIL=1

# ---------- 3. HGNC ----------
get hgnc https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt

# ---------- 4. DRUGSETS ----------
if [[ ! -d "$TOOLS/drugsets/.git" ]]; then
  git clone -q https://github.com/nybell/drugsets.git "$TOOLS/drugsets" || FAIL=1
fi
(cd "$TOOLS/drugsets" && git fetch -q && git checkout -q "$DRUGSETS_COMMIT" && echo "drugsets commit $(git rev-parse HEAD)") || FAIL=1

# ---------- manifest ----------
man=$ROOT/manifest_$(date +%Y-%m-%d).tsv
printf "file\tbytes\tmd5\n" > "$man"
find "$ROOT" -type f ! -name 'manifest_*' ! -path '*/complete/*' | sort | while read -r f; do
  printf "%s\t%s\t%s\n" "${f#$ROOT/}" "$(stat -f %z "$f")" "$(md5 -q "$f")" >> "$man"
done
echo "manifest: $man"
[[ $FAIL == 0 ]] && echo "E11 done" || { echo "E11 finished with failures"; exit 1; }
