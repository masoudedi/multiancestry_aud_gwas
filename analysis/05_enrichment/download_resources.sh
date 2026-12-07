#!/usr/bin/env bash
# Download inputs for tissue / cell-type enrichment (S-LDSC + MAGMA gene-property).
# Data go outside the repo, one directory per source:  $ROOT/<source>/
# Re-runnable: curl resumes partial files; checksums verified where the host publishes them.
# Usage:  nohup bash analysis/05_enrichment/download_resources.sh > resources/enrichment/download.log 2>&1 & disown
set -uo pipefail
ROOT=${ROOT:-resources/enrichment}
mkdir -p "$ROOT"
FAIL=0

get() {  # get <dir> <url> [outname]
  local dir="$ROOT/$1" url="$2" out="${3:-$(basename "${2%%\?*}")}"
  mkdir -p "$dir"
  echo "[$(date +%H:%M:%S)] GET $1/$out"
  if ! curl -fL --retry 10 --retry-delay 10 --retry-all-errors -C - -s -S -o "$dir/$out" "$url"; then
    # -C - fails with 416 when the file is already complete; retry once without resume
    if [[ -s "$dir/$out" ]]; then echo "  (resume refused; keeping existing file)"; else echo "  FAILED $url"; FAIL=1; fi
  fi
}

md5_check() {  # md5_check <file> <expected_hex>
  local got; got=$(md5 -q "$1")
  if [[ "$got" == "$2" ]]; then echo "  md5 OK $(basename "$1")"; else echo "  MD5 MISMATCH $(basename "$1") got $got want $2"; FAIL=1; fi
}

# ---------- 1. S-LDSC reference files (Zenodo 10515792, alkesgroup) ----------
Z=https://zenodo.org/api/records/10515792
ZDIR=sldsc_zenodo10515792
ZFILES="readme_baseline_versions.txt 1000G_Phase3_baseline_v1.2_ldscores.tgz 1000G_Phase3_baselineLD_v2.2_ldscores.tgz
1000G_Phase3_plinkfiles.tgz 1000G_Phase3_weights_hm3_no_MHC.tgz 1000G_Phase3_frq.tgz hm3_no_MHC.list.txt GRCh38.tgz"
curl -s "$Z" > "$ROOT/zenodo10515792.json"
for f in $ZFILES; do
  get $ZDIR "$Z/files/$f/content" "$f"
  want=$(python3 -c "import json,sys;d=json.load(open(sys.argv[1]));print([x['checksum'].split(':')[1] for x in d['files'] if x['key']==sys.argv[2]][0])" "$ROOT/zenodo10515792.json" "$f")
  md5_check "$ROOT/$ZDIR/$f" "$want"
done

# ---------- 2. GTEx v11 (final release; GENCODE v47; public GCS bucket adult-gtex) ----------
G=https://storage.googleapis.com/adult-gtex
for p in bulk-gex/v11/rna-seq/GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_median_tpm.gct.gz \
         bulk-gex/v11/rna-seq/GTEx_Analysis_2026-05-19_v11_RNASeQCv2.4.3_gene_tpm.gct.gz \
         bulk-gex/v11/rna-seq/description.tsv \
         bulk-gex/v11/rna-seq/README_LCM_pilot.txt \
         annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt \
         annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SampleAttributesDD.xlsx \
         annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt \
         annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDD.xlsx \
         annotations/v11/metadata-files/GTEx_Analysis_v11_Sample_Tissue_Changes_From_v8.txt; do
  get gtex_v11 "$G/$p"
  # GCS publishes base64 md5 in object metadata
  enc=$(python3 -c "import urllib.parse,sys;print(urllib.parse.quote(sys.argv[1],safe=''))" "$p")
  want=$(curl -s "https://storage.googleapis.com/storage/v1/b/adult-gtex/o/$enc" | python3 -c "import json,sys,base64;print(base64.b64decode(json.load(sys.stdin)['md5Hash']).hex())" 2>/dev/null)
  if [[ -n "$want" ]]; then md5_check "$ROOT/gtex_v11/$(basename "$p")" "$want"
  else  # composite objects have no md5 (crc32c only): check the size
    wsz=$(curl -s "https://storage.googleapis.com/storage/v1/b/adult-gtex/o/$enc" | python3 -c "import json,sys;print(json.load(sys.stdin)['size'])")
    gsz=$(stat -f %z "$ROOT/gtex_v11/$(basename "$p")")
    if [[ "$gsz" == "$wsz" ]]; then echo "  size OK $(basename "$p") (no md5 on host)"; else echo "  SIZE MISMATCH $(basename "$p") $gsz vs $wsz"; FAIL=1; fi
  fi
done

# ---------- 3. Siletti 2023 human brain atlas (Linnarsson lab): genes x clusters aggregate + annotation tables ----------
get siletti2023 "https://www.dropbox.com/scl/fi/tptj8x85e2cxqeycfiuv2/adult_human_20221007_Pool_Clean.agg.loom?rlkey=ou88fbu0exgn6okh4h3hrqfub&st=4p0jfd91&dl=1" adult_human_20221007_Pool_Clean.agg.loom
for t in cluster_annotation.xlsx subcluster_annotation.xlsx dissections.xlsx donors.xlsx samples.xlsx; do
  get siletti2023 "https://raw.githubusercontent.com/linnarsson-lab/adult-human-brain/main/tables/$t"
done
# Allen ABC copy of the Siletti taxonomy (WHB) metadata, for cluster/supercluster labels and cell counts
A=https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com
for f in cluster.csv cluster_annotation_term.csv cluster_annotation_term_set.csv cluster_to_cluster_annotation_membership.csv; do
  get siletti2023/abc_WHB_taxonomy_20240330 "$A/metadata/WHB-taxonomy/20240330/$f"
done

# ---------- 4. Zeisel 2018 mouse nervous system (mousebrain.org is down; Bioconductor ExperimentHub copy, scRNAseq 2.6.0) ----------
# NB: experimenthub.bioconductor.org/fetch/<n> takes the rdatapath id (4749-4751 here), not the EH number; use the store directly.
EH=https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/scRNAseq/zeisel-nervous/2.6.0
get zeisel2018_experimenthub $EH/counts.rds EH4706_counts.rds
get zeisel2018_experimenthub $EH/rowdata.rds EH4707_rowdata.rds
get zeisel2018_experimenthub $EH/coldata.rds EH4708_coldata.rds

# ---------- 5. Newer atlases (optional; Allen Brain Cell Atlas, MapMyCells precomputed per-cluster stats) ----------
# HMBA basal ganglia, human (release 2026-10-31): striatum / reward circuitry
get hmba_bg_20261031 "$A/mapmycells/HMBA-BG-taxonomy/20261031/precomputed_stats.HMBA.BG.HUMAN.2026-10-31.h5"
for f in cluster.csv cluster_annotation_term.csv cluster_annotation_term_set.csv cluster_to_cluster_annotation_membership.csv cluster_annotation_to_abbreviation_map.csv abbreviation_term.csv; do
  get hmba_bg_20261031 "$A/metadata/HMBA-BG-taxonomy/20261031/$f"
done
# Allen whole mouse brain (Yao 2023; 5,322 clusters) — successor of Zeisel 2018
get allen_wmb_yao2023 "$A/mapmycells/WMB-taxonomy/20240831/precomputed_stats_ABC_revision_230821.h5"
for f in cluster.csv cluster_annotation_term.csv cluster_annotation_term_set.csv cluster_to_cluster_annotation_membership.csv views/cluster_annotation_term_with_counts.csv views/cluster_to_cluster_annotation_membership_pivoted.csv; do
  get allen_wmb_yao2023 "$A/metadata/WMB-taxonomy/20231215/$f"
done

# ---------- 6. Gene annotation / orthology / ID maps ----------
get gene_maps https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.basic.annotation.gtf.gz
get gene_maps https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/GRCh37_mapping/gencode.v47lift37.basic.annotation.gtf.gz
get gene_maps https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
get gene_maps https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt
get gene_maps https://raw.githubusercontent.com/jbryois/scRNA_disease/master/Code_Paper/Data/m2h.txt bryois2020_m2h.txt

echo "[$(date +%H:%M:%S)] DONE FAIL=$FAIL"
