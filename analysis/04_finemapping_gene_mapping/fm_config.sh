# Paths and tools for the fine-mapping and gene-mapping scripts. Sourced by the s*.sh scripts; every variable can be
# overridden from the environment (e.g. FM_WORK=/scratch/finemapping bash s03_polyfun_priors.sh ...).

FM_REPO=${FM_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}
FM_RES=${FM_RES:-resources/finemapping}      # reference data, tools and environments
FM_WORK=${FM_WORK:-work/finemapping}         # large intermediate files
FM_RESULTS=${FM_RESULTS:-$FM_REPO/results/finemapping} # result tables

# Python environment for PolyFun and the s*.py scripts: python 3.10, numpy<2, pandas<2, scipy, scikit-learn, pyarrow,
# bitarray, networkx, tqdm, pandas-plink, setuptools<70.
FM_PY=${FM_PY:-$FM_RES/envs/polyfun/bin/python}
FM_RSCRIPT=${FM_RSCRIPT:-$FM_RES/envs/finemap-r/bin/Rscript}   # susieR, coloc, data.table
POLYFUN_DIR=${POLYFUN_DIR:-$FM_RES/src/polyfun}

# Tools
SMR=${SMR:-smr}          # SMR 1.03 (github.com/jianyangqt/smr)
MAGMA=${MAGMA:-magma}    # MAGMA 1.10
PLINK2=${PLINK2:-plink2}

# Reference data
POLYFUN_LD=${POLYFUN_LD:-$FM_RES/polyfun/baselineLF_v2.2.UKB.polyfun/baselineLF2.2.UKB/baselineLF2.2.UKB}   # <prefix>.<chr>.annot.parquet etc.
MAGMA_GENE_LOC=${MAGMA_GENE_LOC:-$FM_RES/magma/NCBI37.3/NCBI37.3.gene.loc}
G1000_DIR=${G1000_DIR:-$FM_RES/magma/g1000}         # g1000_<anc>/g1000_<anc>.{bed,bim,fam,synonyms}, hg19, rsIDs
SMR_PANELS=${SMR_PANELS:-$FM_REPO/analysis/04_finemapping_gene_mapping/config/smr_panels.tsv}

g1000_prefix() {  # g1000_prefix EUR -> plink prefix of the MAGMA 1000G reference of that ancestry
    local a; a=$(echo "$1" | tr '[:upper:]' '[:lower:]')
    echo "$G1000_DIR/g1000_$a/g1000_$a"
}

fm_log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

# fm_memguard <GB> cmd args...: run cmd, kill it if its memory footprint (from macOS top) passes <GB>, and report the
# peak memory.
fm_memguard() {
    local limit=$1; shift
    "$@" &
    local pid=$! peak=0 m
    while kill -0 "$pid" 2>/dev/null; do
        m=$(top -l 1 -pid "$pid" -stats mem 2>/dev/null | tail -1 | awk '
            /[0-9]+G/ {sub("G\\+?",""); print int($1*1024); next}
            /[0-9]+M/ {sub("M\\+?",""); print int($1); next} {print 0}')
        [ "${m:-0}" -gt "$peak" ] && peak=$m
        if [ "${m:-0}" -gt $((limit * 1024)) ]; then
            kill "$pid"; wait "$pid" 2>/dev/null
            fm_log "KILLED: $1 used ${m} MB (> ${limit} GB). Lower the memory need (e.g. FM_S3_MAX_SNPS) or raise FM_MEM_GB."
            return 137
        fi
        sleep 10
    done
    wait "$pid"; local rc=$?
    fm_log "peak memory of $(basename "$1"): ${peak} MB"
    return $rc
}
