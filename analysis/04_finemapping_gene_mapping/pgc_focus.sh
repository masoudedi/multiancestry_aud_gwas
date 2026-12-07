#!/usr/bin/env bash
# TWAS gene fine-mapping with FOCUS (Mancuso et al. 2019; pyfocus 0.802) on the S9 FUSION weights, as in PGC-MDD 2025
# (github.com/psychiatric-genomics-consortium/mdd-wave3-meta, rules/twas.smk, scripts/twas/create_high_conf.R): one
# FOCUS database for all panels, `focus finemap --p-threshold 1e-4` on FOCUS's default independent regions '37:EUR'
# that hold a variant with P < 1e-4, 90% credible gene sets, FOCUS matched to FUSION per weight model, 1000 Genomes
# EUR LD (FUSION LDREF). High-confidence TWAS gene (pgc_assemble_s17w.py): TWAS P < 3.685926e-8, FOCUS PIP > 0.5 in the
# 90% credible set and colocalisation, MHC (chr6:26-34 Mb) excluded.
#
#   pgc_focus.sh <meta name>       e.g. AoU_PAU2_AUD_EUR
#
# Panels: FOCUS_ALL=1 (used in the paper) runs every panel of config/fusion_panels.tsv of the ancestry FOCUS_ANC (EUR
# default; AFR = the ARIC AA plasma PWAS with ARIC's AFR LD reference and pyfocus's grch37 EUR-AFR blocks), with its own
# database and output <name>.pgc_focus_all.tsv; without it, only the PGC-MDD panels (PsychENCODE and CMC DLPFC, GTEx v8
# brain, pituitary, adrenal, thyroid, blood). FOCUS_TWAS_BLOCKS=1 fine-maps only the default LD blocks that hold a
# TWAS-significant gene (blocks are fine-mapped independently, so their PIPs are unchanged).
# Environment: $FM_RES/envs/focus (python 3.11, pandas 2.2, numpy 1.26, sqlalchemy 1.3, pandas-plink 2.3; pyfocus 0.802
# with --no-deps). pyfocus 0.802 needs small compatibility edits for numpy >= 1.24 and pandas 2 (np.warnings ->
# warnings; keyword pivot(); pandas.read_sql of SQLAlchemy 1.3 queries; DataFrame.append -> pd.concat; optional cv2
# import), none of which changes the model. The FUSION .pos copies written here add the DIR column pyfocus reads.
# Outputs: $FM_WORK/pgc/focus/<name>[_all]/...; $FM_RESULTS/<name>/pgc/<name>.pgc_focus[_all].tsv
set -euo pipefail
source "$(dirname "$0")/fm_config.sh"
name=${1:?meta name}
E=$FM_RES/envs/focus/bin
ALL=${FOCUS_ALL:-0}
FANC=${FOCUS_ANC:-EUR}
if [ "$ALL" = 1 ]; then sfx=_all; else sfx=; fi
W=$FM_WORK/pgc/focus/$name$sfx; mkdir -p "$W/pos" "$W/out"
# rpy2 (FUSION .RDat reading) needs the env's R on PATH
export PATH=$E:$PATH R_HOME=$("$E/R" RHOME)
FOCUS_P=${FOCUS_P:-1e-4}
case $FANC in EUR) bfile=grch37.eur.loci.bed; loc=37:EUR; ldpre=$FM_RES/fusion/LDREF/LDREF/1000G.EUR. ;;
             AFR) bfile=grch37.eur.afr.loci.bed; ldpre=$FM_RES/fusion/aric/LDref/LDref/AFR/chr ;;
             *) echo "FOCUS_ANC must be EUR or AFR"; exit 1 ;; esac
blocks=$("$E/python" -c "import pyfocus, os; print(os.path.join(os.path.dirname(pyfocus.__file__), 'data/ld_blocks/$bfile'))")
[ "$FANC" = AFR ] && loc=$blocks

{
fm_log "FOCUS for $name (all panels: $ALL, ancestry $FANC)"
# 1. GWAS in FOCUS format (hg19), then FOCUS's own munge (its default filters)
if [ ! -s "$W/$name.focus.sumstats.gz" ]; then
    "$E/python" - "$FM_WORK/$name/s01/$name.std.tsv.gz" "$W/$name.focus_in.tsv" <<'PY'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t", usecols=["SNP", "CHR", "POS", "A1", "A2", "Z", "P", "N"])
d = d[d.SNP.str.startswith("rs")].drop_duplicates("SNP").rename(columns={"POS": "BP"})
d[["CHR", "SNP", "BP", "A1", "A2", "Z", "P", "N"]].to_csv(sys.argv[2], sep="\t", index=False)
PY
    "$E/focus" munge "$W/$name.focus_in.tsv" --output "$W/$name.focus" >"$W/munge.log" 2>&1
    rm -f "$W/$name.focus_in.tsv"
fi
# 2. LD blocks with a GWS variant; pos copies (with DIR) of PGC-MDD's panels restricted to genes near those blocks
"$E/python" - "$W/$name.focus.sumstats.gz" "$blocks" "$FM_REPO/analysis/04_finemapping_gene_mapping/config/fusion_panels.tsv" "$FM_RES" "$W/pos" "$FOCUS_P" "$ALL" "$FANC" <<'PY'
import sys, os, pandas as pd
gw, blocks, cfg, res, out, pthr, use_all, anc = sys.argv[1:9]
g = pd.read_csv(gw, sep="\t")
from scipy.stats import norm
g = g[g.Z.abs() > norm.isf(float(pthr) / 2)]   # the munged file keeps Z, not P
b = pd.read_csv(blocks, sep=r"\s+")
b.columns = ["chr", "start", "stop"][:len(b.columns)] + list(b.columns[3:])
b["chr"] = b.chr.astype(str).str.replace("chr", "")
hit = [r for r in b.itertuples() if ((g.CHR.astype(str) == r.chr) & (g.BP >= r.start) & (g.BP < r.stop)).any()]
hb = pd.DataFrame(hit)[["chr", "start", "stop"]]
hb.to_csv(f"{out}/../gws_blocks.tsv", sep="\t", index=False)
c = pd.read_csv(cfg, sep="\t", comment="#")
if use_all == "1":
    c = c[c.ancestry == anc]
else:
    c = c[c.panel.str.startswith("GTEx_Brain_") | c.panel.isin(["PsychENCODE_DLPFC", "CMC_DLPFC_expr", "CMC_DLPFC_splicing",
          "GTEx_Pituitary", "GTEx_Adrenal_Gland", "GTEx_Thyroid", "GTEx_Whole_Blood", "NTR_blood", "YFS_blood"])]
n_all = n_keep = 0
for r in c.itertuples():
    p = pd.read_csv(f"{res}/{r.pos}", sep=r"\s+")
    n_all += len(p)
    keep = pd.Series(False, index=p.index)
    for x in hb.itertuples():
        keep |= (p.CHR.astype(str) == x.chr) & (p.P1 >= x.start - 500_000) & (p.P0 <= x.stop + 500_000)
    p = p[keep].copy()
    p["DIR"] = f"{res}/{r.weights_dir}"
    p.to_csv(f"{out}/{r.panel}.pos", sep="\t", index=False)
    n_keep += len(p)
print(f"{len(hb)} LD blocks with a variant at P < {pthr}; weights kept {n_keep:,} of {n_all:,} ({c.panel.nunique()} panels)")
PY
# 3. import the weights into one FOCUS database (once per meta)
db=$W/pgc_panels.db; [ "$ALL" = 1 ] && db=$W/all_panels.db
have=""; [ -s "$db" ] && have=$(sqlite3 "$db" "select ref_name from refpanel" 2>/dev/null | tr '\n' ' ')
{
    grep -v '^#' "$FM_REPO/analysis/04_finemapping_gene_mapping/config/fusion_panels.tsv" | tail -n +2 | \
    while IFS=$'\t' read -r panel qtl tissue wdir pos ldref panc source pn; do
        [ -s "$W/pos/$panel.pos" ] || continue
        lc=$(echo "$panel" | tr '[:upper:]' '[:lower:]')
        case " $have " in *" $lc "*) continue ;; esac  # already in the database
        [ "$(wc -l <"$W/pos/$panel.pos")" -gt 1 ] || continue
        case $panel in GTEx_*|PsychENCODE_*) idopt="--use-ens-id"; [[ $panel == GTEx_* ]] && idopt="$idopt --from-gencode" ;; *) idopt="" ;; esac
        case $panel in NTR_*|YFS_*) assay="--assay array" ;; PWAS_*) assay="" ;; *) assay="--assay rnaseq" ;; esac  # PWAS: pyfocus default (no protein assay)
        fm_log "import $panel ($(($(wc -l <"$W/pos/$panel.pos") - 1)) models)"
        "$E/focus" import "$W/pos/$panel.pos" fusion --name "$panel" --tissue "$tissue" $assay $idopt \
            --output "${db%.db}" >>"$W/import.log" 2>&1
    done
}
out=$W/out
if [ "${FOCUS_TWAS_BLOCKS:-0}" = 1 ]; then
    out=$W/out_twas; mkdir -p "$out"
    "$E/python" - "$FM_RESULTS/$name/gene_mapping/$name.twas_significant.tsv" "$FM_WORK/$name/s01/$name.std.tsv.gz" "$blocks" "$out/twas_blocks.bed" <<'PY'
import sys, pandas as pd
tw, std, blocks, out = sys.argv[1:5]
t = pd.read_csv(tw, sep="\t")
mhc = (t.CHR.astype(str) == "6") & (t.P1 > 26e6) & (t.P0 < 34e6)
t = t[(t["TWAS.P"] < 3.685926e-8) & ~mhc]
ids = set(t["BEST.GWAS.ID"])
pos = pd.concat([c[c.SNP.isin(ids)] for c in pd.read_csv(std, sep="\t", usecols=["SNP", "CHR", "POS"], chunksize=2_000_000)])
b = pd.read_csv(blocks, sep=r"\s+")
b.columns = ["chr", "start", "stop"][:len(b.columns)] + list(b.columns[3:])
b["c"] = b.chr.astype(str).str.replace("chr", "")
keep = [any((pos.CHR.astype(str) == r.c) & (pos.POS >= r.start) & (pos.POS < r.stop)) for r in b.itertuples()]
# plus the blocks where an earlier all-block FOCUS run placed a TWAS-significant gene (a gene can sit in the block next
# to its best GWAS variant)
import os
prev = out.rsplit("/", 2)[0] + "/" + os.path.basename(out.rsplit("/", 2)[0]).replace("_all", "") + ".pgc_focus_all.noadipose_allblocks.tsv"
if os.path.exists(prev):
    f = pd.read_csv(prev, sep="\t", usecols=["block", "mol_name"])
    for blk in f.loc[f.mol_name.isin(set(t.GENE)), "block"].unique():
        c_, s_ = blk.split("-")[0].split(":")
        keep = [k or (r.c == c_ and r.start == int(s_)) for k, r in zip(keep, b.itertuples())]
b[keep][["chr", "start", "stop"]].rename(columns={"chr": "chrom"}).to_csv(out, sep="\t", index=False)  # pyfocus wants chrom
print(f"TWAS-significant genes {t.GENE.nunique()}, best GWAS variants {len(ids)} (hg19 found {pos.SNP.nunique()}), blocks {sum(keep)}")
PY
    loc=$out/twas_blocks.bed
fi
# 4. fine-map per chromosome in the default EUR regions that hold a GWS variant
# FOCUS_JOBS (default 1): chromosomes run in parallel (~0.8 GB each)
for c in $(seq 1 22); do
    # resume only chromosomes FOCUS finished (a killed run leaves a partial .focus.tsv)
    grep -q "Finished TWAS" "$out/chr$c.log" 2>/dev/null && continue
    while [ "$(jobs -rp | wc -l)" -ge "${FOCUS_JOBS:-1}" ]; do sleep 5; done
    ( "$E/focus" finemap "$W/$name.focus.sumstats.gz" "$ldpre$c" "$db" \
        --chr "$c" --locations "$loc" --p-threshold "$FOCUS_P" --output "$out/chr$c" >"$out/chr$c.log" 2>&1 \
        || fm_log "chr$c: FOCUS stopped (see $out/chr$c.log)" ) &
done
wait
# 5. collect
"$E/python" - "$out" "$FM_RESULTS/$name/pgc/$name.pgc_focus$sfx.tsv" <<'PY'
import sys, glob, pandas as pd
fs = [f for f in sorted(glob.glob(f"{sys.argv[1]}/chr*.focus.tsv")) if open(f).read().strip()]
d = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True) if fs else pd.DataFrame()
d.to_csv(sys.argv[2], sep="\t", index=False)
if len(d):
    pip = [c for c in d.columns if c.startswith("pips")][0]; ins = [c for c in d.columns if c.startswith("in_cred_set")][0]
    real = d[d.ens_gene_id != "NULL.MODEL"] if "ens_gene_id" in d else d
    sel = real[(real[pip] > 0.5) & (real[ins] == 1)]
    print(f"FOCUS: {d.region.nunique() if 'region' in d else '?'} regions, {len(real)} gene-tissue models; "
          f"{len(sel)} with PIP > 0.5 in the 90% credible set ({sel.mol_name.nunique() if 'mol_name' in sel else '?'} genes)")
PY
fm_log "FOCUS done"
} 2>&1 | tee -a "$W/pgc_focus.log"
