#!/usr/bin/env bash
# S11b. H-MAGMA: MAGMA gene analysis with Hi-C-based SNP-to-gene annotations
# (Sey et al. 2020 Nat Neurosci; github thewonlab/H-MAGMA, Input_Files), one run per brain annotation:
# adult brain, fetal brain, cortical neurons, iPSC-derived neurons, iPSC-derived astrocytes, midbrain dopaminergic
# neurons. The annotation files are hg19 rsIDs -> Ensembl genes, the same SNP key as our MAGMA input.
#
#   s11b_hmagma.sh <name> <ancestry>
#
# GWAS: $FM_WORK/<name>/s01/<name>.magma.tsv (SNP P N). LD reference: MAGMA 1000G of the ancestry (as S11).
# Thresholds (as PAU2): Bonferroni over all gene-annotation pairs tested; also per annotation.
# Outputs ($FM_WORK/<name>/s11b/): <name>.<annot>.genes.out; <name>.hmagma_all.tsv (one row per gene-annotation)
# and <name>.hmagma_genes.tsv (one row per gene: min P, annotations significant), and the log.
set -euo pipefail
source "$(dirname "$0")/fm_config.sh"

name=${1:?usage: s11b_hmagma.sh <name> <ancestry>}
anc=${2:?ancestry}
bfile=${MAGMA_BFILE:-$(g1000_prefix "$anc")}
pval=$FM_WORK/$name/s01/$name.magma.tsv
out=$FM_WORK/$name/s11b
hdir=${HMAGMA_DIR:-$FM_RES/magma/hmagma}
genemap=${GENE_MAP:-$FM_RES/gene_map/gene_map_hg38_hg19.txt}   # Ensgid -> GeneName
mkdir -p "$out"
[ -s "$pval" ] || { echo "missing $pval (run S1)"; exit 1; }

{
fm_log "S11b H-MAGMA for $name ($anc); reference $bfile"
for annot in Adult_brain Fetal_brain Cortical_Neuron iPSC_derived_neuro iPSC_derived_astro Midbrain_DA; do
    if [ -s "$out/$name.$annot.genes.out" ]; then fm_log "$annot: done already"; continue; fi
    "$MAGMA" --bfile "$bfile" --gene-annot "$hdir/$annot.genes.annot" --pval "$pval" use=SNP,P ncol=N \
        --out "$out/$name.$annot" >/dev/null
    fm_log "$annot: $(grep -m1 -E 'genes .* analysed|analysing' "$out/$name.$annot.log" || true)"
done
"$FM_PY" - "$out" "$name" "$genemap" <<'EOF'
import sys, glob, os
import pandas as pd
out, name, gm = sys.argv[1:4]
sym = pd.read_csv(gm, sep="\t", usecols=["Ensgid", "GeneName"]).drop_duplicates("Ensgid").set_index("Ensgid")["GeneName"]
rows = []
for f in sorted(glob.glob(f"{out}/{name}.*.genes.out")):
    annot = os.path.basename(f)[len(name) + 1:-len(".genes.out")]
    g = pd.read_csv(f, sep=r"\s+")
    g["annotation"] = annot
    g["P_bonf_annot"] = (g["P"] * len(g)).clip(upper=1)
    rows.append(g)
A = pd.concat(rows)
A.insert(1, "SYMBOL", A["GENE"].map(sym).fillna(A["GENE"]))
n_pairs = len(A)
A["P_bonf_all"] = (A["P"] * n_pairs).clip(upper=1)
A = A.sort_values("P")
A.to_csv(f"{out}/{name}.hmagma_all.tsv", sep="\t", index=False, float_format="%.4g")
thr = 0.05 / n_pairs
sig = A[A["P"] < thr]
G = (A.groupby(["GENE", "SYMBOL"])
       .agg(min_P=("P", "min"), best_annotation=("annotation", lambda s: s.iloc[0]),
            n_annotations_tested=("annotation", "nunique"))
       .reset_index())
G["n_annotations_sig"] = G["GENE"].map(sig.groupby("GENE")["annotation"].nunique()).fillna(0).astype(int)
G["annotations_sig"] = G["GENE"].map(sig.groupby("GENE")["annotation"].apply(lambda s: ",".join(sorted(s)))).fillna("")
G = G.sort_values("min_P")
G.to_csv(f"{out}/{name}.hmagma_genes.tsv", sep="\t", index=False, float_format="%.4g")
print(f"gene-annotation pairs: {n_pairs:,}; threshold 0.05/{n_pairs:,} = {thr:.2e}")
print(f"significant pairs: {len(sig):,}; genes: {sig['GENE'].nunique():,}; "
      f"genes significant in all 6 annotations: {(G['n_annotations_sig'] == 6).sum()}")
for a, g in sig.groupby("annotation"):
    print(f"  {a}: {len(g)} genes")
print("top 25:", ", ".join(f"{s} ({p:.1e})" for s, p in zip(G["SYMBOL"].head(25), G["min_P"].head(25))))
EOF
fm_log "S11b done"
} 2>&1 | tee "$out/$name.s11b.log"
