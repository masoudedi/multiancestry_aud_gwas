#!/usr/bin/env python3
"""
S19: colocalisation of every fine-mapped GWAS signal with every fine-mapped QTL signal of
the eQTL Catalogue (release 8 SuSiE credible sets; expression `ge`, splicing `leafcutter`, plasma protein `aptamer`).

Why this form. With one causal variant per signal on each side (SuSiE's single effects), coloc's posterior for H4
(shared variant) against H3 (two distinct variants) depends only on the two single-effect posteriors alpha:
    H4 / H3 = [p12 / (p1 p2)] * c / (1 - c),   c = sum_j alpha_gwas(j) alpha_qtl(j)
so PP4 / (PP3 + PP4) = R c / (R c + 1 - c), with R = p12 / (p1 p2). Default coloc priors p1 = p2 = 1e-4,
p12 = 5e-6 give R = 500; p12 = 1e-6 (R = 100) is the sensitivity analysis. c itself is the colocalisation
posterior probability of eCAVIAR (CLPP). Both signals are known to exist (each is a 95 % credible set), so
PP4 / (PP3 + PP4) is the quantity of interest (as in coloc-SuSiE, Wallace 2021). alpha is not renormalised on the
shared variants: QTL mass on variants the GWAS window lacks counts against H4 (conservative).

GWAS side (--gwas, repeatable, NAME=file:kind):
  kind s17w: signal table of the primary fine-mapping (<name>.s17w.signals.tsv.gz, s17w_signals.py); one signal
             per reported credible set, alpha = alpha_uniform (softmax of the effect's lbf over the region, i.e. the
             single-effect posterior without the PolyFun prior, as coloc assumes); IDs are hg38 chrC:POS:REF:ALT.
QTL side: eQTL Catalogue credible_sets.tsv.gz (pip of a variant in its credible set ~ alpha of that single effect).

Output <out>.tsv: one row per GWAS signal x QTL credible set with c > --min-c: signal window cs dataset study
tissue condition quant context gene_id molecular_trait_id qtl_cs c PP4_R500 PP4_R100 shared_qtl_mass top_variant.
  python s19_coloc_susie.py --gwas EUR=.../X.s17w.signals.tsv.gz:s17w --datasets selected_datasets.tsv
      --cs-dir .../eqtl_catalogue/cs --genes gencode_v39_genes_hg38.tsv --out .../v2/X.coloc_susie
"""
import argparse
import os

import numpy as np
import pandas as pd

CONTEXT = [  # (pattern in study/tissue/sample_group, context class); first match wins
    ("Jerber_2021", "brain_cell"), ("Aygun_2021", "brain_cell"), ("Young_2019", "brain_cell"),
    ("microglia", "brain_cell"), ("neuron", "brain_cell"), ("astrocyte", "brain_cell"),
    ("brain", "brain_bulk"), ("BrainSeq", "brain_bulk"), ("ROSMAP", "brain_bulk"), ("CommonMind", "brain_bulk"),
    ("Braineac2", "brain_bulk"), ("DLPFC", "brain_bulk"),
    ("PhLiPS", "liver"), ("hepatocyte", "liver"), ("liver", "liver"),
    ("colon", "gut"), ("stomach", "gut"), ("small_intestine", "gut"), ("esophagus", "gut"), ("ileum", "gut"),
    ("pancreas", "endocrine"), ("pituitary", "endocrine"), ("adrenal", "endocrine"), ("thyroid", "endocrine"),
    ("adipose", "adipose"), ("Sun_2018", "plasma_protein"), ("blood", "blood"), ("LCL", "LCL"),
]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gwas", action="append", required=True, help="NAME=file:kind (kind s4, s17 or s17w)")
    p.add_argument("--std", action="append", default=[], help="NAME=S1 std.tsv.gz: exact hg38 positions (S4 tables "
                   "write POS_hg38 with 6 significant digits)")
    p.add_argument("--datasets", required=True)
    p.add_argument("--cs-dir", required=True)
    p.add_argument("--genes", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-c", type=float, default=1e-4)
    return p.parse_args()


def vkey(chrom, pos, a, b):
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    return chrom.astype(str) + ":" + pos.astype(np.int64).astype(str) + ":" + lo + ":" + hi


def context_of(row):
    s = " ".join(str(row[c]) for c in ("study_label", "sample_group", "tissue_label", "condition_label"))
    for pat, ctx in CONTEXT:
        if pat.lower() in s.lower():
            return ctx
    return "other"


def exact_hg38(std_file, P):
    """POS_hg38 of P's variants from the S1 table, matched on CHR + hg19 POS + alleles."""
    want = set(zip(P["CHR"], P["POS"]))
    parts = []
    for ch in pd.read_csv(std_file, sep="\t", usecols=["CHR", "POS", "POS_hg38", "A1", "A2"], chunksize=2_000_000):
        m = [(c, p) in want for c, p in zip(ch["CHR"], ch["POS"])]
        parts.append(ch[m])
    S = pd.concat(parts).dropna(subset=["POS_hg38"])
    S["k"] = vkey(S["CHR"], S["POS"], S["A1"], S["A2"])
    S = S.drop_duplicates("k").set_index("k")["POS_hg38"]
    k = vkey(P["CHR"], P["POS"], P["A1"], P["A2"])
    return k.map(S)


def gwas_signals(specs, stds):
    """List of (name, window, cs, DataFrame[key, alpha]) GWAS signals."""
    sig = []
    by_name = {}
    for spec in specs:
        name, rest = spec.split("=", 1)
        f, kind = rest.rsplit(":", 1)
        by_name.setdefault(name, {})[kind] = f
    for name, kinds in by_name.items():
        s17_windows = set()
        if "s17w" in kinds:
            A = pd.read_csv(kinds["s17w"], sep="\t")
            v = A["ID"].str.split(":", expand=True)
            A["key"] = vkey(v[0].str.replace("chr", "", regex=False), v[1].astype(np.int64), v[2], v[3])
            A = A[A["alpha_uniform"] > 1e-8].drop(columns="alpha").rename(columns={"alpha_uniform": "alpha"})
            A["SNP"] = A["rsid"].fillna(A["ID"])
            for (w, cs), d in A.groupby(["region_id", "cs"], sort=False):
                sig.append((name, w, f"s17w_{cs}", d[["key", "alpha", "SNP"]].reset_index(drop=True)))
        if "s17" in kinds:
            A = pd.read_csv(kinds["s17"], sep="\t")
            A = A[A["run"] == "uniform"]
            A["key"] = vkey(A["window"].str.extract(r"_chr(\d+)_")[0], A["POS_hg38"], A["A1"], A["A2"])
            for (w, cs), d in A.groupby(["window", "cs"]):
                sig.append((name, w, f"s17_{cs}", d[["key", "alpha", "SNP"]].reset_index(drop=True)))
                s17_windows.add(w)
        if "s4" in kinds:
            P = pd.read_csv(kinds["s4"], sep="\t", usecols=["window", "SNP", "CHR", "POS", "A1", "A2", "lbf"])
            P["POS_hg38"] = exact_hg38(stds[name], P)
            print(f"  {name}: {P['POS_hg38'].notna().mean():.4f} of S4 variants with an exact hg38 position", flush=True)
            P = P.dropna(subset=["POS_hg38"])
            P["key"] = vkey(P["CHR"], P["POS_hg38"], P["A1"], P["A2"])
            for w, d in P.groupby("window"):
                if w in s17_windows:
                    continue
                l = d["lbf"].to_numpy(float)
                al = np.exp(l - l.max())
                al /= al.sum()
                d = d.assign(alpha=al)
                d = d[d["alpha"] > 1e-8]
                sig.append((name, w, "s4_L1", d[["key", "alpha", "SNP"]].reset_index(drop=True)))
    return sig


def main():
    a = parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    D = pd.read_csv(a.datasets, sep="\t", header=None,
                    names=["study_id", "dataset_id", "study_label", "sample_group", "tissue_label",
                           "condition_label", "sample_size", "quant"])
    D["context"] = D.apply(context_of, axis=1)
    genes = pd.read_csv(a.genes, sep="\t").drop_duplicates("gene_id").set_index("gene_id")["gene_symbol"]
    stds = dict(x.split("=", 1) for x in a.std)
    sig = gwas_signals(a.gwas, stds)
    print(f"{len(sig)} GWAS signals", flush=True)
    # index GWAS variants: key -> list of (signal index, alpha)
    gkeys = {}
    for i, (_, _, _, d) in enumerate(sig):
        for k, al in zip(d["key"], d["alpha"]):
            gkeys.setdefault(k, []).append((i, al))

    rows = []
    for _, ds in D.iterrows():
        f = os.path.join(a.cs_dir, f"{ds.dataset_id}.credible_sets.tsv.gz")
        if not os.path.exists(f):
            print(f"  {ds.dataset_id} ({ds.study_label} {ds.sample_group}): no file, skipped", flush=True)
            continue
        Q = pd.read_csv(f, sep="\t", usecols=["molecular_trait_id", "gene_id", "cs_id", "variant", "pip"])
        v = Q["variant"].str.split("_", expand=True)
        Q["key"] = vkey(v[0].str.replace("chr", "", regex=False), v[1].astype(np.int64), v[2], v[3])
        Q = Q[Q["key"].isin(gkeys.keys())]
        if Q.empty:
            continue
        acc = {}
        for r in Q.itertuples():
            for i, al in gkeys[r.key]:
                k = (i, r.cs_id)
                e = acc.setdefault(k, [0.0, 0.0, r.molecular_trait_id, r.gene_id, None, 0.0])
                prod = al * r.pip
                e[0] += prod
                e[1] += r.pip
                if prod > e[5]:
                    e[4], e[5] = r.key, prod
        for (i, cs_id), (c, qmass, mtid, gid, topk, _) in acc.items():
            if c < a.min_c:
                continue
            name, w, gcs, d = sig[i]
            top_snp = d.loc[d["key"] == topk, "SNP"].iloc[0] if topk is not None else ""
            c = min(c, 1 - 1e-12)
            rows.append({"meta": name, "window": w, "gwas_cs": gcs, "dataset": ds.dataset_id,
                         "study": ds.study_label, "sample_group": ds.sample_group, "tissue": ds.tissue_label,
                         "condition": ds.condition_label, "quant": ds.quant, "context": ds.context,
                         "gene_id": gid, "gene_symbol": genes.get(gid, ""), "molecular_trait_id": mtid,
                         "qtl_cs": cs_id, "c": c, "PP4_R500": 500 * c / (500 * c + 1 - c),
                         "PP4_R100": 100 * c / (100 * c + 1 - c), "shared_qtl_mass": round(qmass, 4),
                         "top_variant": top_snp})
        print(f"  {ds.dataset_id} {ds.study_label} {ds.sample_group} [{ds.quant}, {ds.context}]: "
              f"{sum(1 for r in rows if r['dataset'] == ds.dataset_id)} pairs", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(a.out + ".tsv", sep="\t", index=False)
    if len(R):
        h = R[R["PP4_R500"] > 0.8]
        print(f"\n{len(R)} signal x QTL pairs with c > {a.min_c}; PP4 > 0.8 (p12 5e-6): {len(h)} pairs, "
              f"{h['gene_id'].nunique()} genes, {h.groupby(['meta', 'window', 'gwas_cs']).ngroups} signals; "
              f"PP4 > 0.8 with p12 1e-6: {R.loc[R['PP4_R100'] > 0.8, 'gene_id'].nunique()} genes")


if __name__ == "__main__":
    main()
