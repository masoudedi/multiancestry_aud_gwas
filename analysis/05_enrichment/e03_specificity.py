"""E03. Expression specificity and top-10 % gene sets (PGC-MDD 2025 / Bryois 2020 / Skene 2018 method).

For each dataset: mean expression per tissue / cell type -> keep protein-coding genes (GENCODE v47; mouse data:
1:1 human-mouse orthologs, MGI) -> drop genes not expressed in any type -> scale every type to 1e6 (TPM-like)
-> specificity S[g, t] = E[g, t] / sum_t E[g, t] -> top 10 % of genes by S in each type.

Datasets (name: source; level):
  gtex_tissue      GTEx v11 bulk RNA-seq; SMTS tissues with >= 100 donors, no cell lines ("Cells - ..."), no testis
  gtex_subtissue   GTEx v11; SMTSD tissue sites, same filters (secondary; includes the 13 brain regions)
  zeisel_L4        Zeisel 2018 mouse nervous system; TaxonomyRank4 (39)
  zeisel_L5        Zeisel 2018; ClusterName with >= 20 cells (251)
  siletti_super    Siletti 2023 human brain; 31 superclusters (cell-weighted mean of cluster means)
  siletti_cluster  Siletti 2023; 461 clusters
  hmba_subclass    Allen HMBA basal ganglia, human (2026-10-31 release); Subclass level (exploratory)
  hmba_group       same; Group level (exploratory)
  yao_class        Yao 2023 Allen whole mouse brain (WMB-10X, CCN20230722); 34 classes
  yao_subclass     same; 338 subclasses (>= 20 cells); successor of Zeisel 2018, resolves VTA/SNc dopamine neurons
HMBA per-cluster stats are sums of log2(CPM + 1); the mean is back-transformed (2^mean - 1), i.e. a geometric-type
mean, before the same steps (stated as a limitation).

Outputs ($EN_WORK/spec/<dataset>/): specificity.tsv.gz (ensembl x types), top10.tsv (type, ensembl, symbol),
types.tsv (type, label, n_cells / n_samples, n_genes_universe). Usage: python -I e03_specificity.py <resources> <work>
"""
import gzip, json, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
import h5py

RES, WORK = Path(sys.argv[1]), Path(sys.argv[2])
SPEC = WORK / "spec"
GM = RES / "gene_maps"
TOP = 0.10


def log(*a):
    print(*a, flush=True)


# ---------------- gene annotation ----------------
def gencode_genes(path):
    rows = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "gene":
                continue
            a = p[8]
            gid = re.search(r'gene_id "([^"]+)"', a).group(1)
            rows.append((re.sub(r"[._].*$", "", gid), re.search(r'gene_type "([^"]+)"', a).group(1),
                         re.search(r'gene_name "([^"]+)"', a).group(1), p[0], int(p[3]), int(p[4])))
    d = pd.DataFrame(rows, columns=["ensembl", "gene_type", "symbol", "chr", "start", "end"])
    return d[~d["ensembl"].duplicated(keep=False) | ~d["chr"].isin(["chrY"])].drop_duplicates("ensembl")


g38 = gencode_genes(GM / "gencode.v47.basic.annotation.gtf.gz")
PC = set(g38.loc[g38["gene_type"] == "protein_coding", "ensembl"])
SYM = dict(zip(g38["ensembl"], g38["symbol"]))
log(f"GENCODE v47: {len(g38):,} genes, {len(PC):,} protein-coding")


def finish(name, mean, labels=None, counts=None, note=""):
    """mean: DataFrame ensembl (index, unversioned) x types, linear scale."""
    out = SPEC / name
    out.mkdir(parents=True, exist_ok=True)
    m = mean.copy()
    m.index = m.index.str.replace(r"\..*$", "", regex=True)
    m = m.groupby(level=0).sum()                      # rare duplicate IDs after stripping versions
    m = m[m.index.isin(PC)]
    m = m.clip(lower=0)
    m = m[m.sum(axis=1) > 0]
    tpm = m / m.sum(axis=0) * 1e6
    spec = tpm.div(tpm.sum(axis=1), axis=0)
    n_top = int(np.ceil(TOP * len(spec)))
    top = []
    for t in spec.columns:
        genes = spec[t].sort_values(ascending=False).index[:n_top]
        top.append(pd.DataFrame({"type": t, "ensembl": genes}))
    top = pd.concat(top)
    top["symbol"] = top["ensembl"].map(SYM)
    spec.to_csv(out / "specificity.tsv.gz", sep="\t", float_format="%.6g", compression="gzip")
    top.to_csv(out / "top10.tsv", sep="\t", index=False)
    ty = pd.DataFrame({"type": spec.columns})
    ty["label"] = ty["type"].map(labels) if labels is not None else ty["type"]
    ty["n"] = ty["type"].map(counts) if counts is not None else np.nan
    ty["n_genes_universe"] = len(spec)
    ty["n_top10"] = n_top
    ty.to_csv(out / "types.tsv", sep="\t", index=False)
    log(f"[{name}] {spec.shape[1]} types, {len(spec):,} protein-coding genes expressed, top-10 % = {n_top} genes. {note}")


# ---------------- GTEx v11 ----------------
def gtex():
    d = RES / "gtex_v11"
    attr = pd.read_csv(d / "GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt", sep="\t",
                       usecols=["SAMPID", "SMTS", "SMTSD", "SMAFRZE"], dtype=str)
    tpmf = d / "GTEx_Analysis_2026-05-19_v11_RNASeQCv2.4.3_gene_tpm.gct.gz"
    with gzip.open(tpmf, "rt") as f:
        f.readline(); f.readline()
        header = f.readline().rstrip("\n").split("\t")
    samples = header[2:]
    a = attr.set_index("SAMPID").reindex(samples)
    log(f"GTEx TPM: {len(samples):,} samples; SMAFRZE values: {a['SMAFRZE'].value_counts(dropna=False).to_dict()}")
    a["donor"] = [ "-".join(s.split("-")[:2]) for s in samples ]
    ok = a["SMTSD"].notna() & ~a["SMTSD"].str.startswith("Cells -", na=False) & (a["SMTS"] != "Testis")
    if a["SMAFRZE"].notna().any():
        ok &= a["SMAFRZE"].eq("RNASEQ") | a["SMAFRZE"].isna()
    levels = {}
    for lv, col in [("gtex_tissue", "SMTS"), ("gtex_subtissue", "SMTSD")]:
        donors = a[ok].groupby(col)["donor"].nunique()
        keep = donors[donors >= 100].index
        levels[lv] = (col, list(keep), donors)
        dropped = donors[donors < 100]
        log(f"{lv}: {len(keep)} kept; < 100 donors dropped: {dict(dropped)}")
    # stream the TPM matrix: per-tissue sums for protein-coding genes only
    idx = {}
    for lv, (col, keep, _) in levels.items():
        lab = a[col].where(ok)
        idx[lv] = {t: np.where(lab.values == t)[0] for t in keep}
    sums = {lv: [] for lv in levels}
    genes = []
    for chunk in pd.read_csv(tpmf, sep="\t", skiprows=2, chunksize=3000, dtype={"Name": str, "Description": str}):
        chunk["ens"] = chunk["Name"].str.replace(r"\..*$", "", regex=True)
        chunk = chunk[chunk["ens"].isin(PC)]
        if chunk.empty:
            continue
        x = chunk[samples].to_numpy(dtype=np.float64)
        genes.extend(chunk["ens"].tolist())
        for lv in levels:
            sums[lv].append(np.column_stack([x[:, ii].mean(axis=1) for ii in idx[lv].values()]))
    for lv, (col, keep, donors) in levels.items():
        mean = pd.DataFrame(np.vstack(sums[lv]), index=genes, columns=list(idx[lv].keys()))
        nsamp = {t: len(v) for t, v in idx[lv].items()}
        finish(lv, mean, counts={t: f"{nsamp[t]} samples / {donors[t]} donors" for t in keep},
               note="mean TPM per tissue")


# ---------------- mouse -> human 1:1 orthologs (MGI) ----------------
def orthologs():
    """1:1 human-mouse orthologs (MGI HOM_MouseHumanSequence): DataFrame mouse (MGI symbol), mgi (MGI ID),
    ensembl (human Ensembl gene, via HGNC); unique on both sides."""
    hom = pd.read_csv(GM / "HOM_MouseHumanSequence.rpt", sep="\t", dtype=str)
    hom = hom[hom["Common Organism Name"].isin(["human", "mouse, laboratory"])]
    cnt = hom.groupby(["DB Class Key", "Common Organism Name"]).size().unstack(fill_value=0)
    one = cnt[(cnt.get("human", 0) == 1) & (cnt.get("mouse, laboratory", 0) == 1)].index
    h = hom[hom["DB Class Key"].isin(one)]
    hu = h[h["Common Organism Name"] == "human"].set_index("DB Class Key")["HGNC ID"]
    mo = h[h["Common Organism Name"] == "mouse, laboratory"].set_index("DB Class Key")[["Symbol", "Mouse MGI ID"]]
    hg = pd.read_csv(GM / "hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["hgnc_id", "ensembl_gene_id"])
    hg = hg.dropna().set_index("hgnc_id")["ensembl_gene_id"]
    m2h = pd.DataFrame({"mouse": mo["Symbol"], "mgi": mo["Mouse MGI ID"], "hgnc": hu}).dropna(subset=["mouse", "hgnc"])
    m2h["ensembl"] = m2h["hgnc"].map(hg)
    m2h = m2h.dropna(subset=["ensembl"]).drop_duplicates("mouse")
    m2h = m2h[~m2h["ensembl"].duplicated(keep=False)]
    log(f"MGI 1:1 human-mouse orthologs with an Ensembl ID: {len(m2h):,}")
    return m2h


# ---------------- Zeisel 2018 (mouse -> human 1:1 orthologs) ----------------
def zeisel():
    m2h = orthologs().set_index("mouse")["ensembl"]
    lab = pd.read_csv(WORK / "expr" / "zeisel2018_cluster_labels.tsv", sep="\t", dtype=str)
    for lv, src in [("zeisel_L4", "TaxonomyRank4"), ("zeisel_L5", "ClusterName")]:
        mean = pd.read_csv(WORK / "expr" / f"zeisel2018_{src}_mean.tsv.gz", sep="\t", index_col=0)
        n = pd.read_csv(WORK / "expr" / f"zeisel2018_{src}_ncells.tsv", sep="\t", index_col=0)["n_cells"]
        keep = n[n >= 20].index
        mean = mean[keep]
        sym = pd.read_csv(WORK / "expr" / "zeisel2018_genes.tsv", sep="\t", dtype=str)
        sym = sym[~sym["symbol"].duplicated(keep=False)].set_index("accession")["symbol"]
        mean = mean[mean.index.isin(sym.index)]
        mean.index = mean.index.map(sym)                  # Ensembl mouse -> MGI symbol (unique symbols only)
        mean = mean[mean.index.isin(m2h.index)]
        mean.index = mean.index.map(m2h)
        if lv == "zeisel_L5":
            labels = lab.set_index("ClusterName")["Description"].to_dict()
            labels = {k: f"{k}: {v}" for k, v in labels.items()}
        else:
            labels = None
        finish(lv, mean, labels=labels, counts=n.to_dict(), note=f"{len(keep)} of {len(n)} types with >= 20 cells")


# ---------------- Siletti 2023 ----------------
def siletti():
    f = h5py.File(RES / "siletti2023" / "adult_human_20221007_Pool_Clean.agg.loom", "r")
    X = f["matrix"][:]                                    # genes x 461 clusters, mean UMI per cell
    acc = [x.decode() for x in f["row_attrs"]["Accession"][:]]
    cl = f["col_attrs"]["Clusters"][:]
    nc = f["col_attrs"]["NCells"][:]
    tax = RES / "siletti2023" / "abc_WHB_taxonomy_20240330"
    mem = pd.read_csv(tax / "cluster_to_cluster_annotation_membership.csv")
    term = pd.read_csv(tax / "cluster_annotation_term.csv")
    c = mem[mem["cluster_annotation_term_set_name"] == "cluster"][["cluster_annotation_term_label", "cluster_annotation_term_name"]].drop_duplicates()
    c["idx"] = c["cluster_annotation_term_name"].str.extract(r"_(\d+)$")[0].astype(int)
    parent = term.set_index("label")["parent_term_label"]
    names = term.set_index("label")["name"]
    c["super"] = c["cluster_annotation_term_label"].map(parent).map(names)
    c = c.set_index("idx")
    assert set(c.index) == set(cl.tolist()), "cluster index mismatch"
    cname = [c.loc[i, "cluster_annotation_term_name"] for i in cl]
    sup = [c.loc[i, "super"] for i in cl]
    mean = pd.DataFrame(X, index=acc, columns=cname)
    finish("siletti_cluster", mean, labels={n: f"{n} ({s})" for n, s in zip(cname, sup)},
           counts=dict(zip(cname, nc)), note="mean UMI per cell, 461 clusters")
    w = pd.DataFrame({"super": sup, "n": nc}, index=cname)
    sm = {}
    for s, g in w.groupby("super"):
        sm[s] = (mean[g.index] * g["n"].values).sum(axis=1) / g["n"].sum()
    sm = pd.DataFrame(sm)
    finish("siletti_super", sm, counts=w.groupby("super")["n"].sum().to_dict(),
           note=f"{sm.shape[1]} superclusters, cell-weighted means of clusters")


# ---------------- HMBA basal ganglia (exploratory) ----------------
def hmba():
    d = RES / "hmba_bg_20261031"
    f = h5py.File(d / "precomputed_stats.HMBA.BG.HUMAN.2026-10-31.h5", "r")
    genes = json.loads(f["col_names"][()])
    c2r = json.loads(f["cluster_to_row"][()])
    n = f["n_cells"][:]
    s = f["sum"][:]
    tree = json.loads(f["taxonomy_tree"][()])
    hier = tree["hierarchy"]                      # LEVEL_0..4 = Neighborhood, Class, Subclass, Group, cluster
    nm = tree.get("name_mapper", {})
    def name(level, key):
        try:
            return nm[level][key]["name"]
        except Exception:
            return key
    leaf = hier[-1]
    # parent of each leaf at each level
    parents = {}
    for lv in hier[:-1]:
        for parent, kids in tree[lv].items():
            for k in kids:
                parents.setdefault(lv, {})[k] = parent
    def leaf_to(level):
        out = {}
        i = hier.index(level)
        for lf in tree[leaf]:
            node = lf
            for lv in reversed(hier[:-1]):
                # walk up: find parent of node at level lv
                node_p = parents[lv].get(node)
                if node_p is None:
                    break
                node = node_p
                if lv == level:
                    break
            out[lf] = node
        return out
    meanlog = s / np.maximum(n, 1)[:, None]                 # mean log2(CPM+1) per leaf cluster
    for lvname, level in [("hmba_subclass", hier[2]), ("hmba_group", hier[3])]:
        mp = leaf_to(level)
        rows = {}
        cells = {}
        for lf, p in mp.items():
            r = c2r[lf]
            rows.setdefault(p, []).append(r)
        mean = {}
        for p, rr in rows.items():
            w = n[rr].astype(float)
            ml = (meanlog[rr] * w[:, None]).sum(axis=0) / w.sum()
            mean[name(level, p)] = np.power(2.0, ml) - 1
            cells[name(level, p)] = int(w.sum())
        mean = pd.DataFrame(mean, index=genes)
        mean = mean.loc[:, [k for k in mean.columns if cells[k] >= 20]]
        finish(lvname, mean, counts=cells, note="exploratory; from mean log2(CPM+1), back-transformed")


# ---------------- Allen whole mouse brain, Yao 2023 (mouse -> human 1:1 orthologs) ----------------
def yao():
    """Yao et al. 2023 Nature (Allen Brain Cell Atlas, WMB-10X; taxonomy CCN20230722): class (34) and subclass (338).
    MapMyCells precomputed stats of this release hold the cluster MEANS of log2(CPM + 1) (metadata: source
    cl.means.freeze.csv; n_cells = 1 for every cluster), 5,322 clusters x 32,285 genes, mouse Ensembl IDs. Cell counts
    per cluster come from cluster.csv (number_of_cells, matched by cluster alias). As for HMBA: cell-weighted mean of
    log2(CPM + 1) per type, back-transformed (2^mean - 1); types with >= 20 cells.
    Mouse Ensembl -> MGI ID (MGI MRK_ENSEMBL.rpt) -> human Ensembl (1:1 orthologs, as for Zeisel)."""
    d = RES / "allen_wmb_yao2023"
    f = h5py.File(d / "precomputed_stats_ABC_revision_230821.h5", "r")
    genes = json.loads(f["col_names"][()])
    c2r = json.loads(f["cluster_to_row"][()])
    tree = json.loads(f["taxonomy_tree"][()])
    hier, nm = tree["hierarchy"], tree["name_mapper"]
    assert (f["n_cells"][:] == 1).all(), "expected cluster means (n_cells = 1)"
    meanlog = f["sum"][:]
    ncl = pd.read_csv(d / "cluster.csv", dtype={"cluster_alias": str}).set_index("cluster_alias")["number_of_cells"]
    n = np.zeros(len(c2r))
    for leaf, r in c2r.items():
        n[r] = ncl[str(nm[hier[-1]][leaf]["alias"])]
    log(f"Yao 2023: {len(c2r):,} clusters, {int(n.sum()):,} cells")
    parent = {}                                          # child node -> parent node, over all levels
    for lv in hier[:-1]:
        for p, kids in tree[lv].items():
            for k in kids:
                parent[k] = p
    m2h = orthologs()
    ens = pd.read_csv(GM / "MRK_ENSEMBL.rpt", sep="\t", header=None, usecols=[0, 5], names=["mgi", "ens"], dtype=str)
    ens = ens.dropna().drop_duplicates("ens", keep=False).set_index("ens")["mgi"]
    mgi2h = m2h.dropna(subset=["mgi"]).drop_duplicates("mgi").set_index("mgi")["ensembl"]
    human = pd.Series(genes).map(ens).map(mgi2h)
    keep_g = human.notna() & ~human.duplicated(keep=False)
    log(f"Yao 2023: {len(genes):,} mouse genes, {int(keep_g.sum()):,} with a 1:1 human ortholog")
    for lvname, level in [("yao_class", hier[0]), ("yao_subclass", hier[1])]:
        rows, cells = {}, {}
        for leaf, r in c2r.items():
            node = leaf
            while node in parent and node not in tree[level]:
                node = parent[node]
            rows.setdefault(node, []).append(r)
        mean = {}
        for p, rr in rows.items():
            w = n[rr].astype(float)
            if w.sum() < 20:
                continue
            ml = (meanlog[rr] * w[:, None]).sum(axis=0) / w.sum()
            label = nm[level][p]["name"]
            mean[label] = np.power(2.0, ml) - 1
            cells[label] = int(w.sum())
        mean = pd.DataFrame(mean, index=genes).loc[keep_g.values]
        mean.index = human[keep_g].values
        finish(lvname, mean, counts=cells,
               note=f"{len(mean.columns)} of {len(tree[level])} types with >= 20 cells; from mean log2(CPM+1)")


if __name__ == "__main__":
    which = sys.argv[3].split(",") if len(sys.argv) > 3 else ["siletti", "zeisel", "hmba", "gtex", "yao"]
    for w in which:
        globals()[w]()
