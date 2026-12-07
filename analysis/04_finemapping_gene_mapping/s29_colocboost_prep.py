#!/usr/bin/env python3
"""
S29 ColocBoost inputs per region (s29_colocboost.R fits them).

Regions: those holding a reported credible set of the primary fine-mapping (EUR 82, AFR 2, EAS 2).
Traits:
  AUD     the meta-analysis z of the region variants (<name>.s17w.pip.tsv.gz; z for A1), n = the region median N of
          the fine-mapping (<name>.s17w.summary.tsv.gz). The focal outcome.
  xQTL    every molecular trait of the eQTL Catalogue release 8 datasets (sumstats_regions/, cut to the fine-mapping
          regions) with min P < --qtl-p (1e-4) in the region; z = beta / se, n = median allele number / 2.
LD (out of sample):
  EUR     UK Biobank EUR LD of PolyFun (3 Mb npz, hg19), the file that contains the region with the most margin;
          downloaded one file at a time and deleted after use.
  AFR/EAS 1000 Genomes phase 3 of the ancestry (MAGMA's PLINK sets, hg19), genotype correlation of plink2 --export A.
Variants: AUD variants matched to the LD panel on hg19 position + alleles; every z is aligned to the LD panel's
counted allele (UKB allele1; 1000G the plink2 counted allele); QTL rows matched to them on hg38 position + alleles.

Stages:
  qtl   read each eQTL Catalogue region file once; write $FM_WORK/s29/qtl/<region>.tsv.gz
  prep  --anc EUR|AFR|EAS [--regions R1,R2]: $FM_WORK/s29/<anc>/<region>/{variants.tsv, ld.f32, sumstat.tsv.gz,
        info.tsv}
"""
import argparse
import glob
import os
import subprocess
import time
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, "../../results/finemapping"))
RES = os.environ.get("FM_RES", os.path.expanduser("resources/finemapping"))
WORK = os.environ.get("FM_WORK", os.path.expanduser("work/finemapping"))
OUT = f"{WORK}/s29"
QTL_DIR = f"{RES}/eqtl_catalogue/sumstats_regions"
DATASETS = f"{RES}/eqtl_catalogue/selected_datasets.tsv"
REGIONS = f"{WORK}/aou_upload/finemap_regions_hg38.tsv"
UKB_LD = f"{RES}/polyfun/ukb_ld"
UKB_URL = "https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD"
KEEP_NPZ = {"chr4_99000001_102000001", "chr11_112000001_115000001"}
G1000 = f"{RES}/magma/g1000"
PLINK2 = os.environ.get("PLINK2", os.path.expanduser("plink2"))
NAMES = {"EUR": "AoU_PAU2_AUD_EUR", "AFR": "AoU_PAU2_AUD_AFR", "EAS": "AoU_PAU2_AUD_EAS"}


def reported_regions(anc=None):
    rep = pd.read_csv(f"{R}/S17W_credible_sets_reported.tsv", sep="\t")
    if anc:
        rep = rep[rep["ancestry"] == anc]
    return sorted(set(rep["region_id"]))


def ukey(c, p, a, b):
    c = pd.Series(c).astype(str).str.replace("chr", "", regex=False)
    p = pd.Series(p).astype(np.int64).astype(str)
    return np.array([f"{c_}:{p_}:{min(x, y)}:{max(x, y)}" for c_, p_, x, y in zip(c, p, map(str, a), map(str, b))])


# ---------------------------------------------------------------- qtl
def stage_qtl(a):
    regs = pd.read_csv(REGIONS, sep="\t", dtype={"chr": str})
    regs["chr"] = regs["chr"].str.replace("chr", "", regex=False)
    regs = regs[regs["region_id"].isin(reported_regions())]
    D = pd.read_csv(DATASETS, sep="\t", header=None, names=["study_id", "dataset_id", "study", "sample_group", "tissue",
                                                             "condition", "sample_size", "quant"])
    os.makedirs(f"{OUT}/qtl", exist_ok=True)
    acc = {r: [] for r in regs["region_id"]}
    for ds in D.itertuples():
        f = f"{QTL_DIR}/{ds.dataset_id}.regions.tsv.gz"
        if not os.path.exists(f):
            print(f"  {ds.dataset_id} {ds.study} {ds.sample_group}: no file", flush=True)
            continue
        Q = pd.read_csv(f, sep="\t", usecols=["molecular_trait_id", "chromosome", "position", "ref", "alt", "pvalue", "beta",
                                              "se", "an", "gene_id"], dtype={"chromosome": str})
        n_tr = 0
        for r in regs.itertuples():
            q = Q[(Q["chromosome"] == r.chr) & Q["position"].between(r.start, r.end)]
            if q.empty:
                continue
            mp = q.groupby("molecular_trait_id")["pvalue"].min()
            keep = mp.index[mp < a.qtl_p]
            if len(keep) == 0:
                continue
            q = q[q["molecular_trait_id"].isin(keep)].copy()
            q["dataset"], q["study"], q["context"], q["quant"] = ds.dataset_id, ds.study, ds.sample_group, ds.quant
            acc[r.region_id].append(q)
            n_tr += len(keep)
        print(f"  {ds.dataset_id} {ds.study} {ds.sample_group} [{ds.quant}]: {n_tr} region x trait pairs", flush=True)
    for reg, parts in acc.items():
        q = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
        q.to_csv(f"{OUT}/qtl/{reg}.tsv.gz", sep="\t", index=False, compression="gzip")
        ntr = q.groupby(["dataset", "molecular_trait_id"]).ngroups if len(q) else 0
        print(f"{reg}: {ntr} QTL traits with min P < {a.qtl_p}", flush=True)


# ---------------------------------------------------------------- LD
def on_s3(f):
    r = subprocess.run(["curl", "-sI", "-o", "/dev/null", "-w", "%{http_code}", "--retry", "3", "-m", "30", f"{UKB_URL}/{f}.npz"],
                       capture_output=True, text=True)
    return r.stdout == "200"


def pick_ukb(chrom, s, e):
    cands = []
    for k in range(max(0, int(s // 1e6) - 3), int(e // 1e6) + 1):
        st = k * 1_000_000 + 1
        en = st + 3_000_000
        if st <= s and e <= en:
            cands.append((min(s - st, en - e), f"chr{chrom}_{st}_{en}"))
    for _, f in sorted(cands, reverse=True):
        if os.path.exists(f"{UKB_LD}/{f}.npz") or on_s3(f):
            return f
    return None


def fetch_ukb(f):
    os.makedirs(UKB_LD, exist_ok=True)
    for ext in ("gz", "npz"):
        dest = f"{UKB_LD}/{f}.{ext}"
        if os.path.exists(dest) and os.path.getsize(dest) > 0:
            continue
        # dropped connections (curl 56) are not retried by --retry: resume up to 20 times
        for k in range(20):
            r = subprocess.run(["curl", "-sf", "--retry", "8", "--retry-delay", "10", "-C", "-", "-o", dest + ".part",
                                f"{UKB_URL}/{f}.{ext}"])
            if r.returncode == 0:
                break
            print(f"  {f}.{ext}: curl exit {r.returncode}, resuming ({k + 1})", flush=True)
            time.sleep(15)
        else:
            raise RuntimeError(f"download of {f}.{ext} failed 20 times")
        os.rename(dest + ".part", dest)


def ld_ukb(f, v):
    """v: AUD variants (CHR, POS_hg19, A1, A2, ...). Returns (matched v with column 'ref_allele', R)."""
    from scipy import sparse
    L = pd.read_csv(f"{UKB_LD}/{f}.gz", sep=r"\s+")
    L.columns = [c.lower() for c in L.columns]
    L["idx"] = np.arange(len(L))
    L = L[L["position"].between(v["POS_hg19"].min(), v["POS_hg19"].max())]
    L["k19"] = ukey(L["chromosome"], L["position"], L["allele1"], L["allele2"])
    L = L[~L["k19"].duplicated(keep=False)]
    m = v.merge(L[["k19", "idx", "allele1"]], on="k19").sort_values("idx").reset_index(drop=True)
    m = m.rename(columns={"allele1": "ref_allele"})
    A = sparse.load_npz(f"{UKB_LD}/{f}.npz").tocsr()
    idx = m["idx"].to_numpy()
    sub = A[idx][:, idx].toarray().astype(np.float64)
    del A
    return m.drop(columns="idx"), sub + sub.T


def ld_1000g(anc, v, tmp):
    pre = f"{G1000}/g1000_{anc.lower()}/g1000_{anc.lower()}"
    c = str(v["CHR"].iloc[0])
    subprocess.run([PLINK2, "--bfile", pre, "--chr", c, "--from-bp", str(int(v["POS_hg19"].min())), "--to-bp",
                    str(int(v["POS_hg19"].max())), "--export", "A", "--out", f"{tmp}/g", "--threads", "4", "--silent"], check=True)
    bim = pd.read_csv(f"{pre}.bim", sep=r"\s+", header=None, names=["chr", "snp", "cm", "pos", "a1", "a2"], dtype={"chr": str})
    bim = bim[(bim["chr"] == c) & bim["pos"].between(v["POS_hg19"].min(), v["POS_hg19"].max())]
    raw = pd.read_csv(f"{tmp}/g.raw", sep=r"\s+")
    cols = raw.columns[6:]
    counted = [x.rsplit("_", 1)[1] for x in cols]
    G = raw[cols].to_numpy(dtype=float)
    assert len(cols) == len(bim), (len(cols), len(bim))
    bim = bim.reset_index(drop=True)
    bim["counted"] = counted
    bim["k19"] = ukey(bim["chr"], bim["pos"], bim["a1"], bim["a2"])
    sd = np.nanstd(G, axis=0)
    ok = (sd > 0) & ~bim["k19"].duplicated(keep=False).values
    bim["col"] = np.arange(len(bim))
    bim = bim[ok]
    m = v.merge(bim[["k19", "col", "counted"]], on="k19").sort_values("col").reset_index(drop=True)
    X = G[:, m["col"].to_numpy()]
    mu = np.nanmean(X, axis=0)
    X = np.where(np.isnan(X), mu, X)
    X = (X - X.mean(0)) / X.std(0)
    Rm = (X.T @ X) / X.shape[0]
    return m.drop(columns="col").rename(columns={"counted": "ref_allele"}), Rm


# ---------------------------------------------------------------- prep
def stage_prep(a):
    anc, name = a.anc, NAMES[a.anc]
    d = f"{R}/{name}/v2"
    regs = a.regions.split(",") if a.regions else reported_regions(anc)
    pip = pd.read_csv(f"{d}/{name}.s17w.pip.tsv.gz", sep="\t")
    summ = pd.read_csv(f"{d}/{name}.s17w.summary.tsv.gz", sep="\t").set_index("region_id")
    sig = pd.read_csv(f"{d}/{name}.s17w.signals.tsv.gz", sep="\t", usecols=["region_id", "ID", "POS_hg19"]).drop_duplicates(["region_id", "ID"])
    plan = []
    for reg in regs:
        v = pip[pip["region_id"] == reg].merge(sig, on=["region_id", "ID"], how="left")
        if v["POS_hg19"].isna().any():  # region variants outside the signal table: should not happen
            print(f"  {reg}: {int(v['POS_hg19'].isna().sum())} variants without hg19 position dropped")
            v = v.dropna(subset=["POS_hg19"])
        p = v["ID"].str.split(":", expand=True)
        v["CHR"] = p[0].str.replace("chr", "", regex=False)
        v["POS_hg38"] = p[1].astype(np.int64)
        v["REF"], v["ALT"] = p[2], p[3]
        v["POS_hg19"] = v["POS_hg19"].astype(np.int64)
        v["k19"] = ukey(v["CHR"], v["POS_hg19"], v["A1"], v["A2"])
        v["k38"] = ukey(v["CHR"], v["POS_hg38"], v["REF"], v["ALT"])
        f = pick_ukb(v["CHR"].iloc[0], v["POS_hg19"].min(), v["POS_hg19"].max()) if anc == "EUR" else None
        plan.append((reg, v, f))
    if anc == "EUR":
        plan.sort(key=lambda x: str(x[2]))
    plan = [x for x in plan if a.force or not os.path.exists(f"{OUT}/{anc}/{x[0]}/info.tsv")]
    # UKB files: up to 3 downloads at once, at most AHEAD files fetched ahead of the one in use (each ~1 GB)
    from concurrent.futures import ThreadPoolExecutor
    files = list(dict.fromkeys(f for _, _, f in plan if f))
    ex, fut, AHEAD = ThreadPoolExecutor(3), {}, 5

    def ensure(f):
        i = files.index(f)
        for g in files[i:i + AHEAD]:
            if g not in fut:
                fut[g] = ex.submit(fetch_ukb, g)
        fut[f].result()
    last = None
    for reg, v, f in plan:
        od = f"{OUT}/{anc}/{reg}"
        if os.path.exists(f"{od}/info.tsv") and not a.force:  # done meanwhile by another run
            continue
        os.makedirs(od, exist_ok=True)
        info = {"ancestry": anc, "region_id": reg, "n_region_variants": len(v), "ld_panel": "", "ld_file": ""}
        if anc == "EUR":
            if f is None:
                info["status"] = "no UKB LD file"
                pd.DataFrame([info]).to_csv(f"{od}/info.tsv", sep="\t", index=False)
                continue
            if last and last != f and last not in KEEP_NPZ:
                for ext in ("npz", "gz"):
                    if os.path.exists(f"{UKB_LD}/{last}.{ext}"):
                        os.remove(f"{UKB_LD}/{last}.{ext}")
            ensure(f)
            last = f
            m, Rm = ld_ukb(f, v)
            info.update({"ld_panel": "UKB_EUR", "ld_file": f})
        else:
            m, Rm = ld_1000g(anc, v, od)
            for x in glob.glob(f"{od}/g.*"):
                os.remove(x)
            info.update({"ld_panel": f"1000G_{anc}"})
        # AUD z aligned to the LD panel's allele
        m["z_aud"] = np.where(m["A1"] == m["ref_allele"], m["z"], -m["z"])
        m["variant"] = m["ID"]
        info.update({"n_matched": len(m), "frac_matched": round(len(m) / len(v), 3),
                     "ld_diag_ok": bool(np.allclose(np.diag(Rm), 1, atol=1e-3)), "n_aud": float(summ.loc[reg, "n"]),
                     "lead_abs_z": float(np.abs(m["z_aud"]).max())})
        # QTL traits
        try:
            q = pd.read_csv(f"{OUT}/qtl/{reg}.tsv.gz", sep="\t", dtype={"chromosome": str})
        except pd.errors.EmptyDataError:  # no QTL trait with min P < threshold in the region
            q = pd.DataFrame()
        ss = [pd.DataFrame({"trait": "AUD", "variant": m["variant"], "z": m["z_aud"], "n": info["n_aud"]})]
        tr = pd.DataFrame()
        if len(q):
            q["k38"] = ukey(q["chromosome"], q["position"], q["ref"], q["alt"])
            q = q.merge(m[["k38", "variant", "ref_allele"]], on="k38")
            q = q[q["se"] > 0]
            q["z"] = np.where(q["alt"] == q["ref_allele"], 1, -1) * q["beta"] / q["se"]
            q["trait"] = q["dataset"] + "|" + q["molecular_trait_id"]
            n = (q.groupby("trait")["an"].median() / 2).rename("n")
            q = q.merge(n, on="trait")
            # a trait must keep its QTL signal after matching (min P < threshold among matched variants)
            mp = q.groupby("trait")["pvalue"].min()
            q = q[q["trait"].isin(mp.index[mp < a.qtl_p])]
            q = q.drop_duplicates(["trait", "variant"])
            ss.append(q[["trait", "variant", "z", "n"]])
            tr = q.groupby("trait").agg(dataset=("dataset", "first"), study=("study", "first"), context=("context", "first"),
                                        quant=("quant", "first"), gene_id=("gene_id", "first"),
                                        molecular_trait_id=("molecular_trait_id", "first"), n=("n", "first"),
                                        n_variants=("variant", "size"), min_p=("pvalue", "min")).reset_index()
        tr.to_csv(f"{od}/traits.tsv", sep="\t", index=False)
        S = pd.concat(ss, ignore_index=True)
        S.to_csv(f"{od}/sumstat.tsv.gz", sep="\t", index=False, compression="gzip", float_format="%.6g")
        m[["variant", "rsid" if "rsid" in m else "ID", "CHR", "POS_hg38", "POS_hg19", "ref_allele", "z_aud"]].to_csv(
            f"{od}/variants.tsv", sep="\t", index=False)
        Rm.astype("<f4").tofile(f"{od}/ld.f32")
        info.update({"n_qtl_traits": len(tr), "status": "ready"})
        pd.DataFrame([info]).to_csv(f"{od}/info.tsv", sep="\t", index=False)
        print({k: info[k] for k in ("region_id", "ld_file", "n_region_variants", "n_matched", "frac_matched", "n_qtl_traits",
                                    "ld_diag_ok")}, flush=True)
    if last and last not in KEEP_NPZ:
        for ext in ("npz", "gz"):
            if os.path.exists(f"{UKB_LD}/{last}.{ext}"):
                os.remove(f"{UKB_LD}/{last}.{ext}")
    ex.shutdown()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["qtl", "prep"])
    p.add_argument("--anc", choices=list(NAMES))
    p.add_argument("--regions", default=None)
    p.add_argument("--qtl-p", type=float, default=1e-4)
    p.add_argument("--force", action="store_true")
    a = p.parse_args()
    stage_qtl(a) if a.stage == "qtl" else stage_prep(a)
