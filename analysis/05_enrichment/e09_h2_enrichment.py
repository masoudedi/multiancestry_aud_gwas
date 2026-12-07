"""E09. Heritability enrichment (%h2 / %SNPs) of the significant tissue / cell-type annotations, with the
baselineLD v2.2 model (97 annotations), as the alkesgroup readme recommends for enrichment estimates (baseline v1.2 is
used for the P values of tau in E07). LDSC 1.0.1 --h2 with --overlap-annot, --frqfile-chr (MAF > 5 % SNPs for the
proportions) and --print-coefficients; one run per annotation (annotation + baselineLD v2.2).

  python -I e09_h2_enrichment.py <resources> <work> <repo> <gwas> <dataset>:<code>[,<code>] [...]
Outputs: $EN_WORK/h2enr/<gwas>.<dataset>.<code>.results (+ .log)
"""
import gzip, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd

RES, WORK, REPO, GWAS = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
X = RES / "sldsc_zenodo10515792" / "x"
(WORK / "h2enr").mkdir(exist_ok=True)


def thin_annot(ds, code):
    """<code>.<chr>.annot.gz next to the per-type LD scores (needed by --overlap-annot)."""
    codes = pd.read_csv(WORK / "annot" / ds / "codes.tsv", sep="\t")["code"].tolist()
    chunk = codes.index(code) // 80 + 1
    for c in range(1, 23):
        dst = WORK / "ld" / ds / f"{code}.{c}.annot.gz"
        if dst.exists():
            continue
        a = pd.read_csv(WORK / "annot" / ds / f"{ds}.c{chunk}.{c}.annot.gz", sep="\t", usecols=[code])
        a.to_csv(dst, sep="\t", index=False, compression="gzip")


def run(ds, code):
    out = WORK / "h2enr" / f"{GWAS}.{ds}.{code}"
    if Path(f"{out}.results").exists():
        return f"skip {ds} {code}"
    thin_annot(ds, code)
    cmd = ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{REPO}:/repo:ro", "-v", f"{WORK}:/work",
           "-v", f"{X}:/ref:ro", "ldsc:1.0.1", "python", "ldsc.py",
           "--h2", f"/repo/results/ldsc/panukb/munged/{GWAS}.sumstats.gz",
           "--ref-ld-chr", f"/work/ld/{ds}/{code}.,/ref/baselineLD_v2.2/baselineLD.",
           "--w-ld-chr", "/ref/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.",
           "--frqfile-chr", "/ref/1000G_Phase3_frq/1000G.EUR.QC.",
           "--overlap-annot", "--print-coefficients", "--out", f"/work/h2enr/{GWAS}.{ds}.{code}"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    ok = Path(f"{out}.results").exists()
    return f"{'done' if ok else 'FAILED'} {ds} {code}" + ("" if ok else f": {r.stdout[-600:]} {r.stderr[-600:]}")


jobs = []
for a in sys.argv[5:]:
    ds, cc = a.split(":")
    jobs += [(ds, c) for c in cc.split(",")]
with ThreadPoolExecutor(3) as ex:
    for msg in ex.map(lambda j: run(*j), jobs):
        print(msg, flush=True)
