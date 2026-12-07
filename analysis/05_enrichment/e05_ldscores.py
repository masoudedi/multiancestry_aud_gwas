"""E05. LD scores of the tissue / cell-type annotations (E04), then one LDSC prefix per type for --h2-cts.

LD scores: PolyFun's Python 3 port of LDSC (`--l2`, private copy in $EN_WORK/ldsc_native with one fix: newer
bitarray returns an iterator from decode(), wrapped in list()). Checked on chr22: the 53 baseline v1.2 LD scores and
M_5_50 are reproduced exactly (max |diff| 0). Settings as the published baseline: 1000G phase 3 EUR plink (hg19),
--ld-wind-cm 1, --print-snps HapMap3 without MHC (hm3_no_MHC.list.txt), thin annotations.
Jobs = dataset x chunk x chromosome, run in parallel (EN_JOBS, default 5; 2 BLAS threads each); finished jobs skipped.

  python -I e05_ldscores.py <resources> <work> <dataset> [...]
Outputs: $EN_WORK/ld/<dataset>/raw/<ds>.c<k>.<chr>.l2.*, per type $EN_WORK/ld/<dataset>/<code>.<chr>.l2.{ldscore.gz,M,M_5_50},
         $EN_WORK/ld/<dataset>/<dataset>.ldcts (label, prefix as seen inside the LDSC container: /work/ld/<ds>/<code>.)
"""
import os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd

RES, WORK = Path(sys.argv[1]), Path(sys.argv[2])
DATASETS = sys.argv[3:]
X = RES / "sldsc_zenodo10515792" / "x"
PY = os.environ.get("FM_PY", "python")
LDSC = WORK / "ldsc_native" / "ldsc.py"
NJ = int(os.environ.get("EN_JOBS", "5"))
env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2", VECLIB_MAXIMUM_THREADS="2")


def job(ds, annot):
    m = re.match(rf"{ds}\.(c\d+)\.(\d+)\.annot\.gz$", annot.name)
    chunk, chrom = m.group(1), m.group(2)
    raw = WORK / "ld" / ds / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    out = raw / f"{ds}.{chunk}.{chrom}"
    if Path(f"{out}.l2.M_5_50").exists():
        return f"skip {out.name}"
    cmd = [str(PY), str(LDSC), "--l2", "--bfile", str(X / "1000G_EUR_Phase3_plink" / f"1000G.EUR.QC.{chrom}"),
           "--ld-wind-cm", "1", "--annot", str(annot), "--thin-annot",
           "--print-snps", str(RES / "sldsc_zenodo10515792" / "hm3_no_MHC.list.txt"), "--out", str(out)]
    r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if r.returncode != 0 or not Path(f"{out}.l2.M_5_50").exists():
        return f"FAILED {out.name}: {r.stderr[-500:]}"
    return f"done {out.name}"


def split(ds):
    """Per-type LDSC prefixes: <code>.<chr>.l2.ldscore.gz (CHR SNP BP <code>L2) + .M + .M_5_50."""
    d = WORK / "ld" / ds
    codes = pd.read_csv(WORK / "annot" / ds / "codes.tsv", sep="\t")
    chunks = sorted({p.name.split(".")[1] for p in (d / "raw").glob(f"{ds}.c*.1.l2.ldscore.gz")}, key=lambda c: int(c[1:]))
    for chrom in range(1, 23):
        for ch in chunks:
            base = d / "raw" / f"{ds}.{ch}.{chrom}"
            ld = pd.read_csv(f"{base}.l2.ldscore.gz", sep="\t")
            cols = [c for c in ld.columns if c.endswith("L2")]
            M = open(f"{base}.l2.M").read().split()
            M5 = open(f"{base}.l2.M_5_50").read().split()
            assert len(M) == len(cols) == len(M5)
            for i, c in enumerate(cols):
                # LDSC names a single-annotation column plain "L2" (e.g. the catlas_all control)
                code = c[:-2] if c != "L2" else codes["code"].item()
                ld[["CHR", "SNP", "BP", c]].to_csv(d / f"{code}.{chrom}.l2.ldscore.gz", sep="\t", index=False,
                                                    compression="gzip", float_format="%.3f")
                open(d / f"{code}.{chrom}.l2.M", "w").write(M[i] + "\n")
                open(d / f"{code}.{chrom}.l2.M_5_50", "w").write(M5[i] + "\n")
    tested = codes[codes["tested"].astype(bool)] if "tested" in codes.columns else codes   # E10 marks small sets
    with open(d / f"{ds}.ldcts", "w") as f:
        for code in tested["code"]:
            f.write(f"{code}\t/work/ld/{ds}/{code}.\n")
    print(f"[{ds}] split into {len(codes)} per-type LD score sets", flush=True)


if __name__ == "__main__":
    jobs = [(ds, a) for ds in DATASETS for a in sorted((WORK / "annot" / ds).glob(f"{ds}.c*.*.annot.gz"))]
    # largest chromosomes first so the pool ends evenly
    jobs.sort(key=lambda j: int(re.search(r"\.(\d+)\.annot", j[1].name).group(1)))
    print(f"{len(jobs)} LD-score jobs, {NJ} in parallel", flush=True)
    fails = 0
    with ThreadPoolExecutor(NJ) as ex:
        for i, msg in enumerate(ex.map(lambda j: job(*j), jobs), 1):
            if msg.startswith("FAILED"):
                fails += 1
            if msg.startswith("FAILED") or i % 25 == 0 or i == len(jobs):
                print(f"[{i}/{len(jobs)}] {msg}", flush=True)
    if fails:
        sys.exit(f"{fails} jobs failed")
    for ds in DATASETS:
        split(ds)
    print("E05 done", flush=True)
