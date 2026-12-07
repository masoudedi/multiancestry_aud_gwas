"""E07. S-LDSC per tissue / cell type (PGC-MDD 2025; Finucane 2018 LDSC-SEG mode without a control set):
each type's annotation (SNPs within 100 kb of its top-10 % genes) is added to the baseline model v1.2 (53 annotations)
and tested with --h2-cts; one-sided P of the coefficient (tau) Z. Original LDSC 1.0.1 (Docker ldsc:1.0.1),
HapMap3 no-MHC regression weights, 1000G phase 3 EUR LD scores, munged summary statistics of the LDSC analysis
(results/ldsc/panukb/munged/).

  python -I e07_sldsc.py <resources> <work> <repo> <gwas id>:<dataset>,<dataset> [...]
A dataset written <dataset>+<control> adds the control's single annotation to the baseline (e.g.
catlas_subclass+catlas_all: union of all CATLAS cCREs, so each subclass is tested against open chromatin in
general, as in Li 2023 / Corces 2020). The output keeps the plain <dataset> name.
Outputs: $EN_WORK/sldsc/<gwas>.<dataset>.cell_type_results.txt (+ .log)
"""
import pandas as pd
import subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

RES, WORK, REPO = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
X = RES / "sldsc_zenodo10515792" / "x"
MUNGED = "results/ldsc/panukb/munged"
(WORK / "sldsc").mkdir(exist_ok=True)


def run(gwas, spec):
    ds, _, control = spec.partition("+")
    out = WORK / "sldsc" / f"{gwas}.{ds}"
    if Path(f"{out}.cell_type_results.txt").exists():
        return f"skip {gwas} {ds}"
    ref = "/ref/baseline_v1.2/baseline."
    if control:
        code = pd.read_csv(WORK / "annot" / control / "codes.tsv", sep="\t")["code"].tolist()
        assert len(code) == 1, f"control {control} must have one annotation"
        ref += f",/work/ld/{control}/{code[0]}."
    cmd = ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{REPO}:/repo:ro", "-v", f"{WORK}:/work",
           "-v", f"{X}:/ref:ro", "ldsc:1.0.1", "python", "ldsc.py",
           "--h2-cts", f"/repo/{MUNGED}/{gwas}.sumstats.gz",
           "--ref-ld-chr", ref,
           "--ref-ld-chr-cts", f"/work/ld/{ds}/{ds}.ldcts",
           "--w-ld-chr", "/ref/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.",
           "--out", f"/work/sldsc/{gwas}.{ds}"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    ok = Path(f"{out}.cell_type_results.txt").exists()
    return f"{'done' if ok else 'FAILED'} {gwas} {ds}" + ("" if ok else f": {r.stdout[-800:]} {r.stderr[-800:]}")


jobs = []
for a in sys.argv[4:]:
    g, dss = a.split(":")
    jobs += [(g, d) for d in dss.split(",")]
with ThreadPoolExecutor(3) as ex:
    for msg in ex.map(lambda j: run(*j), jobs):
        print(msg, flush=True)
