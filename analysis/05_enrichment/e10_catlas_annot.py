"""E10. S-LDSC annotations from cell-type open chromatin: CATLAS human brain (Li et al. 2023 Science, snATAC-seq of
1.1 M nuclei, 42 regions, 3 adult donors; catlas.org/humanbrain). Complements E04 (expression-specific genes +-100 kb):
here a SNP is annotated if it lies inside a candidate cis-regulatory element (cCRE, 500 bp) accessible in the cell
type, so the test is on regulatory DNA, not on gene neighbourhoods.

Inputs ($RES/catlas_li2023/, downloaded from catlas.org/catlasv1/humanbrain/data/):
  subclass/<SUBCLASS>.bed   cCREs per cell subclass (hg38; chr start end id score), 44 files, Table S5 names
  cCREs_all.bed             union of all cCREs (544,735) = control annotation (open chromatin of any brain cell type)
SNPs: 1000G phase 3 EUR plink files (hg19) of the S-LDSC reference. Peaks are hg38, so each SNP gets its hg38
position from the alkesgroup GRCh38 bim files (same rsIDs; 99.6-99.9 % of SNPs found; SNPs without an hg38
position on the same chromosome are left unannotated). LD scores stay in hg19 (cM map), as for all other datasets.

Datasets written (same layout as E04, so E05 and E07 run unchanged):
  catlas_subclass   one binary column per subclass (code T001.., codes.tsv with the subclass names)
  catlas_all        one column: union of all cCREs (the control added to baseline v1.2 in E07 for catlas_subclass)

  python -I e10_catlas_annot.py <resources> <work>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RES, WORK = Path(sys.argv[1]), Path(sys.argv[2])
C = RES / "catlas_li2023"
X = RES / "sldsc_zenodo10515792" / "x"
PLINK19 = X / "1000G_EUR_Phase3_plink" / "1000G.EUR.QC"
BIM38 = X / "GRCh38" / "plink_files" / "1000G.EUR.hg38"
CHUNK = 80


def read_bed(path):
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "start", "end"],
                    dtype={"chr": str, "start": np.int64, "end": np.int64})
    b["chr"] = b["chr"].str.replace("chr", "")
    return b


def in_intervals(pos, starts, ends):
    """pos (any order) inside any half-open BED interval [start, end) -> bool; 1-based SNP positions, so a SNP at
    1-based p is inside if start < p <= end."""
    o = np.argsort(starts)
    s, e = starts[o], ends[o]
    e = np.maximum.accumulate(e)                 # merged reach of all intervals starting at or before each start
    k = np.searchsorted(s, pos, side="left") - 1  # last interval with start < pos
    ok = k >= 0
    out = np.zeros(len(pos), dtype=bool)
    out[ok] = pos[ok] <= e[k[ok]]
    return out


def subclass_names():
    """Table S4 (taxonomy; xlsx read without openpyxl): columns B class name, E subclass name, G cell-type code
    (e.g. CT-1, ITL6-1-2, ET). A subclass file name is the type code without its last '-n' ('_' for '-'), or the
    type code itself when the subclass has one type. Returns {file stem: (subclass name, class name)}."""
    import re
    import zipfile
    z = zipfile.ZipFile(C / "tables" / "Table S4 - Human brain cell taxonmy and annotation.xlsx")
    ss = [re.sub("<[^>]+>", "", s) for s in re.findall(r"<si>(.*?)</si>", z.read("xl/sharedStrings.xml").decode())]
    out = {}
    for r in re.findall(r"<row[^>]*>(.*?)</row>", z.read("xl/worksheets/sheet1.xml").decode()):
        d = {}
        for ref, attr, body in re.findall(r'<c r="([A-Z]+)\d+"([^>]*)>(.*?)</c>', r):
            v = re.search(r"<v>(.*?)</v>", body)
            v = v.group(1) if v else ""
            d[ref] = ss[int(v)] if 't="s"' in attr and v else v
        if not {"B", "D", "E", "G"} <= d.keys() or d["G"] in ("", "Cell type"):
            continue
        # column D is the subclass code in display form (IT-L2/3 -> file ITL23, IT-L6-1 -> ITL6_1, IT-V1C -> ITV1C)
        disp = re.sub(r"^IT-", "IT", d["D"].replace("/", ""))
        for code in (d["G"], re.sub(r"-\d+$", "", d["G"]), disp):
            out.setdefault(code.replace("-", "_"), (d["E"], d["B"]))
    return out


def main():
    files = sorted((C / "subclass").glob("*.bed"))
    types = pd.DataFrame({"type": [f.stem for f in files]})
    types["code"] = [f"T{i + 1:03d}" for i in range(len(types))]
    beds = {r.code: read_bed(C / "subclass" / f"{r.type}.bed") for r in types.itertuples()}
    # cCREs_all.bed lists each cCRE once per cell type that has it (6.7 M rows): keep unique elements
    allb = read_bed(C / "cCREs_all.bed").drop_duplicates()
    names = subclass_names()
    types["n_cCREs"] = types["code"].map({k: len(v) for k, v in beds.items()})
    print(f"{len(types)} subclasses; cCREs per subclass median {types['n_cCREs'].median():.0f} "
          f"(range {types['n_cCREs'].min()}-{types['n_cCREs'].max()}); union {len(allb):,}", flush=True)
    for ds in ("catlas_subclass", "catlas_all"):
        (WORK / "annot" / ds).mkdir(parents=True, exist_ok=True)
    nsnp = {c: 0 for c in types["code"]}
    nall = n_tot = n_nopos = 0
    for chrom in range(1, 23):
        bim = pd.read_csv(f"{PLINK19}.{chrom}.bim", sep="\t", header=None, usecols=[1], names=["SNP"])
        b38 = pd.read_csv(f"{BIM38}.{chrom}.bim", sep="\t", header=None, usecols=[1, 3], names=["SNP", "BP"])
        b38 = b38.drop_duplicates("SNP", keep=False).set_index("SNP")["BP"]
        pos = bim["SNP"].map(b38).to_numpy()
        has = ~np.isnan(pos)
        p = pos[has].astype(np.int64)
        n_tot += len(bim)
        n_nopos += int((~has).sum())
        cols = {}
        for code, b in beds.items():
            bc = b[b["chr"] == str(chrom)]
            a = np.zeros(len(bim), dtype=np.int8)
            if len(bc):
                a[has] = in_intervals(p, bc["start"].to_numpy(), bc["end"].to_numpy())
            cols[code] = a
            nsnp[code] += int(a.sum())
        codes = list(types["code"])
        for k in range(0, len(codes), CHUNK):
            sub = codes[k:k + CHUNK]
            pd.DataFrame({c: cols[c] for c in sub}).to_csv(
                WORK / "annot" / "catlas_subclass" / f"catlas_subclass.c{k // CHUNK + 1}.{chrom}.annot.gz",
                sep="\t", index=False, compression="gzip")
        ba = allb[allb["chr"] == str(chrom)]
        a = np.zeros(len(bim), dtype=np.int8)
        a[has] = in_intervals(p, ba["start"].to_numpy(), ba["end"].to_numpy())
        nall += int(a.sum())
        pd.DataFrame({"ALLCCRE": a}).to_csv(WORK / "annot" / "catlas_all" / f"catlas_all.c1.{chrom}.annot.gz",
                                            sep="\t", index=False, compression="gzip")
    types["label"] = [f"{t}: {names[t][0]}" if t in names else t for t in types["type"]]
    types["class"] = [names[t][1] if t in names else "" for t in types["type"]]
    # subclasses with < 1,000 cCREs (PER: 92, "too few nuclei" in Table S4; EC: 852) give unstable S-LDSC
    # estimates: annotated (LD scores exist) but not tested (E05 leaves them out of the .ldcts file)
    types["tested"] = types["n_cCREs"] >= 1000
    missing = [t for t in types["type"] if t not in names]
    if missing:
        print(f"no Table S5 name for: {missing}", flush=True)
    types["prop_snps_annotated"] = types["code"].map(lambda c: nsnp[c] / n_tot)
    types.to_csv(WORK / "annot" / "catlas_subclass" / "codes.tsv", sep="\t", index=False)
    pd.DataFrame({"type": ["all_cCREs"], "code": ["ALLCCRE"], "label": ["union of all CATLAS cCREs"],
                  "n_cCREs": [len(allb)], "prop_snps_annotated": [nall / n_tot]}).to_csv(
        WORK / "annot" / "catlas_all" / "codes.tsv", sep="\t", index=False)
    print(f"1000G EUR SNPs {n_tot:,}; without hg38 position {n_nopos:,} ({n_nopos / n_tot:.2%}); in any cCRE "
          f"{nall / n_tot:.2%}; per subclass median {types['prop_snps_annotated'].median():.2%}", flush=True)


if __name__ == "__main__":
    main()
