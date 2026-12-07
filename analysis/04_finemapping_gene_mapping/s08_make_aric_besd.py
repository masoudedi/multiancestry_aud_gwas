"""Build an SMR BESD panel from the ARIC plasma cis-pQTL summary statistics (Zhang et al. 2022 Nat Genet).

Input: the ARIC results zip (EA.zip or AA.zip from jh-pwas.s3.amazonaws.com/results/; one PLINK2 glm.linear file per
SomaScan aptamer, cis window +-500 kb, hg38 positions, rsIDs) and seqid.txt (aptamer -> UniProt, gene symbol,
chromosome, transcription start site, hg38).
Output: an SMR query file (SNP Chr BP A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation b se p), then
`smr --qfile --make-besd` -> <out>.besd/.esi/.epi.

SMR matches GWAS and LD-reference SNPs by rsID, so the hg38 positions only define the cis window (SNP and probe
positions are both hg38, so they agree). Aptamers without a TSS in seqid.txt or without rsIDs are skipped.

    python s08_make_aric_besd.py <results zip> <seqid.txt> <out prefix> <smr binary>
"""
import subprocess
import sys
import zipfile

import pandas as pd


def main():
    zpath, seqid, out, smr = sys.argv[1:5]
    s = pd.read_csv(seqid, sep="\t").dropna(subset=["chromosome_name", "transcription_start_site"])
    s = s[s["chromosome_name"].astype(str).isin([str(c) for c in range(1, 23)])]
    tss = s.set_index("seqid_in_sample")
    q = open(f"{out}.qfile", "w")
    q.write("SNP\tChr\tBP\tA1\tA2\tFreq\tProbe\tProbe_Chr\tProbe_bp\tGene\tOrientation\tb\tse\tp\n")
    n_probe = n_skip = n_rows = 0
    with zipfile.ZipFile(zpath) as z:
        for name in z.namelist():
            if not name.endswith(".glm.linear"):
                continue
            probe = name.split("/")[-1].replace(".PHENO1.glm.linear", "")
            if probe not in tss.index:
                n_skip += 1
                continue
            d = pd.read_csv(z.open(name), sep="\t")
            d = d[d["ID"].astype(str).str.startswith("rs") & (d["TEST"] == "ADD") & d["BETA"].notna()]
            if d.empty:
                n_skip += 1
                continue
            a2 = d["REF"].where(d["A1"] == d["ALT"], d["ALT"])
            t = tss.loc[probe]
            o = pd.DataFrame({"SNP": d["ID"], "Chr": d["#CHROM"], "BP": d["POS"], "A1": d["A1"], "A2": a2,
                              "Freq": d["A1_FREQ"], "Probe": probe, "Probe_Chr": int(t["chromosome_name"]),
                              "Probe_bp": int(t["transcription_start_site"]),
                              "Gene": str(t["entrezgenesymbol"]).replace(" ", ";"),  # multi-gene aptamers
                              "Orientation": "NA", "b": d["BETA"], "se": d["SE"], "p": d["P"]})
            o = o.drop_duplicates("SNP")
            o.to_csv(q, sep="\t", index=False, header=False)
            n_probe += 1
            n_rows += len(o)
    q.close()
    print(f"aptamers written {n_probe:,}, skipped {n_skip:,}; rows {n_rows:,}")
    subprocess.run([smr, "--qfile", f"{out}.qfile", "--make-besd", "--out", out], check=True,
                   stdout=open(f"{out}.make_besd.log", "w"), stderr=subprocess.STDOUT)
    print(f"BESD written: {out}.besd")


if __name__ == "__main__":
    main()
