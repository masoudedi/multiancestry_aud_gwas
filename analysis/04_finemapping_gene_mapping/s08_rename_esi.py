"""Copy an SMR BESD panel whose SNPs are named chr:bp (hg19) and rename them to rsIDs, so SMR can match them to
our GWAS and the 1000G LD reference (both rsID-keyed). Used for the Hannon et al. mQTL panels from the SMR data
page. Matching: chromosome, hg19 position and alleles (either orientation) in the MAGMA 1000G EUR .bim; SNPs
without a match keep their chr:bp name (SMR then ignores them). Only the .esi changes; .besd/.epi are copied.

    python s08_rename_esi.py <in prefix> <out prefix> <1000G .bim>
"""
import shutil
import sys

import pandas as pd

src, dst, bim = sys.argv[1:4]
b = pd.read_csv(bim, sep="\t", header=None, usecols=[0, 1, 3, 4, 5], names=["c", "rs", "bp", "a1", "a2"])
b["k"] = b["c"].astype(str) + ":" + b["bp"].astype(str)
b = b.drop_duplicates("k").set_index("k")
e = pd.read_csv(f"{src}.esi", sep="\t", header=None, dtype=str, keep_default_na=False)  # alleles can be "NA"
m = b.reindex(e[1])
ok = m["rs"].notna().values & (((m["a1"].values == e[4].values) & (m["a2"].values == e[5].values)) |
                               ((m["a1"].values == e[5].values) & (m["a2"].values == e[4].values)))
e.loc[ok, 1] = m["rs"].values[ok]
e.to_csv(f"{dst}.esi", sep="\t", header=False, index=False)
for ext in ("besd", "epi"):
    shutil.copy(f"{src}.{ext}", f"{dst}.{ext}")
print(f"{dst}: {ok.sum():,} of {len(e):,} SNPs renamed to rsIDs ({100 * ok.mean():.1f}%)")
