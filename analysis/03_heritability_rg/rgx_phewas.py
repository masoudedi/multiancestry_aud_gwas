#!/usr/bin/env python3
"""
Step A of the external genetic-correlation screen (PGC-MDD 2025 approach, Adams et al. 2025 Cell): look up the
COJO-selected AUD variants in OpenGWAS at its standard look-up threshold (P < 1e-5) and fetch the metadata of every
dataset returned.

Input : <out>/phewas/lookup_snps.txt (one rsID per line; all independent variants and lead variants of every AUD
        analysis in Supplementary Table 8)
Output: <out>/phewas/phewas_hits.tsv     one row per variant x dataset with P < 1e-5
        <out>/phewas/gwasinfo_hits.tsv   OpenGWAS metadata of every dataset in phewas_hits.tsv
        <out>/phewas/gwasinfo_all.tsv    metadata of all OpenGWAS datasets (used to find PAU2's comparison traits by PMID)
Token : ~/.config/opengwas/token (JWT from https://api.opengwas.io; never written to the repository)

Usage: python3 rgx_phewas.py results/rg_traits/panukb
"""
import json
import os
import sys
import subprocess
import tempfile
import time
import urllib.parse

API = "https://api.opengwas.io/api"
TOKEN = open(os.path.expanduser("~/.config/opengwas/token")).read().strip()


def curl(endpoint, fields=None, tries=5):
    """OpenGWAS API request with curl, retried up to `tries` times."""
    hdr = tempfile.NamedTemporaryFile(delete=False).name
    cmd = ["curl", "-s", "-S", "--fail", "-m", "900", "-D", hdr, "-H", f"Authorization: Bearer {TOKEN}"]
    if fields is not None:
        cmd += ["-X", "POST", "--data", urllib.parse.urlencode(fields, doseq=True)]
    cmd.append(f"{API}/{endpoint}")
    for k in range(tries):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0:
            rem = next((l.split(":", 1)[1].strip() for l in open(hdr)
                        if l.lower().startswith("x-allowance-remaining")), None)
            os.unlink(hdr)
            return json.loads(r.stdout), rem
        print(f"  {endpoint}: {r.stderr.strip()}; retry {k + 1}", flush=True)
        time.sleep(30 * (k + 1))
    sys.exit(f"ERROR: {endpoint} failed {tries} times")


def post(endpoint, fields):
    return curl(endpoint, fields)


def get(endpoint):
    return curl(endpoint)[0]


def write_tsv(path, rows, cols):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)).replace("\t", " ").replace("\n", " ")
                               for c in cols) + "\n")


def main():
    out = sys.argv[1]
    snps = [l.strip() for l in open(f"{out}/phewas/lookup_snps.txt") if l.strip()]
    print(f"{len(snps)} variants")
    hits = []
    for i in range(0, len(snps), 20):
        batch = snps[i:i + 20]
        d, rem = post("phewas", {"variant": batch, "pval": "1e-5"})
        hits += d
        print(f"  variants {i + 1}-{i + len(batch)}: {len(d)} hits (allowance remaining {rem})", flush=True)
    cols = ["rsid", "id", "trait", "chr", "position", "ea", "nea", "eaf", "beta", "se", "p", "n"]
    write_tsv(f"{out}/phewas/phewas_hits.tsv", hits, cols)
    print(f"phewas_hits.tsv: {len(hits)} rows, {len({h['rsid'] for h in hits})} variants, "
          f"{len({h['id'] for h in hits})} datasets")

    info = get("gwasinfo")  # all datasets (one request)
    info = list(info.values()) if isinstance(info, dict) else info
    keys = sorted({k for r in info for k in r})
    first = ["id", "trait", "population", "sample_size", "ncase", "ncontrol", "pmid", "author", "year", "consortium",
             "category", "subcategory", "unit", "sex", "build", "nsnp", "batch"]
    cols = first + [k for k in keys if k not in first]
    write_tsv(f"{out}/phewas/gwasinfo_all.tsv", info, cols)
    ids = {h["id"] for h in hits}
    write_tsv(f"{out}/phewas/gwasinfo_hits.tsv", [r for r in info if r.get("id") in ids], cols)
    print(f"gwasinfo_all.tsv: {len(info)} datasets; gwasinfo_hits.tsv: {sum(r.get('id') in ids for r in info)}")


if __name__ == "__main__":
    main()
