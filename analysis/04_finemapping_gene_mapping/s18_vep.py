#!/usr/bin/env python3
"""
S18: functional annotation of credible-set variants with Ensembl VEP (REST, GRCh38):
consequence per canonical transcript, impact, AlphaMissense, SpliceAI (max delta score, distance 500 bp), CADD.

Input: one or more fine-mapping per-variant tables (s17w_coding.py --prep) with SNP (rsID), A1, A2, PIP,
in_CS. Variants in a credible set (or with PIP >= --min-pip) are queried by rsID, 200 per request; responses are
cached in --cache (JSON per batch), so reruns don't query again. For each variant, the transcript consequences of
the GWAS alt allele (the allele of A1/A2 that is not the GRCh38 reference) on canonical transcripts are kept.

Output <out>.tsv: one row per variant x gene (SNP gene_id gene_symbol biotype consequence impact am_pathogenicity
am_class spliceai_max cadd_phred ref alt most_severe); <out>.missing.txt: rsIDs VEP did not return.

  python s18_vep.py --pip a.pip.tsv.gz --pip b.pip.tsv.gz --cache work/finemapping/vep_cache --out .../cs_vep
"""
import argparse
import glob
import hashlib
import json
import os
import time
import urllib.request

import pandas as pd

URL = ("https://rest.ensembl.org/vep/homo_sapiens/id?canonical=1&mane=1&AlphaMissense=1&SpliceAI=2&CADD=1"
       "&numbers=0&domains=0&variant_class=0")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pip", action="append", required=True)
    p.add_argument("--min-pip", type=float, default=0.01, help="also query variants outside the CS above this PIP")
    p.add_argument("--cache", required=True)
    p.add_argument("--out", required=True)
    return p.parse_args()


def post(ids, tries=6):
    body = json.dumps({"ids": ids}).encode()
    for k in range(tries):
        try:
            req = urllib.request.Request(URL, data=body, headers={"Content-Type": "application/json",
                                                                   "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.loads(r.read())
        except Exception as e:  # rate limit or server error: back off
            wait = 5 * (k + 1)
            print(f"  request failed ({e}); retry in {wait} s", flush=True)
            time.sleep(wait)
    raise RuntimeError("VEP REST failed repeatedly")


def main():
    a = parse_args()
    os.makedirs(a.cache, exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    V = []
    for f in a.pip:
        d = pd.read_csv(f, sep="\t", usecols=["SNP", "A1", "A2", "PIP", "in_CS"])
        V.append(d[(d["in_CS"].astype(str) == "True") | (d["PIP"] >= a.min_pip)])
    V = pd.concat(V).drop_duplicates("SNP")
    V = V[V["SNP"].astype(str).str.match(r"^rs\d+$")]
    alleles = {r.SNP: {r.A1, r.A2} for r in V.itertuples()}
    ids = sorted(alleles)
    print(f"{len(ids)} variants to annotate", flush=True)

    # every record already in the cache is reused per variant (the cache files are per batch, so a new variant list
    # would otherwise query everything again); only variants never queried are sent
    res, asked = {}, set()
    for cf in sorted(glob.glob(os.path.join(a.cache, "vep_*.json"))):
        for rec in json.load(open(cf)):
            res[rec.get("input") or rec.get("id")] = rec
    for cf in sorted(glob.glob(os.path.join(a.cache, "asked_*.txt"))):
        asked.update(open(cf).read().split())
    todo = [x for x in ids if x not in res and x not in asked]
    print(f"  {len(ids) - len(todo)} from the cache, {len(todo)} to query", flush=True)
    for i in range(0, len(todo), 200):
        batch = todo[i:i + 200]
        key = hashlib.md5(",".join(batch).encode()).hexdigest()
        cf = os.path.join(a.cache, f"vep_{key}.json")
        if os.path.exists(cf):
            out = json.load(open(cf))
        else:
            out = post(batch)
            json.dump(out, open(cf, "w"))
            open(os.path.join(a.cache, f"asked_{key}.txt"), "w").write("\n".join(batch) + "\n")
            time.sleep(0.5)
        for rec in out:
            res[rec.get("input") or rec.get("id")] = rec
        print(f"  {min(i + 200, len(todo))}/{len(todo)}", flush=True)

    rows, missing = [], []
    for snp in ids:
        rec = res.get(snp)
        if rec is None:
            missing.append(snp)
            continue
        ref = rec["allele_string"].split("/")[0]
        alt = [x for x in alleles[snp] if x != ref]
        if ref not in alleles[snp] or len(alt) != 1:
            # GWAS alleles don't include the GRCh38 reference (strand or allele mismatch): keep the consequence
            # of any allele, flagged
            alt, flag = None, "allele_mismatch"
        else:
            alt, flag = alt[0], ""
        seen = False
        for tc in rec.get("transcript_consequences", []):
            if alt is not None and tc.get("variant_allele") != alt:
                continue
            if not tc.get("canonical"):
                continue
            sp = tc.get("spliceai") or {}
            am = tc.get("alphamissense") or {}
            rows.append({"SNP": snp, "ref": ref, "alt": alt or "", "flag": flag,
                         "most_severe": rec.get("most_severe_consequence"),
                         "gene_id": tc.get("gene_id"), "gene_symbol": tc.get("gene_symbol"),
                         "biotype": tc.get("biotype"), "consequence": ",".join(tc.get("consequence_terms", [])),
                         "impact": tc.get("impact"), "am_pathogenicity": am.get("am_pathogenicity"),
                         "am_class": am.get("am_class"),
                         "spliceai_max": max([sp.get(k, 0) or 0 for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL")],
                                             default=None) if sp else None,
                         "cadd_phred": tc.get("cadd_phred"), "mane": int(bool(tc.get("mane_select")))})
            seen = True
        if not seen:
            rows.append({"SNP": snp, "ref": ref, "alt": alt or "", "flag": flag,
                         "most_severe": rec.get("most_severe_consequence")})
    T = pd.DataFrame(rows).drop_duplicates()
    T.to_csv(a.out + ".tsv", sep="\t", index=False)
    open(a.out + ".missing.txt", "w").write("\n".join(missing) + ("\n" if missing else ""))
    cod = T[T["impact"].isin(["HIGH", "MODERATE"])]
    print(f"annotated {T['SNP'].nunique()} variants ({len(missing)} not returned); HIGH/MODERATE on a canonical "
          f"transcript: {cod['SNP'].nunique()} variants in {cod['gene_symbol'].nunique()} genes; "
          f"SpliceAI >= 0.2: {T.loc[T['spliceai_max'].fillna(0) >= 0.2, 'SNP'].nunique()}")


if __name__ == "__main__":
    main()
