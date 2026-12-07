#!/usr/bin/env python3
"""
LDlink LDtrait (NCI; https://ldlink.nih.gov) for our lead variants: every GWAS Catalog association whose variant is in LD
with a lead (r2 >= --r2, within +/- --window bp) in a 1000 Genomes population. The raw responses are saved unchanged;
parsing, the r2 > 0.2 filter and the tiers are in ldtrait_process.py.

Input: --leads TSV with columns rsid and ld_pop (one row per variant x population; other columns ignored; duplicates fine).
Token: --token-file (first whitespace-separated field). It goes only into the request URL. It is never written to a file,
log or message: every error text is masked before it is printed or saved.

Request (one at a time, as LDlink asks; retries with backoff):
  POST https://ldlink.nih.gov/LDlinkRest/ldtrait?token=...   JSON {snps: rsIDs joined by "\\n" (<= --batch),
  pop, r2_d: "r2", r2_d_threshold: --r2, window: --window, genome_build: --build}
Responses: tab-separated table (Query, GWAS Trait, PMID, RS Number, Position (GRCh38), Alleles, R2, D', Risk Allele,
  Effect Size (95% CI), Beta or OR, P-value), optionally followed by "Warning(s):" lines naming query variants that
  LDlink could not use; or a JSON {"error": ...}. Two JSON errors are answers, not failures:
  "No entries in the GWAS Catalog are identified ..." (no association for any variant of the batch) and
  "Input SNP list does not contain any valid RS numbers ..." (every variant of the batch flagged).

Outputs in --outdir (raw data; keep apart from the processed tables):
  raw/<POP>/<batch id>.txt  each response, byte for byte (batch id = first 12 hex of MD5 of pop + sorted rsIDs)
  requests.tsv              one row per request: UTC time, pop, batch id, n_snps, snps, r2, window, build, HTTP status,
                            outcome (table / no_entries / all_invalid / error), seconds, bytes, MD5, attempt, error (masked)
  query_params.json         the fixed parameters and the API endpoint (no token)
Resumable and incremental: variants already answered in this --outdir for a population (outcome table, no_entries or
all_invalid) are not queried again; new variants for that population go into new batches.

Usage: python ldtrait_query.py --leads results/ldtrait/lead_snps_queries.tsv \\
         --token-file ldtrait/ldlink_token.tsv --outdir results/ldtrait/raw_api
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request

API = "https://ldlink.nih.gov/LDlinkRest/ldtrait"
OK_OUTCOMES = {"table", "no_entries", "all_invalid"}
REQ_COLS = ["utc_time", "pop", "batch_id", "n_snps", "snps", "r2_d_threshold", "window", "genome_build", "http_status",
            "outcome", "seconds", "bytes", "md5", "attempt", "error"]


def classify(text):
    t = text.lstrip()
    if t.startswith("Query\t"):
        return "table", ""
    if t.startswith("{"):
        try:
            err = str(json.loads(t).get("error", ""))
        except ValueError:
            return "error", "unparseable JSON response"
        if err.startswith("No entries in the GWAS Catalog"):
            return "no_entries", err
        if err.startswith("Input SNP list does not contain any valid RS numbers"):
            return "all_invalid", err
        return "error", err or "JSON without an error field"
    return "error", "unexpected response start: " + t[:80].replace("\n", " ")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--leads", required=True)
    ap.add_argument("--token-file", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--r2", default="0.1", help="r2 threshold sent to LDtrait (default 0.1; ldtrait_process.py applies r2 > 0.2)")
    ap.add_argument("--window", default="1000000", help="bp on each side of the lead (default 1,000,000)")
    ap.add_argument("--build", default="grch38")
    ap.add_argument("--batch", type=int, default=10, help="variants per request (LDtrait allows up to 50)")
    ap.add_argument("--tries", type=int, default=4)
    ap.add_argument("--timeout", type=int, default=1800)
    a = ap.parse_args()

    tok = open(a.token_file).read().split()[0]
    mask = lambda s: str(s).replace(tok, "***")
    os.makedirs(os.path.join(a.outdir, "raw"), exist_ok=True)
    with open(os.path.join(a.outdir, "query_params.json"), "w") as fh:
        json.dump({"endpoint": API, "method": "POST (JSON body), token as URL parameter (not recorded)",
                   "r2_d": "r2", "r2_d_threshold": a.r2, "window": a.window, "genome_build": a.build,
                   "batch_size": a.batch, "leads_file": a.leads}, fh, indent=1)

    want = {}
    with open(a.leads) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            want.setdefault(r["ld_pop"], set()).add(r["rsid"])
    reqf = os.path.join(a.outdir, "requests.tsv")
    done = {}
    if os.path.exists(reqf):
        with open(reqf) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["outcome"] in OK_OUTCOMES and r["r2_d_threshold"] == a.r2 and r["window"] == a.window \
                        and r["genome_build"] == a.build:
                    done.setdefault(r["pop"], set()).update(r["snps"].split(","))
    new = not os.path.exists(reqf)
    rq = open(reqf, "a", newline="")
    w = csv.DictWriter(rq, fieldnames=REQ_COLS, delimiter="\t", lineterminator="\n")
    if new:
        w.writeheader()

    n_fail = 0
    for pop in sorted(want):
        todo = sorted(want[pop] - done.get(pop, set()))
        print(f"{pop}: {len(want[pop])} variants, {len(want[pop]) - len(todo)} already answered, {len(todo)} to query", flush=True)
        os.makedirs(os.path.join(a.outdir, "raw", pop), exist_ok=True)
        for i in range(0, len(todo), a.batch):
            snps = todo[i:i + a.batch]
            bid = hashlib.md5((pop + "|" + ",".join(snps)).encode()).hexdigest()[:12]
            body = json.dumps({"snps": "\n".join(snps), "pop": pop, "r2_d": "r2", "r2_d_threshold": a.r2,
                               "window": a.window, "genome_build": a.build}).encode()
            for attempt in range(1, a.tries + 1):
                t0, status, text, err = time.time(), "", "", ""
                try:
                    req = urllib.request.Request(f"{API}?token={tok}", data=body, method="POST",
                                                 headers={"Content-Type": "application/json"})
                    with urllib.request.urlopen(req, timeout=a.timeout) as r:
                        status, text = r.status, r.read().decode("utf-8", errors="replace")
                except urllib.error.HTTPError as e:
                    status, text = e.code, e.read().decode("utf-8", errors="replace")
                    err = f"HTTP {e.code}"
                except Exception as e:  # timeouts, connection resets
                    err = f"{type(e).__name__}: {e}"
                outcome, msg = classify(text) if text else ("error", "")
                err = mask("; ".join(x for x in (err, msg) if x))
                secs = round(time.time() - t0, 1)
                if text:
                    with open(os.path.join(a.outdir, "raw", pop, f"{bid}.txt"), "w") as fh:
                        fh.write(text)
                w.writerow(dict(utc_time=dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), pop=pop,
                                batch_id=bid, n_snps=len(snps), snps=",".join(snps), r2_d_threshold=a.r2,
                                window=a.window, genome_build=a.build, http_status=status, outcome=outcome,
                                seconds=secs, bytes=len(text.encode()),
                                md5=hashlib.md5(text.encode()).hexdigest() if text else "", attempt=attempt,
                                error=err))
                rq.flush()
                print(f"  {pop} {bid} ({len(snps)} SNPs) attempt {attempt}: {outcome} in {secs}s"
                      f"{' - ' + err[:150] if outcome == 'error' else ''}", flush=True)
                if outcome in OK_OUTCOMES:
                    break
                time.sleep(min(300, 30 * 2 ** (attempt - 1)))
            else:
                n_fail += 1
    rq.close()
    print(f"Done; batches failed after {a.tries} attempts: {n_fail}")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
