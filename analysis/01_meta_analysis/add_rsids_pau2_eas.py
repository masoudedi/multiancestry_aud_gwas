#!/usr/bin/env python3
"""Add rsIDs to the PAU2 AUD EAS summary statistics and write them in the PAU2 AUD layout.

The PAU2 EAS file (AUD_EAS_2023Aug.txt.gz) has only hg19 chr/pos, so it cannot be matched to
AoU (rsIDs) in METAL. This script keeps every row and gives it an rsID where one can be found:

  1. Lift hg19 -> hg38 (`liftover` package, UCSC hg19ToHg38 chain).
  2. Pull dbSNP 156 records at the hg38 positions (bcftools, one job per chromosome).
  3. Match alleles in either order (complemented first when the liftover strand is "-").
     No exact match: compare after trimming shared bases (dbSNP writes repeat-run indels with
     the whole run, e.g. ATT/ATTT for A/AT).
     Several rsIDs for the same hg38 REF/ALT: --dup-rule last (default) keeps the last one in
     the VCF; --dup-rule lowest keeps the oldest rsID (the one PAU2, HapMap3 and 1000G use).
  4. Fallback when dbSNP has no match, SNVs only: an rsID from another PAU2 file at the same
     hg19 position with the same alleles (AUD EUR/AFR, PAU cross-ancestry/EUR/SAS). PAU2 indel
     rsIDs are not used: they often point to a different nearby indel.
  5. Rows with no rsID keep a PAU2-style ID (chrN:pos, hg19). An rsID given to two rows is
     kept on the first one only, so METAL never sees a duplicate marker.

Outputs (PREFIX = --out without .txt.gz):
  PREFIX.txt.gz       SNP_ID Chrosome Position Allele1 Allele2 EA EAF SampleSize Effect SE PValue Direction
                      (same columns as AUD_AFR_Aug2023 / AUD_EUR_Aug2023; Allele1 = EA = PAU2 "risk")
  PREFIX.map.tsv.gz   per row: SNP_ID, hg19 and hg38 position, strand, source, note, other_rsids
                      (other dbSNP rsIDs with the same alleles, to switch --dup-rule later)
  PREFIX.log          counts for the methods

Needs: python `liftover` package, bcftools on PATH.

Example:
  python analysis/01_meta_analysis/add_rsids_pau2_eas.py \\
      --eas results/external/PAU2/full/AUD_EAS_2023Aug.txt.gz \\
      --dbsnp resources/dbsnp156/hg38/GRCh38.dbSNP156_split.vcf.gz \\
      --chain resources/liftover_chains/hg19ToHg38.over.chain.gz \\
      --pau2-dir results/external/PAU2/full \\
      --workdir /tmp/eas_rsid \\
      --out results/external/PAU2/full/AUD_EAS_2023Aug_rsids.txt.gz
"""
import argparse
import gzip
import os
import re
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from liftover import ChainFile

# PAU2 files used for the fallback rsIDs, in order of priority (all hg19, SNP_ID first)
PAU2_FALLBACK = [
    "AUD_EUR_Aug2023.txt.gz",
    "AUD_AFR_Aug2023.txt.gz",
    "PAU_trans_ancestry_Aug2023.txt.gz",
    "PAU_EUR_Aug2023.txt.gz",
    "PAU_SAS_Aug2023.txt.gz",
]
CHROMS = [str(c) for c in range(1, 23)] + ["X"]
COMP = str.maketrans("ACGT", "TGCA")
PAU2_INDEL_ID = re.compile(r"^(?:chr)?\w+:\d+_([ACGT]+)_([ACGT]+)$")  # e.g. 1:795177_CCT_C (REF_ALT)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--eas", required=True, help="PAU2 AUD_EAS_2023Aug.txt.gz")
    p.add_argument("--dbsnp", required=True, help="GRCh38.dbSNP156_split.vcf.gz (tabix indexed, contigs 1..22, X)")
    p.add_argument("--chain", required=True, help="hg19ToHg38.over.chain.gz")
    p.add_argument("--pau2-dir", default=None, help="folder with the other PAU2 files (fallback rsIDs)")
    p.add_argument("--workdir", required=True, help="scratch folder (targets and dbSNP hits are kept and reused)")
    p.add_argument("--out", required=True, help="output .txt.gz")
    p.add_argument("--threads", type=int, default=8, help="parallel bcftools jobs (default 8)")
    p.add_argument("--dup-rule", choices=["last", "lowest"], default="last",
                   help="several rsIDs for one REF/ALT: 'last' in the VCF (as the AoU files) or 'lowest' number")
    return p.parse_args()


def rc(allele):
    return allele.translate(COMP)[::-1]


def same_alleles(ref, alt, a1, a2):
    return (ref == a1 and alt == a2) or (ref == a2 and alt == a1)


def trim(pos, x, y):
    """Minimal representation: drop shared trailing, then shared leading bases (keeps 1 base)."""
    while len(x) > 1 and len(y) > 1 and x[-1] == y[-1]:
        x, y = x[:-1], y[:-1]
    while len(x) > 1 and len(y) > 1 and x[0] == y[0]:
        x, y, pos = x[1:], y[1:], pos + 1
    return pos, x, y


def match_alleles(cands, pos38, b1, b2):
    """{(REF, ALT): [rsIDs in VCF order]} for dbSNP records with the EAS alleles.

    Exact REF/ALT first; if none, compare minimal (trimmed) representations.
    Returns (matches, 'exact' | 'trimmed' | None).
    """
    exact = defaultdict(list)
    for rs, ref, alt in cands:
        if same_alleles(ref, alt, b1, b2) and rs not in exact[(ref, alt)]:
            exact[(ref, alt)].append(rs)
    if exact:
        return exact, "exact"
    p, t1, t2 = trim(pos38, b1, b2)
    trimmed = defaultdict(list)
    for rs, ref, alt in cands:
        q, r, s = trim(pos38, ref, alt)
        if q == p and same_alleles(r, s, t1, t2) and rs not in trimmed[(r, s)]:
            trimmed[(r, s)].append(rs)
    return (trimmed, "trimmed") if trimmed else ({}, None)


def read_eas(path):
    """Return the header and per-row lists of the EAS file."""
    rows = []
    with gzip.open(path, "rt") as f:
        header = next(f).rstrip("\n").split("\t")
        for line in f:
            rows.append(line.rstrip("\n").split("\t"))
    return header, rows


def lift(rows, chain):
    """hg19 -> hg38 for every row: list of (chr38, pos38, strand) or None."""
    conv = ChainFile(chain, one_based=True)
    lifted = []
    for r in rows:
        hits = conv[r[0]][int(r[1])]
        if hits:
            c, p, s = hits[0]
            lifted.append((c.removeprefix("chr"), p, s))
        else:
            lifted.append(None)
    return lifted


def query_dbsnp(lifted, dbsnp, workdir, threads):
    """bcftools query at the lifted positions, one job per chromosome. Reuses existing hit files."""
    os.makedirs(f"{workdir}/targets", exist_ok=True)
    os.makedirs(f"{workdir}/hits", exist_ok=True)
    pos_by_chr = defaultdict(set)
    for x in lifted:
        if x and x[0] in CHROMS:
            pos_by_chr[x[0]].add(x[1])

    def run(c):
        hits = f"{workdir}/hits/{c}.tsv"
        if os.path.exists(hits) and os.path.getsize(hits) > 0:
            return c, "reused"
        tgt = f"{workdir}/targets/{c}.tsv"
        with open(tgt, "w") as t:
            t.writelines(f"{c}\t{p}\n" for p in sorted(pos_by_chr[c]))
        with open(hits + ".part", "w") as out:
            subprocess.run(["bcftools", "query", "-r", c, "-T", tgt,
                            "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT\n", dbsnp], stdout=out, check=True)
        os.replace(hits + ".part", hits)
        return c, "queried"

    with ThreadPoolExecutor(threads) as ex:
        for c, how in ex.map(run, sorted(pos_by_chr, key=lambda c: (len(c), c))):
            print(f"  dbSNP chr{c}: {how}", flush=True)
    return sorted(pos_by_chr)


def load_hits(workdir, chrom):
    """{pos38: [(rsid, ref, alt), ...]} in VCF order for one chromosome."""
    hits = defaultdict(list)
    path = f"{workdir}/hits/{chrom}.tsv"
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                _, pos, rsid, ref, alt = line.rstrip("\n").split("\t")
                hits[int(pos)].append((rsid, ref, alt))
    return hits


def load_pau2(pau2_dir, keys):
    """Other PAU2 files at the EAS hg19 positions: {chr:pos: [(SNP_ID, Allele1, Allele2), ...]}."""
    found = defaultdict(list)
    if not pau2_dir:
        return found
    for name in PAU2_FALLBACK:
        path = os.path.join(pau2_dir, name)
        if not os.path.exists(path):
            print(f"  PAU2 fallback: {name} not found, skipped")
            continue
        n = 0
        with gzip.open(path, "rt") as f:
            next(f)
            for line in f:
                snp, c, p, a1, a2 = line.split("\t", 5)[:5]
                k = f"{c}:{p}"
                if k in keys:
                    found[k].append((snp, a1, a2))
                    n += 1
        print(f"  PAU2 fallback: {name}: {n:,} rows at EAS positions")
    return found


def pau2_lookup(pau2_rows, a1, a2):
    """First PAU2 rsID with the same alleles, and the REF of a PAU2 indel ID (REF_ALT) if any."""
    rsid = ref_hint = None
    for snp, b1, b2 in pau2_rows:
        if not same_alleles(b1, b2, a1, a2):
            continue
        if rsid is None and snp.startswith("rs"):
            rsid = snp
        m = PAU2_INDEL_ID.match(snp)
        if ref_hint is None and m:
            ref_hint = m.group(1)
    return rsid, ref_hint


def main():
    a = parse_args()
    log = []

    def say(msg):
        print(msg, flush=True)
        log.append(msg)

    print("Reading EAS ...", flush=True)
    header, rows = read_eas(a.eas)
    expected = ["chr", "pos", "risk", "other", "freq", "N", "Zscore", "beta", "se", "Pvalue", "direction"]
    if header != expected:
        raise SystemExit(f"unexpected EAS header: {header}")
    n = len(rows)

    print("Lifting hg19 -> hg38 ...", flush=True)
    lifted = lift(rows, a.chain)

    print("Querying dbSNP ...", flush=True)
    query_dbsnp(lifted, a.dbsnp, a.workdir, a.threads)

    print("Reading other PAU2 files ...", flush=True)
    pau2 = load_pau2(a.pau2_dir, {f"{r[0]}:{r[1]}" for r in rows})

    # Rows grouped by hg38 chromosome, so only one chromosome of dbSNP hits is in memory
    by_chr = defaultdict(list)
    for i, x in enumerate(lifted):
        if x:
            by_chr[x[0]].append(i)

    def choose(ids):
        return ids[-1] if a.dup_rule == "last" else min(ids, key=lambda s: int(s[2:]) if s[2:].isdigit() else 10**12)

    rsid = [None] * n
    source = ["none"] * n
    note = [""] * n
    others = [""] * n
    cnt = Counter()

    def add_note(i, s):
        note[i] = f"{note[i]};{s}" if note[i] else s

    for c in sorted(by_chr, key=lambda c: (len(c), c)):
        hits = load_hits(a.workdir, c) if c in CHROMS else {}
        for i in by_chr[c]:
            r = rows[i]
            a1, a2 = r[2], r[3]
            _, pos38, strand = lifted[i]
            b1, b2 = (rc(a1), rc(a2)) if strand == "-" else (a1, a2)
            cands = hits.get(pos38, [])
            if not cands:
                cnt["no dbSNP record at hg38 position"] += 1
                add_note(i, "no_dbsnp_record")
                continue
            orient, how = match_alleles(cands, pos38, b1, b2)
            if not orient:
                cnt["dbSNP record, alleles differ (also after trimming)"] += 1
                add_note(i, "alleles_differ")
                continue
            if how == "trimmed":
                cnt["matched after trimming shared bases (repeat-run indels)"] += 1
                add_note(i, "trimmed_match")
            picks = {k: choose(v) for k, v in orient.items()}
            if len(set(picks.values())) == 1:
                ra = next(iter(picks))
            else:
                # Insertion and deletion with the same alleles (e.g. C/CT) and different rsIDs:
                # use the REF from a PAU2 indel ID (REF_ALT) if there is one, else the PAU2 rsID
                # if it is a candidate, else the last dbSNP record.
                pau2_rs, ref_hint = pau2_lookup(pau2.get(f"{r[0]}:{r[1]}", []), a1, a2)
                if ref_hint:
                    ref_hint = rc(ref_hint) if strand == "-" else ref_hint
                    if how == "trimmed":
                        ref_hint = trim(pos38, ref_hint, b2 if ref_hint == b1 else b1)[1]
                pick = [k for k in picks if ref_hint and k[0] == ref_hint]
                pick = pick or [k for k in picks if picks[k] == pau2_rs] or [list(picks)[-1]]
                ra = pick[0]
                cnt["insertion vs deletion, different rsIDs (resolved, see map)"] += 1
                add_note(i, "indel_orientation_ambiguous")
            rs = picks[ra]
            alts = [x for v in orient.values() for x in v if x != rs]
            if len(orient[ra]) > 1:
                cnt[f"several rsIDs for the same REF/ALT ({a.dup_rule} kept)"] += 1
                add_note(i, f"multi_rsid_{a.dup_rule}_kept")
            others[i] = ",".join(dict.fromkeys(alts))
            rsid[i] = rs
            source[i] = "dbsnp156_minus_strand" if strand == "-" else "dbsnp156"
        del hits

    for i, x in enumerate(lifted):
        if x is None:
            note[i] = "liftover_failed"

    # Fallback (SNVs only) and validation with the other PAU2 files (hg19, same alleles)
    check = Counter()
    disagree_examples = []
    for i, r in enumerate(rows):
        pau2_rows = pau2.get(f"{r[0]}:{r[1]}")
        if not pau2_rows:
            continue
        pau2_rs, _ = pau2_lookup(pau2_rows, r[2], r[3])
        if not pau2_rs:
            continue
        kind = "SNV" if len(r[2]) == 1 and len(r[3]) == 1 else "indel"
        if rsid[i] is None:
            if kind == "SNV":
                rsid[i] = pau2_rs
                source[i] = "pau2_other_file"
        elif rsid[i] == pau2_rs:
            check[f"{kind} agree"] += 1
        elif pau2_rs in others[i].split(","):
            check[f"{kind} differ, PAU2 rsID is another dbSNP rsID for the same variant"] += 1
        else:
            check[f"{kind} differ, PAU2 rsID not at this position/alleles in dbSNP 156"] += 1
            if len(disagree_examples) < 6:
                disagree_examples.append(f"{r[0]}:{r[1]} {r[2]}/{r[3]} dbSNP156={rsid[i]} PAU2={pau2_rs}")

    # One row per rsID: later duplicates fall back to chrN:pos
    used = set()
    ids = []
    for i, r in enumerate(rows):
        rs = rsid[i]
        if rs and rs in used:
            add_note(i, f"dup_rsid_{rs}")
            source[i] = "none"
            rs = None
        if rs:
            used.add(rs)
        ids.append(rs or f"chr{r[0]}:{r[1]}")

    # Write outputs
    prefix = a.out[:-7] if a.out.endswith(".txt.gz") else a.out
    with gzip.open(a.out, "wt") as out, gzip.open(f"{prefix}.map.tsv.gz", "wt") as mp:
        out.write("\t".join(["SNP_ID", "Chrosome", "Position", "Allele1", "Allele2", "EA", "EAF",
                             "SampleSize", "Effect", "SE", "PValue", "Direction"]) + "\n")
        mp.write("\t".join(["SNP_ID", "chr", "pos_hg19", "chr_hg38", "pos_hg38", "strand", "source", "note",
                            "other_rsids"]) + "\n")
        for i, r in enumerate(rows):
            # chr pos risk other freq N Zscore beta se Pvalue direction
            out.write("\t".join([ids[i], r[0], r[1], r[2], r[3], r[2], r[4], r[5], r[7], r[8], r[9], r[10]]) + "\n")
            c38, p38, s = lifted[i] if lifted[i] else ("NA", "NA", "NA")
            mp.write(f"{ids[i]}\t{r[0]}\t{r[1]}\t{c38}\t{p38}\t{s}\t{source[i]}\t{note[i] or '.'}\t{others[i] or '.'}\n")

    src = Counter(source)
    gws = [i for i, r in enumerate(rows) if float(r[9]) < 5e-8]
    gws_missing = [i for i in gws if not ids[i].startswith("rs")]

    say(f"Input: {a.eas}")
    say(f"EAS rows in = rows out: {n:,}")
    say(f"Liftover hg19 -> hg38: {n - sum(x is None for x in lifted):,} lifted, "
        f"{sum(x is None for x in lifted):,} failed, "
        f"{sum(1 for i, x in enumerate(lifted) if x and x[0] != rows[i][0]):,} to another chromosome/contig, "
        f"{sum(1 for x in lifted if x and x[2] == '-'):,} minus strand")
    say(f"rsID from dbSNP 156: {src['dbsnp156'] + src['dbsnp156_minus_strand']:,} "
        f"(minus strand, alleles complemented: {src['dbsnp156_minus_strand']:,})")
    say(f"rsID from another PAU2 file (no dbSNP match, SNVs only): {src['pau2_other_file']:,}")
    say(f"rsID total: {n - src['none']:,} ({100 * (n - src['none']) / n:.2f}%)   no rsID (chrN:pos ID): {src['none']:,}")
    no_rs = Counter("SNV" if len(r[2]) == 1 and len(r[3]) == 1 else "indel" for i, r in enumerate(rows) if source[i] == "none")
    say(f"  no rsID: SNVs {no_rs['SNV']:,}, indels {no_rs['indel']:,}")
    say(f"Duplicate rsIDs rule (--dup-rule): {a.dup_rule}")
    for k, v in cnt.most_common():
        say(f"  {k}: {v:,}")
    say(f"  rsID already used by an earlier row (chrN:pos kept): {sum('dup_rsid' in x for x in note):,}")
    say("Check vs other PAU2 files (same hg19 position and alleles):")
    for k, v in sorted(check.items()):
        say(f"  {k}: {v:,}")
    for e in disagree_examples:
        say(f"  e.g. {e}")
    say(f"GWS rows (P < 5e-8): {len(gws)}, with rsID: {len(gws) - len(gws_missing)}")
    for i in gws_missing:
        r = rows[i]
        say(f"  GWS without rsID: {ids[i]} {r[2]}/{r[3]} P={r[9]} note={note[i] or '.'}")
    say(f"Output: {a.out}")
    with open(f"{prefix}.log", "w") as f:
        f.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
