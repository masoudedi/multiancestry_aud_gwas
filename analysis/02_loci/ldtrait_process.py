#!/usr/bin/env python3
"""
Parse the raw LDtrait responses (ldtrait_query.py), keep r2 > 0.2, classify every GWAS trait into the AUD tiers, and add
study information from the GWAS Catalog. Nothing is collapsed: one output row = one LDtrait row (lead x LD population x
GWAS Catalog association), so a lead associated with the same trait in two studies (or twice in one study) keeps every
row.

Inputs
  --raw       raw_api/ (requests.tsv + raw/<POP>/<batch>.txt)            [never modified]
  --leads     lead_snps.tsv (ldtrait_leads.py)
  --tiers     aud_phenotype_tiers_subcategories.tsv (the user's table)   [never modified]
  --catalog   GWAS Catalog full associations (resources/gwas_catalog, release 2026-10-22)
LDtrait columns: Query, GWAS Trait, PMID, RS Number, Position (GRCh38), Alleles, R2, D', Risk Allele, Effect Size (95% CI),
  Beta or OR, P-value. The three columns before P-value are offset from their labels (checked against the GWAS Catalog,
  e.g. PMID 38763176 rs1560117: RISK ALLELE FREQUENCY 0.5183, OR 1.06, CI [1.04-1.08] appear as "Risk Allele" 0.5183,
  "Effect Size" 1.06, "Beta or OR" 1.04-1.08): they are the risk-allele frequency, the OR or beta, and the 95 % CI without
  its unit or direction. They are kept verbatim (ldtrait_*) and also given these names; the risk allele itself and the CI
  text with its direction (increase / decrease) come from the GWAS Catalog row.
Tiers (tier_dictionary.tsv lists every term and pattern with its source):
  The user's terms (word-boundary, case-insensitive; spelling variants such as behaviour/behavior and plurals added) and
  the additions documented in TIER_ADDITIONS below. Primary tier = the lowest tier number matched (T1 > T2 > T3 > T4, as
  the table's notes say: alcohol-specific traits take precedence); all matches are listed. Unmatched traits are
  "Unclassified" and stay in the all-associations table.
  Gene x alcohol / smoking studies: a trait such as "Systolic blood pressure x alcohol consumption interaction" measures
  blood pressure, not alcohol use. The modifier part is removed before classification ("outcome_trait") and the row is
  flagged (context_flag); traits stratified by drinking status ("... in current drinkers") likewise.
  "non-alcoholic" is removed before matching, so NAFLD is not an alcohol trait.
GWAS Catalog join: on PMID + rsID + trait text (+ P-value when several rows match); match level recorded. Study fields:
  first author, publication date, journal, title, accession, mapped trait (EFO), initial and replication sample.

Outputs (--out):
  ldtrait_parsed_all.tsv.gz         every parsed row of every response (r2 as returned, >= 0.1), verbatim columns + source
  ldtrait_r2gt0.2_tiered.tsv.gz     r2 > 0.2, T1-T4 rows only (the tier-classified association table, with lead, LD
                                    and study information; unclassified traits excluded); also written
                                    uncompressed (ldtrait_r2gt0.2_tiered.tsv) for manual review
  ldtrait_tier_summary_by_lead.tsv  per lead x LD population x tier: rows, distinct traits, distinct studies, traits
  ldtrait_query_status.tsv          per query (rsID x population): outcome, rows returned, rows with r2 > 0.2, warnings
  tier_dictionary.tsv               every term/pattern used, by tier and subcategory, with source and rationale
  ldtrait_process.log
Usage (repo root): python analysis/02_loci/ldtrait_process.py --raw results/ldtrait/raw_api \\
   --leads results/ldtrait/lead_snps.tsv --tiers aud_phenotype_tiers_subcategories.tsv \\
   --out results/ldtrait
"""
import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

R2_MIN = 0.2
LDT_COLS = ["Query", "GWAS Trait", "PMID", "RS Number", "Position (GRCh38)", "Alleles", "R2", "D'", "Risk Allele",
            "Effect Size (95% CI)", "Beta or OR", "P-value"]

# Spelling / wording variants of the user's terms (same concept, no new trait): pattern -> (tier, subcategory)
VARIANTS = [
    ("T1", "Alcohol use disorder and diagnosis", [r"alcohol use disorders?", r"alcohol dependen\w*", r"alcohol addiction"]),
    ("T1", "Alcohol abuse and harmful use", [r"problem(atic)? alcohol use", r"problem drinking", r"alcohol[- ]related disorders?",
                                             r"harmful (use of )?alcohol", r"hazardous alcohol"]),
    ("T1", "Alcohol screening and symptom measures", [r"\bAUDIT[- ]?[CP]\b", r"alcohol use disorders? identification test",
                                                      r"alcohol (use )?problems? scores?"]),
    ("T1", "Alcohol withdrawal and tolerance", [r"alcohol withdrawal", r"delirium tremens"]),
    ("T1", "Alcohol-related consequences and harm", [r"alcoholic (liver|cirrhosis|hepatitis|pancreatitis|chronic pancreatitis)\w*",
                                                     r"alcohol[- ](related|associated|induced) (liver|cirrhosis|hepat|pancrea|harm|problem|consequence)\w*",
                                                     r"alcoholic chronic pancreatitis"]),
    ("T1", "Heavy and binge drinking", [r"binge drink\w*", r"heavy drink\w*", r"six or more units", r"heavy alcohol",
                                        r"maximum (habitual )?(alcohol|drinks|number of drinks)", r"max(imum)?[- ]drinks",
                                        r"excessive alcohol"]),
    ("T1", "Drinking frequency and patterns", [r"alcohol (intake |drinking |use )?frequency", r"frequency of (alcohol|drinking)",
                                               r"drink(er|ing) status", r"(current|former|ever|never|non-?)[- ]?drinkers?",
                                               r"alcohol drinkers?", r"alcohol (use|drinking) initiation", r"age at first (alcohol|drink)",
                                               r"(do you |ever )?drink alcohol"]),
    ("T1", "Alcohol consumption and quantity", [r"alcohol (consumption|intake|use|drinking)", r"drinks per (week|day)",
                                                r"alcoholic drinks", r"(red |white |fortified )?wine intake", r"beer( plus cider)? intake",
                                                r"spirits intake", r"amount of alcohol", r"units of alcohol", r"\bethanol\b",
                                                r"alcoholic beverages?( consumption| intake)?"]),
    ("T2", "Tobacco and nicotine disorders", [r"nicotine dependen\w*", r"tobacco dependen\w*", r"fagerstr\w*", r"\bFTND\b",
                                              r"time to first cigarette"]),
    ("T2", "Smoking and tobacco behaviors", [r"smoking (initiation|status|cessation|behaviou?r|heaviness)", r"ever smok\w*",
                                             r"(current|former|past|never) smok\w*", r"cigarettes? (smoked )?per day",
                                             r"pack[- ]years?", r"age (at|of) (smoking )?(initiation|onset of smoking|started smoking)",
                                             r"lifetime smoking", r"cigarette"]),
    ("T2", "Cannabis-related disorders and use", [r"cannabis", r"marijuana"]),
    ("T2", "Opioid-related disorders and use", [r"opioid (use|dependence|addiction|abuse|misuse)", r"heroin", r"opiate (use|dependence|addiction)",
                                                r"(prescription |non-?medical )?opioid use"]),
    ("T2", "Behavioral addictions", [r"internet (gaming|addiction)", r"gaming disorder", r"gambling"]),
    ("T2", "Stimulant-related disorders and use", [r"methamphetamine", r"amphetamine", r"stimulant (use|dependence|misuse)"]),
    ("T2", "General substance use disorder", [r"substance use disorders?", r"drug use disorders?", r"(general |common )?addiction risk",
                                              r"\b(substance|drug|general|common|polysubstance) addiction\b", r"substance addiction"]),
    ("T2", "Substance abuse and misuse", [r"substance (ab)?use\b", r"drug (ab)?use\b"]),
    ("T3", "Externalizing spectrum", [r"externali[sz]ing"]),
    ("T3", "Impulsivity and impulse control", [r"impulsiv\w*", r"(negative|positive) urgency", r"lack of (premeditation|perseverance)"]),
    ("T3", "Risk-taking and risk tolerance", [r"risk[- ]?taking", r"risk tolerance", r"risky behaviou?r"]),
    ("T3", "Antisocial behavior and personality", [r"antisocial"]),
    ("T3", "Conduct and disruptive disorders", [r"conduct disorder", r"oppositional defiant", r"disruptive behaviou?r"]),
    ("T3", "ADHD and related traits", [r"attention[- ]deficit", r"\bADHD\b", r"hyperactivity"]),
    ("T3", "Aggression and rule-breaking", [r"aggressi\w*", r"rule[- ]breaking", r"disinhibition", r"delinquen\w*"]),
    ("T4", "Mood disorders", [r"depressi\w*", r"depressed", r"bipolar", r"mood disorders?", r"dysthymi\w*", r"antidepressant\w*"]),
    ("T4", "Anxiety and stress-related disorders", [r"anxiety", r"post[- ]?traumatic stress", r"\bPTSD\b", r"panic disorder",
                                                    r"stress[- ]related"]),
    ("T4", "Psychotic and other psychiatric disorders", [r"schizophreni\w*", r"psychos[ie]s", r"psychotic", r"personality disorders?",
                                                         r"psychiatric", r"autis\w*", r"anorexia nervosa", r"obsessive[- ]compulsive",
                                                         r"tourette", r"eating disorders?"]),
    ("T4", "Personality traits", [r"neuroticism", r"neurocit\w*", r"extraversion", r"conscientiousness", r"agreeableness", r"openness to experience",
                                  r"personality"]),
    ("T4", "Cognitive and executive traits", [r"cognitive (performance|ability|function)", r"executive function\w*",
                                              r"cognitive control", r"intelligence", r"reaction time", r"math(ematical)? ability",
                                              r"(verbal|working|prospective|episodic) memory", r"general cognitive", r"\bcogniti\w*",
                                              r"^(?!.*\bcells?\b).*\bmemory\b", r"processing speed"]),
    ("T4", "Sleep and circadian traits", [r"insomnia", r"sleep duration", r"chronotype", r"sleep disturbance", r"morningness",
                                          r"morning person", r"daytime (napping|sleepiness|dozing)", r"sleeplessness"]),
    ("T4", "Social and environmental traits", [r"socio-?economic", r"social and economic", r"deprivation", r"household income",
                                               r"\bincome\b", r"adverse childhood", r"childhood (maltreatment|trauma|abuse)",
                                               r"trauma exposure", r"social (support|isolation)"]),
    ("T4", "Educational and occupational traits", [r"educational attainment", r"years of (schooling|education)",
                                                   r"college (completion|degree)", r"qualifications", r"employment",
                                                   r"\beducation\b"]),
    ("T4", "General health and comorbidity", [r"self[- ]rated health", r"overall health", r"general health"]),
]

# New subcategories and new terms, with the rationale (documented in tier_dictionary.tsv and the report)
TIER_ADDITIONS = [
    ("T1", "Alcohol metabolism and response (added)",
     [r"(alcohol|ethanol|drink)\w*.{0,30}flush\w*", r"flush\w*.{0,30}(alcohol|ethanol|drink)", r"alcohol sensitivity",
      r"(subjective )?response to alcohol", r"alcohol metabolism", r"blood alcohol", r"acetaldehyde"],
     "Alcohol-specific physiological phenotypes. AUD's strongest loci (ADH1B, ALDH2) act through ethanol metabolism; flushing "
     "and alcohol sensitivity are the direct phenotypic expression of these variants and are alcohol-specific (T1 rule)."),
    ("T1", "Other alcohol-related trait (added; manual review)",
     [r"alcohol", r"\bdrinkers?\b"],
     "Catch-all so that no trait naming alcohol as the phenotype is left unclassified; each row needs manual review."),
    ("T2", "Other tobacco or substance-use trait (added; manual review)",
     [r"\bsmok(ing|ers?|ed)\b(?!\s+(fish|salmon|meat|food|cheese|ham))", r"tobacco", r"nicotin\w*", r"vap(e|ing)\b",
      r"e-cigarette", r"cotinine"],
     "Catch-all for tobacco/nicotine traits not covered by the listed terms (e.g. cotinine, vaping); manual review."),
    ("T3", "Risk-taking and risk tolerance",
     [r"number of sexual partners", r"age at first sex\w*", r"automobile speeding", r"speeding propensity"],
     "Added terms. Number of sexual partners, age at first sexual intercourse and automobile speeding are indicators of the "
     "risky-behaviour / externalizing factor (Karlsson Linner et al. 2019 Nat Genet 51:245; 2021 Nat Neurosci 24:1367)."),
    ("T3", "Sensation and novelty seeking",
     [r"adventurous\w*"],
     "Added term. Adventurousness is a sensation-seeking item used with risk tolerance (Karlsson Linner et al. 2019)."),
    ("T4", "Personality traits",
     [r"\bworr(y|ier|ying)\b", r"mood swings", r"mood instability", r"irritabilit\w*", r"loneliness", r"miserableness", r"nervous feelings", r"irritab\w*(?! bowel)", r"feeling (hurt|miserable|nervous|tense|guilty|lonely|fed[- ]up)",
      r"\btense\b", r"guilty feelings", r"sensitivity to environmental stress", r"(hurt|fed[- ]up) feelings", r"neurotic"],
     "Added terms: the 12 EPQ-R neuroticism items of UK Biobank (worry, mood swings, irritability, loneliness, miserableness, "
     "nervous feelings, tense, guilt, hurt and fed-up feelings, ...), reported as separate GWAS traits."),
    ("T4", "Mood disorders",
     [r"well[- ]?being", r"life satisfaction", r"happiness"],
     "Added terms. Subjective well-being, life satisfaction and the well-being spectrum are genetically close to the inverse "
     "of depressive symptoms and neuroticism (Baselmans et al. 2019 Nat Genet 51:445; Okbay et al. 2016 Nat Genet 48:624)."),
    ("T4", "Suicidality and self-harm (added)",
     [r"suicid\w*", r"self[- ]harm"],
     "AUD is one of the strongest risk factors for suicidal behaviour, and suicide attempt shares genetic liability with AUD "
     "(e.g. Docherty et al. 2023 Am J Psychiatry). Not covered by the existing T4 subcategories."),
    ("T4", "Alcohol-attributable medical conditions (added)",
     [r"(o)?esophag\w* (squamous )?(cell )?(cancer|carcinoma)", r"(o)?esophageal squamous", r"aerodigestive",
      r"head and neck (cancer|squamous)", r"oral (cavity )?(cancer|squamous)", r"oropharyn\w* (cancer|carcinoma)",
      r"laryn\w* (cancer|carcinoma)", r"pharyn\w* (cancer|carcinoma)", r"hepatocellular carcinoma", r"liver cancer",
      r"(liver )?cirrhosis", r"pancreatitis"],
     "Conditions for which alcohol is causal with a large attributable fraction (IARC Group 1 upper aerodigestive tract and "
     "liver cancers; liver cirrhosis; pancreatitis; WHO Global status report on alcohol and health). ADH1B/ALDH2 are "
     "established loci for upper aerodigestive cancers. Female breast and colorectal cancer were NOT added: the "
     "alcohol-attributable fraction is small and their many GWAS loci mostly reflect other biology."),
    ("T4", "Alcohol-related biomarkers (added)",
     [r"(?<!inactive )gamma[- ]glutamyl ?(transferase|transpeptidase)(?! \d)", r"\bGGT\b", r"carbohydrate[- ]deficient transferrin", r"AST\s*(to|/)\s*ALT ratio"],
     "Clinical markers of heavy drinking (GGT, carbohydrate-deficient transferrin, AST/ALT ratio). MCV and HDL cholesterol "
     "were NOT added: they are dominated by haematological and lipid loci unrelated to alcohol."),
    ("T4", "Brain structure and neuroimaging phenotypes (added)",
     [r"\bbrain\b(?![- ](derived|natriuretic))", r"cortical (thickness|surface|area|volume)", r"\bcortex\b", r"white matter", r"gr[ae]y matter",
      r"fractional anisotropy", r"mean diffusivity", r"(directional )?diffusion\b", r"hippocamp\w*", r"amygdal\w*",
      r"thalam\w*", r"putamen", r"caudate", r"accumbens", r"pallidum", r"cerebell\w*", r"intracranial volume",
      r"subcortical", r"nucleus volume", r"volume of [\w ]*nucleus", r"\bgyrus\b", r"sulc(al|us)",
      r"(frontal|parietal|temporal|occipital|cingulate|insula\w*|precuneus|entorhinal|fusiform)\w* (area|thickness|volume)"],
     "Imaging-derived brain phenotypes are intermediate neurobiological traits; alcohol intake and AUD liability are "
     "associated with brain structure (e.g. Evangelou et al. 2021 Mol Psychiatry; Topiwala et al. 2022 Nat Commun). Relevant "
     "to the neurobiology aims of the paper; exploratory (T4)."),
]
TIER_ORDER = {"T1": 1, "T2": 2, "T3": 3, "T4": 4}
# within T1, the more specific subcategory wins (e.g. "alcohol intake frequency" is frequency, not quantity;
# "Alcohol use disorder identification test" is a screening measure and "craving scale in alcohol dependence" a
# symptom measure, not a diagnosis)
T1_PRIORITY = ["Alcohol screening and symptom measures", "Alcohol withdrawal and tolerance", "Alcohol use disorder and diagnosis",
               "Alcohol abuse and harmful use", "Alcohol-related consequences and harm", "Heavy and binge drinking",
               "Alcohol metabolism and response (added)", "Drinking frequency and patterns", "Alcohol consumption and quantity"]
NOT_ALC_DRINK = r"(coffee|tea|water|milk|juice|soft|sugar|caffein|sweetened)"


def term_pattern(term):
    """User term -> regex: word boundaries, hyphen/space interchangeable, optional plural, behaviour/behavior."""
    t = re.escape(term.strip()).replace(r"\-", "[- ]?").replace(r"\ ", "[- ]")
    t = t.replace("behavior", "behaviou?r").replace("behavioral", "behaviou?ral")
    if term.isupper() and len(term) <= 6:   # acronyms (AUD, SUD, ADHD, PTSD, AUDIT): case-sensitive word match
        return r"(?-i:\b" + t + r"\b)"
    return r"\b" + t + r"s?\b"


def build_dictionary(tiers):
    rows = []
    for _, r in tiers.iterrows():
        rows.append(dict(tier=r.tier, subcategory=r.subcategory, term=r.phenotype_term, pattern=term_pattern(r.phenotype_term),
                         source="user table (aud_phenotype_tiers_subcategories.tsv)", rationale=r.classification_note))
    for tier, sub, pats in VARIANTS:
        for p in pats:
            rows.append(dict(tier=tier, subcategory=sub, term="", pattern=p, source="spelling/wording variant of a user term",
                             rationale="Matches GWAS Catalog wording of the same concept (no new trait)."))
    for tier, sub, pats, why in TIER_ADDITIONS:
        for p in pats:
            rows.append(dict(tier=tier, subcategory=sub, term="", pattern=p,
                             source="added subcategory" if "(added" in sub else "added term (existing subcategory)",
                             rationale=why))
    d = pd.DataFrame(rows)
    # matching priority within a tier: specific subcategories first, catch-alls last
    d["catch_all"] = d.subcategory.str.contains("manual review")
    return d


def split_context(trait):
    """Remove gene x alcohol / smoking modifiers and drinking/smoking strata; return outcome text and flag."""
    t, flags = trait, []
    for mod, lab in [(r"(alcohol|drink)", "alcohol"), (r"(smok|cigarette|tobacco)", "smoking")]:
        m = re.search(r"\s+x\s+(.*)$", t, flags=re.I)
        if m and re.search(mod, m.group(1), flags=re.I):
            t = t[:m.start()]
            flags.append(f"G x {lab} interaction")
        new = re.sub(r"\s*\([^()]*" + mod + r"[^()]*interaction[^()]*\)", "", t, flags=re.I)
        new = re.sub(r"\s*\([^()]*interaction[^()]*" + mod + r"[^()]*\)", "", new, flags=re.I)
        if new != t:
            flags.append(f"G x {lab} interaction")
            t = new
        who = (r"(current |ever |never |non-?|heavy |light |regular |alcohol )*drinkers" if lab == "alcohol" else
               r"(current |ever |never |non-?|former |heavy )*smokers")
        # a stratum is "in/among <group>" at the end (or before a final parenthesis), or "(<group>)" / "(<group> only)"
        new = re.sub(r"\s+(in|among)\s+" + who + r"(?=\s*(\(|$))", "", t, flags=re.I)
        new = re.sub(r"\s*\(\s*(in |among )?" + who + r"( only)?\s*\)$", "", new, flags=re.I)
        if lab == "alcohol":  # "... in high alcohol intake" (liver fibrosis indices in heavy drinkers)
            new = re.sub(r"\s+in (high|heavy|low|moderate|excessive) alcohol (intake|consumption|use)$", "", new, flags=re.I)
        if new != t and new.strip():
            flags.append(f"{lab}-stratified analysis")
            t = new
    # any other "X x <modifier> interaction" (sex, social support, dairy, a SNP ...): classified by X
    m = re.search(r"\s+x\s+(.*interaction.*)$", t, flags=re.I)
    if m:
        flags.append(f"G x other interaction ({m.group(1)[:40].strip()})")
        t = t[:m.start()]
    # covariate adjustment ("BMI (adjusted for smoking behaviour)") is not the phenotype
    m = re.search(r"\(?\badjusted for ([^)]*)\)?", t, flags=re.I)
    if m and re.search(r"(smok|alcohol|drink)", m.group(1), flags=re.I):
        flags.append("adjusted for " + ("smoking" if re.search("smok", m.group(1), flags=re.I) else "alcohol"))
        t = (t[:m.start()] + t[m.end():]).strip()
    return t.strip(), "; ".join(dict.fromkeys(flags))


def classify(trait, dic):
    outcome, flag = split_context(trait)
    # explicitly non-alcoholic traits ("non-alcoholic", "without mention of alcohol") get no alcohol category
    nonalc = bool(re.search(r"non-?alcohol|without (mention of )?alcohol|not alcohol[- ]related", outcome, flags=re.I))
    text = re.sub(r"non-?alcoholic|without (mention of )?alcohol|not alcohol[- ]related", "", outcome, flags=re.I)
    text = re.sub(r"\(\s*without [^)]*\)|\bwithout (a |an )?[\w -]+?(disorder|dependence|use)\b", "", text, flags=re.I)  # negations
    if re.search(NOT_ALC_DRINK, text, flags=re.I):  # "coffee drinker" etc. are not drinking traits
        text_alc = re.sub(r"\b\w*\s*drink(er|ing|s)?\b", "", text, flags=re.I)
    else:
        text_alc = text
    hits = []
    for _, r in dic.iterrows():
        if nonalc and r.subcategory.startswith("Alcohol-attributable"):
            continue
        src = text_alc if r.tier == "T1" else text
        if re.search(r.pattern, src, flags=re.I):
            pri = T1_PRIORITY.index(r.subcategory) if r.subcategory in T1_PRIORITY else 99
            hits.append((TIER_ORDER[r.tier], r.catch_all, pri, r.tier, r.subcategory, r.pattern))
    if not hits:
        return outcome, flag, "Unclassified", "", "", ""
    hits.sort(key=lambda h: (h[0], h[1], h[2]))  # stable: otherwise the dictionary order (user terms first)
    best = hits[0]
    subs = list(dict.fromkeys(f"{h[3]}: {h[4]}" for h in hits))
    return outcome, flag, best[3], best[4], best[5], " | ".join(subs)


def parse_raw(raw, say):
    req = pd.read_csv(f"{raw}/requests.tsv", sep="\t", dtype=str)
    ok = req[req.outcome.isin(["table", "no_entries", "all_invalid"])].drop_duplicates(["pop", "batch_id"], keep="last")
    rows, status = [], []
    for _, q in ok.iterrows():
        f = f"{raw}/raw/{q['pop']}/{q.batch_id}.txt"
        text = open(f).read()
        snps = q.snps.split(",")
        n_by, warn = {s: 0 for s in snps}, set()
        if q.outcome == "table":
            lines = text.splitlines()
            assert lines[0].split("\t") == LDT_COLS, f"unexpected header in {f}: {lines[0][:200]}"
            in_warn = False
            for i, ln in enumerate(lines[1:], start=2):
                if not ln.strip():
                    continue
                if ln.startswith("Warning"):
                    in_warn = True
                    continue
                if in_warn:
                    warn.update(re.findall(r"rs\d+", ln))
                    continue
                f12 = ln.split("\t")
                if len(f12) != 12:
                    say(f"  WARNING unparsed line {f}:{i}: {ln[:120]}")
                    continue
                rows.append(dict(zip(LDT_COLS, f12), ld_pop=q["pop"], batch_id=q.batch_id,
                                 raw_file=os.path.relpath(f, os.path.dirname(raw.rstrip("/"))), raw_line=i))
                if f12[0] not in n_by:
                    say(f"  WARNING query {f12[0]} not in batch {q.batch_id}")
                n_by[f12[0]] = n_by.get(f12[0], 0) + 1
        elif q.outcome == "all_invalid":
            warn.update(snps)
        for s in snps:
            status.append(dict(rsid=s, ld_pop=q["pop"], batch_id=q.batch_id, response=q.outcome, utc_time=q.utc_time,
                               rows_returned=n_by.get(s, 0), ldlink_warning="yes" if s in warn else "no"))
    return pd.DataFrame(rows), pd.DataFrame(status), req


def catalog_info(cat_file, pmids, say):
    use = ["PUBMEDID", "FIRST AUTHOR", "DATE", "JOURNAL", "STUDY", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE",
           "REPLICATION SAMPLE SIZE", "STRONGEST SNP-RISK ALLELE", "SNPS", "RISK ALLELE FREQUENCY", "P-VALUE",
           "P-VALUE (TEXT)", "OR or BETA", "95% CI (TEXT)", "MAPPED_TRAIT", "MAPPED_TRAIT_URI", "STUDY ACCESSION"]
    parts = []
    for ch in pd.read_csv(cat_file, sep="\t", usecols=use, dtype=str, chunksize=200_000, keep_default_na=False,
                          quoting=3, on_bad_lines="warn"):
        parts.append(ch[ch.PUBMEDID.isin(pmids)])
    c = pd.concat(parts, ignore_index=True)
    say(f"GWAS Catalog rows for the {len(pmids):,} PMIDs: {len(c):,} ({c.PUBMEDID.nunique():,} PMIDs found)")
    return c


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--leads", required=True)
    ap.add_argument("--tiers", required=True)
    ap.add_argument("--catalog", default=os.path.expanduser("resources/gwas_catalog/gwas-catalog-download-associations-alt-full.tsv"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    log = []
    say = lambda m: (print(m, flush=True), log.append(m))

    tiers = pd.read_csv(a.tiers, sep="\t", dtype=str)
    say(f"Tier table: {len(tiers)} terms, {tiers.subcategory.nunique()} subcategories ({a.tiers}; not modified)")
    dic = build_dictionary(tiers)
    dic.drop(columns="catch_all").to_csv(f"{a.out}/tier_dictionary.tsv", sep="\t", index=False)
    say(f"Tier dictionary: {len(dic)} patterns ({dic.source.value_counts().to_dict()})")

    raw, status, req = parse_raw(a.raw, say)
    say(f"Requests: {len(req)} rows ({req.outcome.value_counts().to_dict()}); parsed LDtrait rows: {len(raw):,}")
    raw.to_csv(f"{a.out}/ldtrait_parsed_all.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6})

    leads = pd.read_csv(a.leads, sep="\t", dtype={"CHR_hg38": str})
    agg = leads.groupby("rsid").agg(
        lead_phenotypes=("phenotype", lambda s: ",".join(sorted(set(s)))),
        lead_runs=("run", lambda s: ",".join(dict.fromkeys(s))),
        lead_roles=("role", lambda s: ",".join(sorted(set(s)))),
        lead_CHR_hg38=("CHR_hg38", "first"), lead_POS_hg38=("POS_hg38", "first"),
        lead_EA=("EA", "first"), lead_OA=("OA", "first"), lead_min_P=("P", "min"),
        lead_nearest_gene=("nearest_gene", "first"),
        lead_status_vs_pau2=("status_vs_pau2", lambda s: ",".join(sorted(set(map(str, s)))))).reset_index()
    matched = leads.assign(pop=leads.ld_pops.str.split(",")).explode("pop")
    matched = matched[matched["pop"] != "ALL"].groupby(["rsid", "pop"]).run.apply(lambda s: ",".join(dict.fromkeys(s))).to_dict()

    # status per query
    want = leads.assign(ld_pop=leads.ld_pops.str.split(",")).explode("ld_pop")[["rsid", "ld_pop"]].drop_duplicates()
    st = want.merge(status, on=["rsid", "ld_pop"], how="left")
    st["response"] = st["response"].fillna("NOT QUERIED")
    d = raw.copy()
    d["R2"] = pd.to_numeric(d["R2"], errors="coerce")
    keep = d[d["R2"] > R2_MIN].copy()
    n2 = keep.groupby(["Query", "ld_pop"]).size().rename("rows_r2_gt_0.2").reset_index().rename(columns={"Query": "rsid"})
    st = st.merge(n2, on=["rsid", "ld_pop"], how="left").fillna({"rows_r2_gt_0.2": 0})
    st.to_csv(f"{a.out}/ldtrait_query_status.tsv", sep="\t", index=False)
    say(f"Queries: {len(st)}; responses {st.response.value_counts().to_dict()}; with >= 1 row r2 > {R2_MIN}: "
        f"{int((st['rows_r2_gt_0.2'] > 0).sum())}; LDlink warnings: {int((st.ldlink_warning == 'yes').sum())}")
    say(f"Rows r2 > {R2_MIN}: {len(keep):,} of {len(d):,} returned (threshold sent to LDtrait 0.1)")

    # classification (once per distinct trait)
    traits = keep["GWAS Trait"].drop_duplicates()
    cl = pd.DataFrame([dict(zip(["GWAS Trait", "outcome_trait", "context_flag", "tier", "subcategory", "matched_pattern",
                                 "all_tier_matches"], (t,) + classify(t, dic))) for t in traits])
    keep = keep.merge(cl, on="GWAS Trait", how="left")
    keep["multi_trait_flag"] = keep["GWAS Trait"].str.contains(r"\bor\b|pleiotrop|multivariate|MTAG|\band\b", case=False, regex=True)
    keep["manual_review"] = np.where(keep.subcategory.str.contains("manual review") | (keep.context_flag != "") |
                                     (keep.multi_trait_flag & (keep.tier != "Unclassified")), "yes", "")

    # GWAS Catalog
    cat = catalog_info(a.catalog, set(keep.PMID), say)
    cat["SNPS_l"] = cat.SNPS.str.split(r"\s*[;,x]\s*")
    cx = cat.explode("SNPS_l")
    cx["key"] = cx.PUBMEDID + "|" + cx.SNPS_l.str.strip() + "|" + cx["DISEASE/TRAIT"].str.strip().str.lower()
    keep["key"] = keep.PMID + "|" + keep["RS Number"] + "|" + keep["GWAS Trait"].str.strip().str.lower()
    study = cat.drop_duplicates("PUBMEDID").set_index("PUBMEDID")
    grp = cx.groupby("key")
    info = []
    for k, p in zip(keep.key, keep["P-value"]):
        if k in grp.groups:
            m = cx.loc[grp.groups[k]]
            pv = pd.to_numeric(m["P-VALUE"], errors="coerce")
            try:
                pq = float(p)
                sel = m[np.isclose(pv, pq, rtol=0.05, atol=0)]
            except ValueError:
                sel = m.iloc[0:0]
            level = "PMID+rsID+trait+P" if len(sel) else "PMID+rsID+trait"
            sel = sel if len(sel) else m
            info.append(dict(catalog_match=level + (f" ({len(sel)} rows)" if len(sel) > 1 else ""),
                             risk_allele_catalog=";".join(dict.fromkeys(sel["STRONGEST SNP-RISK ALLELE"])),
                             effect_catalog=";".join(dict.fromkeys(sel["OR or BETA"])),
                             ci_text_catalog=";".join(dict.fromkeys(sel["95% CI (TEXT)"])),
                             p_text_catalog=";".join(x for x in dict.fromkeys(sel["P-VALUE (TEXT)"]) if x),
                             study_accession=";".join(dict.fromkeys(sel["STUDY ACCESSION"])),
                             mapped_trait=";".join(dict.fromkeys(sel["MAPPED_TRAIT"])),
                             mapped_trait_uri=";".join(dict.fromkeys(sel["MAPPED_TRAIT_URI"])),
                             initial_sample=";".join(dict.fromkeys(sel["INITIAL SAMPLE SIZE"])),
                             replication_sample=";".join(x for x in dict.fromkeys(sel["REPLICATION SAMPLE SIZE"]) if x)))
        else:
            info.append(dict(catalog_match="PMID only" if k.split("|")[0] in study.index else "not in local Catalog"))
    keep = pd.concat([keep.reset_index(drop=True), pd.DataFrame(info)], axis=1)
    for col, src in [("first_author", "FIRST AUTHOR"), ("publication_date", "DATE"), ("journal", "JOURNAL"), ("study_title", "STUDY")]:
        keep[col] = keep.PMID.map(study[src]) if len(study) else ""
    keep["pubmed_url"] = "https://pubmed.ncbi.nlm.nih.gov/" + keep.PMID + "/"
    levels = keep.catalog_match.str.replace(r" \(\d+ rows\)", "", regex=True).value_counts().to_dict()
    say(f"Catalog match: {levels}")

    # lead information and final layout
    keep = keep.merge(agg, left_on="Query", right_on="rsid", how="left").drop(columns=["rsid", "key"])
    keep["ld_pop_role"] = np.where(keep.ld_pop == "ALL", "ALL (1000G, 26 populations pooled)",
                                   "ancestry-matched for: " + pd.Series([matched.get((q, p), "") for q, p in
                                                                         zip(keep.Query, keep.ld_pop)]).values)
    keep["variant_is_lead"] = keep["RS Number"] == keep["Query"]
    ren = {"Query": "lead_rsid", "GWAS Trait": "gwas_trait", "PMID": "pmid", "RS Number": "variant_rsid",
           "Position (GRCh38)": "variant_pos_grch38", "Alleles": "variant_allele_freqs_in_pop", "R2": "r2", "D'": "dprime",
           "Risk Allele": "ldtrait_col_Risk_Allele", "Effect Size (95% CI)": "ldtrait_col_Effect_Size_95CI",
           "Beta or OR": "ldtrait_col_Beta_or_OR", "P-value": "p_value"}
    keep = keep.rename(columns=ren)
    keep["risk_allele_frequency"] = keep.ldtrait_col_Risk_Allele
    keep["effect_beta_or_or"] = keep.ldtrait_col_Effect_Size_95CI
    keep["effect_95ci"] = keep.ldtrait_col_Beta_or_OR
    order = ["lead_rsid", "lead_nearest_gene", "lead_CHR_hg38", "lead_POS_hg38", "lead_EA", "lead_OA", "lead_min_P",
             "lead_phenotypes", "lead_runs", "lead_roles", "lead_status_vs_pau2", "ld_pop", "ld_pop_role",
             "tier", "subcategory", "gwas_trait", "outcome_trait", "context_flag", "multi_trait_flag", "manual_review",
             "all_tier_matches", "matched_pattern", "variant_rsid", "variant_is_lead", "variant_pos_grch38",
             "variant_allele_freqs_in_pop", "r2", "dprime", "risk_allele_catalog", "risk_allele_frequency",
             "effect_beta_or_or", "effect_95ci", "ci_text_catalog", "p_value", "p_text_catalog", "pmid", "first_author",
             "publication_date", "journal", "study_title", "study_accession", "mapped_trait", "mapped_trait_uri",
             "initial_sample", "replication_sample", "catalog_match", "pubmed_url", "ldtrait_col_Risk_Allele",
             "ldtrait_col_Effect_Size_95CI", "ldtrait_col_Beta_or_OR", "batch_id", "raw_file", "raw_line"]
    keep["tier_rank"] = keep.tier.map(TIER_ORDER).fillna(9)
    keep["chr_num"] = pd.to_numeric(keep.lead_CHR_hg38, errors="coerce")
    keep = keep.sort_values(["tier_rank", "chr_num", "lead_POS_hg38", "lead_rsid", "ld_pop", "gwas_trait", "pmid",
                             "r2"], ascending=[True, True, True, True, True, True, True, False])
    keep.insert(0, "assoc_id", [f"LDT{i:06d}" for i in range(1, len(keep) + 1)])
    keep = keep[["assoc_id"] + order]
    gz = {"method": "gzip", "compresslevel": 6, "mtime": 0}
    # unclassified traits are excluded from the processed tables (reviewed: none relevant to the tiers);
    # they remain in the raw responses and in ldtrait_parsed_all.tsv.gz
    tiered = keep[keep.tier != "Unclassified"]
    tiered.to_csv(f"{a.out}/ldtrait_r2gt0.2_tiered.tsv.gz", sep="\t", index=False, compression=gz)
    tiered.to_csv(f"{a.out}/ldtrait_r2gt0.2_tiered.tsv", sep="\t", index=False)  # plain copy for review
    say(f"Rows by tier: {keep.tier.value_counts().to_dict()}")
    say(f"Tiered rows: {len(tiered):,}; leads with >= 1 tiered row: {tiered.lead_rsid.nunique()} of {keep.lead_rsid.nunique()} "
        f"leads with any row r2 > {R2_MIN}")
    for t in ["T1", "T2", "T3", "T4"]:
        x = tiered[tiered.tier == t]
        say(f"  {t}: {len(x):,} rows, {x.lead_rsid.nunique()} leads, {x.gwas_trait.nunique()} traits, {x.pmid.nunique()} PMIDs; "
            f"subcategories {x.subcategory.value_counts().to_dict()}")
    say(f"Rows flagged for manual review: {int((keep.manual_review == 'yes').sum()):,}; context flags: "
        f"{keep.context_flag.replace('', np.nan).value_counts().to_dict()}")

    summ = (tiered.groupby(["lead_rsid", "lead_nearest_gene", "ld_pop", "tier"])
            .agg(rows=("assoc_id", "size"), distinct_traits=("gwas_trait", "nunique"), distinct_pmids=("pmid", "nunique"),
                 max_r2=("r2", "max"), lead_runs=("lead_runs", "first"),
                 traits=("gwas_trait", lambda s: " | ".join(sorted(set(s)))))
            .reset_index())
    summ.to_csv(f"{a.out}/ldtrait_tier_summary_by_lead.tsv", sep="\t", index=False)
    unc = keep[keep.tier == "Unclassified"].gwas_trait.nunique()
    say(f"Unclassified (excluded from the processed tables): {int((keep.tier == 'Unclassified').sum()):,} rows, {unc:,} distinct traits")
    with open(f"{a.out}/ldtrait_process.log", "w") as fh:
        fh.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
