# Whole-genome sequencing GWAS of alcohol use disorder in All of Us

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24979867.svg)](https://doi.org/10.5281/zenodo.24979867)

Analysis code for *Whole-genome sequencing in a diverse US cohort expands the genetic architecture of alcohol use
disorder*: GWAS of alcohol use disorder (AUD) in the All of Us Research Program (Controlled Tier v9, short-read WGS),
meta-analysis with the PAU2 summary statistics (Zhou et al. 2023), and the follow-up
analyses (loci, heritability and genetic correlation, rare-variant gene-based tests, fine-mapping, gene prioritisation,
enrichment, polygenic scores, figures).

This repository holds code only. It contains no individual-level data, no summary statistics and no result files.
All of Us data are available to registered researchers through the
[Researcher Workbench](https://www.researchallofus.org); per the All of Us Data and Statistics Dissemination Policy,
no count of 1–20 participants leaves the Workbench, and the scripts that export tables mask such counts.

## Layout

```
workbench/            run inside the All of Us Researcher Workbench (individual-level data)
  config.py           shared paths, Docker images and helpers, loaded by every notebook
  notebooks/          00–12, in order
  scripts/            helper scripts called by the notebooks and dsub jobs
analysis/             run on summary-level results outside the Workbench
  01_meta_analysis/   … 08_figures/
docker/               Dockerfiles of the LDSC, REMETA and Meta-SAIGE images
```

The two parts meet at summary-level files: the Workbench exports post-QC GWAS and meta-analysis results, PolyFun
priors and fine-mapping inputs go back to the Workbench (`make_aou_ld_upload.py`), and fine-mapping, gene-based and
polygenic-score summaries come out again. Paths in `analysis/` are relative to the repository root (`results/`,
`resources/`, `work/`, none of which are part of the repository) and can be changed with the environment variables
documented at the top of each script.

## Workbench notebooks

| Notebook | Methods section | What it does |
|---|---|---|
| `00_setup` | – | dsub (Google Batch) and the `aou_dsub` wrapper; copies `scripts/` to the workspace bucket |
| `01_phenotypes` | Phenotypes | AUD cases and controls from EHR, survey and drug data; inpatient/outpatient cohort for AUD-R |
| `02_covariates` | Samples and variants; Association analysis | covariates (within-group PCs from the POP-MaD pipeline, sex ploidy, age at sampling, deprivation index), keep files, phenotype file |
| `03_gwas` | Samples and variants; Association analysis | WGS QC per group, REGENIE steps 1 and 2, variant map (METAL key, dbSNP 156 rsIDs, hg19), annotation |
| `04_meta_analysis` | Harmonisation and meta-analysis | METAL inputs and meta-analyses within ancestry and across ancestries, post-meta-analysis QC |
| `05_variant_annotation` | Rare-variant gene-based tests | VAT-based masks; exome PLINK files (Hail) |
| `06_gene_based_regenie` | Rare-variant gene-based tests | REGENIE gene-based tests per group |
| `07_gene_based_saige` | Rare-variant gene-based tests | SAIGE-GENE+ per group |
| `08_gene_based_meta` | Rare-variant gene-based tests | REMETA and Meta-SAIGE across groups |
| `09_ld_reference` | Heritability and genetic correlation; Fine-mapping | AoU LD reference panels and LD scores (LDSC, cov-LDSC) |
| `10_finemapping` | Fine-mapping; Gene mapping and prioritisation | SuSiE-RSS with PolyFun priors and AoU LD; SuSiEx; AoU-alone SuSiE-RSS; rare-variant look-up of candidate genes |
| `11_polygenic_scores` | Polygenic scores | scoring and evaluation in AoU target groups |
| `12_table1` | Table 1 | age and sex of the analysed participants (aggregate only) |

## Analyses outside the Workbench

| Folder | Methods section | Main scripts |
|---|---|---|
| `01_meta_analysis` | Harmonisation and meta-analysis | `run_meta_analyses.sh` (primary cross-ancestry meta-analysis without SAS, AoU-only and PAU meta-analyses), `overlap_corrected_primary.py` (correction for overlapping samples), PAU2 inputs |
| `02_loci` | Independent loci and comparison with published results; Replication and follow-up; Sensitivity analyses | `independent_loci.py` (PLINK clumping + GCTA-COJO), comparisons with PAU2, GWAS Catalog and LDtrait look-ups, PAU2 lead look-up, AUD vs AUDIT-P |
| `03_heritability_rg` | Heritability and genetic correlation | `ldsc_prepare.py`, `ldsc_run.py`, `ldsc_summary.py`; Popcorn; external-trait screen `rgx_*` (OpenGWAS look-up, selection, LDSC rg) |
| `04_finemapping_gene_mapping` | Fine-mapping; Gene mapping and prioritisation | inputs and PolyFun priors (`s01`–`s03`), signal tables, VEP, positional and enhancer mapping, SMR/HEIDI, FUSION, FOCUS, MAGMA, H-MAGMA, PoPS, ColocBoost, coloc-SuSiE, FLAMES, final gene calls (`s17w_gene_calls.py`), rare-variant convergence; settings in `fm_config.sh` and `config/` |
| `05_enrichment` | Tissue and cell-type enrichment | expression specificity (`e03`), MAGMA gene-set and stratified LDSC (`e01`–`e09`), brain open chromatin (`e10`), pathways, over-representation and drug targets (`e11`–`e14`) |
| `06_polygenic_scores` | Polygenic scores | training-set harmonisation, clumping and thresholding, SBayesR/SBayesRC, weight files for the Workbench |
| `07_gene_based` | Rare-variant gene-based tests | `gene_meta_concordance.py`: REMETA and Meta-SAIGE calibration and significance calls |
| `08_figures` | Figures | Figs 1, 3–6; Supplementary Figs 1, 2, 4, 5, 8; Manhattan plots (`manhattan_plots.R`) |

Each script starts with a header giving its inputs, outputs and usage.

## Software

REGENIE v4.0; SAIGE/SAIGE-GENE+ 1.5.1; REMETA v0.11.2; Meta-SAIGE (commit e3c76a2); PLINK 2.0 and 1.9;
Hail 0.2.137; METAL 2011-03-25 (2020-05-05 for the OVERLAP sensitivity analysis); GCTA 1.95.3; GCTB 2.5.5;
LDSC 1.0.1 and cov-LDSC; Popcorn (Python 3 port); PolyFun; susieR; SuSiEx; colocboost 1.0.10; coloc; SMR 1.03;
FUSION; pyfocus 0.802; MAGMA 1.10 and H-MAGMA; PoPS 0.2; FLAMES 1.1.3; Ensembl VEP (REST); dsub 0.5.5;
Python 3 (pandas, numpy, scipy, statsmodels, matplotlib, liftover) and R 4.5. Ancestry outliers and within-group
PCs come from the POP-MaD pipeline (Singh et al. 2025), which is not part of this repository. Reference data and versions are listed
in the paper's Supplementary Information. Docker images: `docker/` (LDSC, REMETA, Meta-SAIGE) and the REGENIE, PLINK
and SAIGE images named in `workbench/config.py`.

## Citation

If you use this code, in whole or in part, or modify or redistribute it, please cite the paper:

> *Whole-genome sequencing in a diverse US cohort expands the genetic architecture of alcohol use disorder*
> (submitted; full reference to be added on publication).

GitHub's "Cite this repository" button gives the reference from `CITATION.cff`. The code is archived at Zenodo,
https://doi.org/10.5281/zenodo.24979867 (v1.0.0).

## Licence

MIT (see `LICENSE`).
