#!/usr/bin/env Rscript
# S29: ColocBoost (Cao et al. 2025; CRAN colocboost) per region x gene: the AUD meta-analysis (focal outcome) and every
# eQTL Catalogue molecular trait of that gene (expression, splicing, microarray probes, plasma protein; min P < 1e-4 in
# the region), with one out-of-sample LD matrix for the region. Per gene because colocboost() needs >= 2 variants shared
# by all outcomes and eQTL Catalogue traits are cut to their gene's cis window, so the traits of all genes of a region
# often share no variant.
# Inputs from s29_colocboost_prep.py: <dir>/{variants.tsv, ld.f32, sumstat.tsv.gz, traits.tsv, info.tsv}.
# colocboost() defaults throughout.
# Outputs in <dir>:
#   cb_gene_status.tsv  one row per gene: status colocalised / no_colocalisation / not_converged / failed, run time
#   cb_status.tsv       one row for the region: colocalised (any gene) / no_colocalisation / not_converged / failed
#   cb_cos.tsv          cos_summary of every gene run (all CoS, with and without the focal outcome), gene_id
#   cb_cos_variants.tsv variant x CoS with VCP
#   Rscript s29_colocboost.R <dir> [<dir> ...]
suppressMessages({library(colocboost); library(data.table)})

fit <- function(ss, LD, traits) {
  w <- character(0)
  cb <- withCallingHandlers(
    tryCatch(colocboost(sumstat = ss, LD = LD, outcome_names = traits, focal_outcome_idx = 1), error = function(e) e),
    warning = function(x) {w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")})
  list(cb = cb, warn = gsub("[\t\n]", " ", paste(w, collapse = " | ")))
}

run_one <- function(d) {
  info <- fread(file.path(d, "info.tsv"))
  for (f in c("cb_cos.tsv", "cb_cos_variants.tsv", "cb_gene_status.tsv")) if (file.exists(file.path(d, f))) file.remove(file.path(d, f))
  st <- data.table(region_id = info$region_id, ancestry = info$ancestry, status = NA_character_, n_variants = NA_integer_,
                   n_genes = 0L, n_traits = 0L, genes_colocalised = 0L, genes_no_coloc = 0L, genes_not_converged = 0L,
                   genes_failed = 0L, n_cos_focal = 0L, seconds = 0, message = "")
  if (info$status != "ready") {
    st$status <- "failed"; st$message <- info$status
    fwrite(st, file.path(d, "cb_status.tsv"), sep = "\t"); return(st)
  }
  v <- fread(file.path(d, "variants.tsv"))
  p <- nrow(v)
  LD <- matrix(readBin(file.path(d, "ld.f32"), "numeric", n = p * p, size = 4), p, p)
  dimnames(LD) <- list(v$variant, v$variant)
  S <- fread(file.path(d, "sumstat.tsv.gz"))
  tr <- if (file.size(file.path(d, "traits.tsv")) > 1) fread(file.path(d, "traits.tsv")) else data.table()
  st$n_variants <- p
  if (nrow(tr) == 0) {
    st$status <- "no_qtl_traits"
    fwrite(st, file.path(d, "cb_status.tsv"), sep = "\t"); return(st)
  }
  st$n_traits <- nrow(tr)
  aud <- S[trait == "AUD"]
  aud_df <- data.frame(z = aud$z, n = aud$n, variant = aud$variant)
  genes <- unique(tr$gene_id)
  st$n_genes <- length(genes)
  GS <- list(); COS <- list(); VV <- list()
  for (g in genes) {
    tg <- tr[gene_id == g, trait]
    traits <- c("AUD", tg)
    ss <- c(list(aud_df), lapply(tg, function(t) {x <- S[trait == t]; data.frame(z = x$z, n = x$n, variant = x$variant)}))
    t0 <- Sys.time()
    r <- fit(ss, LD, traits)
    gs <- data.table(region_id = info$region_id, gene_id = g, n_traits = length(tg), status = NA_character_, converged = NA,
                     n_cos = 0L, n_cos_focal = 0L, n_updates = NA_integer_,
                     seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), message = r$warn)
    cb <- r$cb
    if (inherits(cb, "error") || is.null(cb)) {
      gs$status <- "failed"
      if (inherits(cb, "error")) gs$message <- gsub("[\t\n]", " ", conditionMessage(cb))
    } else {
      gs$converged <- isTRUE(cb$model_info$model_coveraged)
      gs$n_updates <- cb$model_info$n_updates
      cs <- cb$cos_summary
      if (!is.null(cs) && nrow(cs) > 0) {
        cs <- as.data.table(cs)
        cs[, `:=`(region_id = info$region_id, gene_id = g)]
        gs$n_cos <- nrow(cs); gs$n_cos_focal <- sum(cs$focal_outcome != "FALSE")
        COS[[g]] <- cs
        vv <- cs[, .(variant = strsplit(colocalized_variables, "; ")[[1]],
                     vcp = as.numeric(strsplit(colocalized_variables_vcp, "; ")[[1]])), by = .(cos_id, focal_outcome)]
        vv[, `:=`(region_id = info$region_id, gene_id = g)]
        VV[[g]] <- vv
      }
      gs$status <- if (!gs$converged) "not_converged" else if (gs$n_cos_focal > 0) "colocalised" else "no_colocalisation"
    }
    GS[[g]] <- gs
  }
  GS <- rbindlist(GS)
  fwrite(GS, file.path(d, "cb_gene_status.tsv"), sep = "\t")
  if (length(COS)) fwrite(rbindlist(COS, fill = TRUE), file.path(d, "cb_cos.tsv"), sep = "\t")
  if (length(VV)) fwrite(rbindlist(VV, fill = TRUE), file.path(d, "cb_cos_variants.tsv"), sep = "\t")
  st$genes_colocalised <- sum(GS$status == "colocalised"); st$genes_no_coloc <- sum(GS$status == "no_colocalisation")
  st$genes_not_converged <- sum(GS$status == "not_converged"); st$genes_failed <- sum(GS$status == "failed")
  st$n_cos_focal <- sum(GS$n_cos_focal); st$seconds <- sum(GS$seconds)
  st$status <- if (st$genes_colocalised > 0) "colocalised" else if (st$genes_no_coloc > 0) "no_colocalisation" else
    if (st$genes_not_converged > 0) "not_converged" else "failed"
  fwrite(st, file.path(d, "cb_status.tsv"), sep = "\t")
  st
}

for (d in commandArgs(trailingOnly = TRUE)) {
  st <- run_one(d)
  cat(sprintf("%s %s: %s; %s variants, %d genes / %d traits; genes colocalised %d, no coloc %d, not converged %d, failed %d; %.0f s\n",
              st$ancestry, st$region_id, st$status, st$n_variants, st$n_genes, st$n_traits, st$genes_colocalised,
              st$genes_no_coloc, st$genes_not_converged, st$genes_failed, st$seconds))
}
