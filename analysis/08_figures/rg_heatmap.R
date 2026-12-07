#!/usr/bin/env Rscript
# Fig. 4a: genetic-correlation heatmap from the LDSC run (analysis/03_heritability_rg/ldsc_run.py + ldsc_summary.py).
# One panel per LD-score population (LDSC cannot compare ancestries). Lower triangle: rg (SE); diagonal: observed-scale
# h2 of the dataset. Cell marks (from ldsc_rg.tsv rg_status):
#   plain       valid (both h2 Z >= 4, matched LD scores)
#   dagger      caution: the smaller h2 Z is between 2 and 4
#   double dag. approximate: a multi-ancestry dataset scored with EUR LD scores (drawn paler)
#   grey + n.i. not interpretable (h2 Z < 2, N_eff < 5,000, or no estimate); value not shown
#   white       pair not estimated
# Colours: diverging blue (#2a78d6, rg = -1) - grey (#f0efec, 0) - red (#e34948, +1); rg outside [-1, 1] is drawn at the
# end colour and its value printed as estimated.
# Usage (repo root): Rscript analysis/08_figures/rg_heatmap.R results/ldsc/aou_ld results/figures/ldsc paper
#   third argument "paper": only the datasets discussed in the text (rg_heatmap_paper.png, Fig. 4a)
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
args <- commandArgs(TRUE)
d <- if (length(args) >= 1) args[1] else "results/ldsc/panukb"
out <- if (length(args) >= 2) args[2] else "results/figures/ldsc"
slides <- length(args) >= 3 && args[3] == "slides"
# "paper": Fig. 4a, only the datasets discussed in the text (single-ancestry AUD analyses; EUR also AUD-R and
# PAU2 PAU), EUR, AFR and AMR panels; EAS/SAS (not estimable) and multi-ancestry datasets stay in the tables
paper <- length(args) >= 3 && args[3] == "paper"
KEEP <- c("AoU_AUD_EUR", "AoU_AUDinout_EUR", "META_AUD_EUR", "PAU2_AUD_EUR", "PAU2_PAU_EUR",
          "AoU_AUD_AFR", "META_AUD_AFR", "PAU2_AUD_AFR", "AoU_AUD_AMR", "AoU_AUDinout_AMR")
aou_ld <- grepl("aould", d)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
reg <- fread(file.path(d, "datasets.tsv"))
h2 <- fread(file.path(d, "ldsc_h2.tsv"))
rg <- fread(file.path(d, "ldsc_rg.tsv"))

anc_lab <- c(EUR = "EUR", AFR = "AFR", AMR = "AMR", EAS = "EAS", SAS = "SAS", TRANS = "pooled",
             CROSS5 = "cross-anc. (5)", CROSS3 = "cross-anc. (3)", CROSS = "cross-anc.")
lab <- function(id) {
  r <- reg[match(id, reg$dataset_id)]
  ph <- ifelse(r$phenotype == "AUDinout", "AUD-R", r$phenotype)  # AUD_inout = AUD-R (manuscript name)
  co <- ifelse(r$cohort == "AoU + PAU2", "AoU+PAU2", ifelse(grepl("STDERR", r$analysis), "AoU meta", r$cohort))
  paste(co, ph, anc_lab[r$ancestry])
}
order_ids <- function(ids) {  # cohort, then phenotype, matched before multi-ancestry
  r <- reg[match(ids, reg$dataset_id)]
  o <- order(grepl("^approx", r$ld_match), match(r$cohort, c("AoU", "AoU + PAU2", "PAU2")),
             match(r$phenotype, c("AUD", "AUDinout", "PAU")), r$ancestry, grepl("STDERR", r$analysis))
  ids[o]
}
pal <- scale_fill_gradient2(low = "#2a78d6", mid = "#f0efec", high = "#e34948", midpoint = 0, limits = c(-1, 1),
                            oob = scales::squish, na.value = "#d9d9d9", name = expression(r[g]),
                            breaks = c(-1, -0.5, 0, 0.5, 1))

panel <- function(pop, title, base = 2.6) {
  ids <- order_ids(reg[ld_pop == pop & dataset_id %in% c(rg$trait1, rg$trait2) & (!slides | !grepl("^approx", ld_match)) &
                       (!paper | dataset_id %in% KEEP)]$dataset_id)
  n <- length(ids)
  g <- CJ(i = seq_len(n), j = seq_len(n))[i >= j]
  g[, `:=`(a = ids[i], b = ids[j])]
  key <- function(x, y) paste(pmin(x, y), pmax(x, y))
  rg[, k := key(trait1, trait2)]
  g[, k := key(a, b)]
  g <- merge(g, rg[, .(k, rg, rg_se, rg_status)], by = "k", all.x = TRUE)
  g[, cls := fifelse(i == j, "diag",
              fifelse(is.na(rg_status), "not estimated",
              fifelse(grepl("^not interpretable", rg_status), "n.i.",
              fifelse(grepl("approximate", rg_status), "approx",
              fifelse(grepl("caution", rg_status), "caution", "valid")))))]
  g[, fillv := fifelse(cls %in% c("valid", "caution", "approx"), rg, NA_real_)]
  mark <- c(valid = "", caution = "†", approx = "‡")
  g[, txt := fifelse(cls %in% names(mark), sprintf("%.2f%s\n(%.2f)", rg, mark[cls], rg_se),
             fifelse(cls == "n.i.", "n.i.", ""))]
  hd <- h2[match(ids, h2$dataset_id)]
  hz <- hd$h2_obs / hd$h2_obs_se
  dtxt <- ifelse(grepl("^valid", hd$h2_status), sprintf("h² %.3f\n(%.3f)", hd$h2_obs, hd$h2_obs_se),
                 ifelse(grepl("^approx", hd$h2_status), sprintf("h² %.3f‡", hd$h2_obs), "h² n.e."))
  g[cls == "diag", txt := dtxt[i]]
  g[, alpha := fifelse(cls == "approx", 0.55, 1)]
  labs_ <- lab(ids)
  p <- ggplot(g, aes(x = j, y = i)) +
    geom_tile(data = g[cls != "diag"], aes(fill = fillv, alpha = alpha), colour = "white", linewidth = 0.6) +
    geom_tile(data = g[cls == "diag"], fill = "white", colour = "grey55", linewidth = 0.3) +
    geom_tile(data = g[cls == "n.i."], fill = "#d9d9d9", colour = "white", linewidth = 0.6) +
    geom_text(aes(label = txt), size = base, lineheight = 0.85, colour = "#1f1f1e") +
    pal + scale_alpha_identity() +
    scale_x_continuous(breaks = seq_len(n), labels = labs_, expand = c(0, 0), position = "top") +
    scale_y_reverse(breaks = seq_len(n), labels = labs_, expand = c(0, 0)) +
    coord_fixed() + labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 40, hjust = 0, vjust = 0, size = 7.5, colour = "#3d3d3a"),
          axis.text.y = element_text(size = 7.5, colour = "#3d3d3a"), panel.grid = element_blank(),
          plot.title = element_text(face = "bold", size = 10, hjust = 0), legend.position = "right")
  nm <- sum(!grepl("^approx", reg[match(ids, reg$dataset_id)]$ld_match))
  if (nm < n) p <- p + geom_hline(yintercept = nm + 0.5, colour = "grey30", linewidth = 0.5) +
                     geom_vline(xintercept = nm + 0.5, colour = "grey30", linewidth = 0.5)
  list(p = p, n = n, g = g[, .(pop, a, b, rg, rg_se, rg_status, cls)])
}

ldtxt <- if (aou_ld) "AoU LD scores of the group named in the panel title (cov-LDSC for AFR and AMR)" else
  "Pan-UKB LD scores of the population named in the panel title"
note <- paste0("Lower triangle: genetic correlation rg (SE), LDSC 1.0.1, ", ldtxt, ";",
               " diagonal: observed-scale SNP-h² (N = effective N, 50:50 scale).\n",
               "† caution: smaller h² Z between 2 and 4.   ‡ approximate: involves a multi-ancestry dataset ",
               "(cross-ancestry meta or pooled GWAS) scored with EUR LD scores (cells drawn paler; below/right of the line).\n",
               "n.i. (grey) = not interpretable: h² Z < 2 or N_eff < 5,000 (AoU EAS/SAS, PAU2 PAU SAS).   ",
               "h² n.e. = not estimable.   Colour saturates at |rg| = 1; printed values are as estimated. ",
               "Ancestries are not compared with each other (LDSC needs matched LD).")
if (paper) {
  Q <- list(EUR = panel("EUR", "European ancestry (EUR)", 3.6), AFR = panel("AFR", "African ancestry (AFR)", 3.6),
            AMR = panel("AMR", "Admixed American (AMR)", 3.6))
  for (k in names(Q)) Q[[k]]$p <- Q[[k]]$p + theme(axis.text.x = element_text(size = 11), axis.text.y = element_text(size = 11),
                                                   plot.title = element_text(size = 13))
  pnote <- paste0("Lower triangle: rg (s.e.); diagonal: observed-scale SNP-h² (s.e.), 50:50 scale. LDSC 1.0.1, ", ldtxt, ".\n",
                  "n.i., not interpretable (h² Z < 2). AoU EAS and SAS: h² not estimable (N_eff < 5,000).")
  fig <- (Q$EUR$p | (Q$AFR$p / Q$AMR$p + plot_layout(heights = c(3, 2)))) + plot_layout(widths = c(5, 3), guides = "collect") +
    plot_annotation(caption = pnote, theme = theme(plot.caption = element_text(hjust = 0, size = 9, colour = "#3d3d3a")))
  ggsave(file.path(out, "rg_heatmap_paper.png"), fig, width = 13, height = 8, dpi = 300, bg = "white")
  ggsave(file.path(out, "rg_heatmap_paper.pdf"), fig, width = 13, height = 8, device = cairo_pdf)
  cat("wrote", file.path(out, "rg_heatmap_paper.{png,pdf}"), "\n")
  quit(save = "no")
}
if (slides) {
  S <- list(EUR = panel("EUR", "a  European ancestry (EUR)", 3.4), AFR = panel("AFR", "b  African ancestry (AFR)", 3.4),
            AMR = panel("AMR", "c  Admixed American (AMR)", 3.4))
  for (k in names(S)) S[[k]]$p <- S[[k]]$p + theme(axis.text.x = element_text(size = 11), axis.text.y = element_text(size = 11),
                                                   plot.title = element_text(size = 14))
  fig <- (S$EUR$p | (S$AFR$p / S$AMR$p + plot_layout(heights = c(5, 2)))) + plot_layout(widths = c(6, 5), guides = "collect")
  ggsave(file.path(out, "rg_heatmap_slides.png"), fig, width = 15, height = 10, dpi = 200, bg = "white")
  cat("wrote", file.path(out, "rg_heatmap_slides.png"), "\n")
  quit(save = "no")
}
P <- list(EUR = panel("EUR", "a  EUR LD scores: EUR datasets (above the line) and multi-ancestry datasets (approximate)", 2.1),
          AFR = panel("AFR", "b  AFR"), EAS = panel("EAS", "c  EAS"), AMR = panel("AMR", "d  AMR"),
          CSA = panel("CSA", "e  SAS (Pan-UKB CSA LD scores)"))
fwrite(rbindlist(lapply(P, `[[`, "g")), file.path(out, "rg_heatmap_cells.tsv"), sep = "\t")
right <- (P$AFR$p / P$EAS$p / (P$AMR$p | P$CSA$p)) + plot_layout(heights = c(5, 5, 3))
fig <- (P$EUR$p | right) + plot_layout(widths = c(15, 7), guides = "collect") +
  plot_annotation(caption = note, theme = theme(plot.caption = element_text(hjust = 0, size = 7.5, colour = "#3d3d3a")))
ggsave(file.path(out, "rg_heatmap.pdf"), fig, width = 17, height = 11.5, device = cairo_pdf)
ggsave(file.path(out, "rg_heatmap.png"), fig, width = 17, height = 11.5, dpi = 300, bg = "white")
for (k in names(P)) {
  w <- max(4, 1.1 + 0.62 * P[[k]]$n)
  ggsave(file.path(out, sprintf("rg_heatmap_%s.png", k)), P[[k]]$p + labs(caption = note) +
           theme(plot.caption = element_text(hjust = 0, size = 6)), width = w + 3, height = w + 1.5, dpi = 300, bg = "white")
}
cat("wrote", file.path(out, "rg_heatmap.{pdf,png}"), "and per-panel PNGs\n")
