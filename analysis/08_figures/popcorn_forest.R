#!/usr/bin/env Rscript
# Fig. 4b: cross-ancestry genetic correlation (Popcorn) forest plot, from <run>/popcorn_rg.tsv (popcorn_fit.py, inputs
# without the LDSC N filter).
# One row per dataset pair, one panel per population pair; genetic-effect (pge, filled) and genetic-impact (pgi, open)
# correlation; 95 % CI = rho +/- 1.96 SE. Blue = valid (both h2 Z >= 4); red = caution (smaller h2 Z 2-4). Pairs not
# estimable (either h2 Z < 2) are left out (they stay in popcorn_rg.tsv and Supplementary Table 7). Black rows
# (EUR-AFR): PAU2's published Popcorn estimates (pge 0.71 (0.09), pgi 0.67 (0.07); Zhou et al. 2023). Dashed lines at 0
# and 1; CIs beyond [-0.25, 1.25] clipped; values printed right.
# Usage (repo root): Rscript analysis/08_figures/popcorn_forest.R results/popcorn results/figures/popcorn
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(TRUE)
d <- if (length(args) >= 1) args[1] else "results/popcorn"
out <- if (length(args) >= 2) args[2] else "results/figures/popcorn"
slides <- length(args) >= 3 && args[3] == "slides"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dash <- " – "
x <- fread(file.path(d, "popcorn_rg.tsv"))
n0 <- nrow(x)
x <- x[!grepl("^not interpretable|FAILED", status)]  # not estimable: Supplementary Table 6 only
cat("rows plotted:", nrow(x), "of", n0, "(not estimable left out)\n")
lab <- function(id) {
  p <- tstrsplit(id, "_")
  co <- c(AoU = "AoU", META = "AoU+PAU2", PAU2 = "PAU2")[p[[1]]]
  ph <- ifelse(p[[2]] == "AUDinout", "AUD-R", p[[2]])  # AUD_inout = AUD-R (manuscript name)
  paste(co, ph, p[[3]])
}
x[, pair_label := paste0(lab(trait1), "  vs  ", lab(trait2))]
x[, panel := paste0(pop1, dash, pop2)]
extra <- data.table(type = c("pge (genetic effect)", "pgi (genetic impact)"), rho = c(0.71, 0.67), rho_se = c(0.09, 0.07),
                    status = "reference", pair_label = "PAU2 AUD EUR vs PAU2 AUD AFR: published (Zhou 2023)",
                    panel = paste0("EUR", dash, "AFR"))
x <- rbind(x, extra, fill = TRUE)
if (slides) x <- x[!grepl("EAS", panel) & !grepl("AUD-R", pair_label)]
x[, panel := factor(panel, levels = unique(panel))]
lv <- c("valid (h² Z ≥ 4)", "caution (h² Z 2–4)", "reference (PAU2 published)")
x[, cls := fifelse(status == "reference", lv[3], fifelse(grepl("^caution", status), lv[2], lv[1]))]
x[, cls := factor(cls, levels = lv)]
x[, kind := fifelse(grepl("^pge", type), "genetic effect (ρge)", "genetic impact (ρgi)")]
lim <- c(-0.25, 1.25)
x[, lo_c := pmax(rho - 1.96 * rho_se, lim[1])][, hi_c := pmin(rho + 1.96 * rho_se, lim[2])]
x[, txt := fifelse(is.na(rho), "NA", sprintf("%.2f (%.2f)", rho, rho_se))]
x[, row := factor(pair_label, levels = rev(unique(pair_label)))]
pd <- position_dodge(width = 0.6)
g <- ggplot(x, aes(y = row, x = rho, colour = cls, shape = kind, group = kind)) +
  geom_vline(xintercept = c(0, 1), linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo_c, xmax = hi_c), height = 0, position = pd, linewidth = 0.6) +
  geom_point(position = pd, size = 2.4, fill = "white") +
  geom_text(aes(x = lim[2] + 0.06, label = txt), position = pd, hjust = 0, size = 2.6, colour = "#3d3d3a", show.legend = FALSE) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_manual(values = c("#2a78d6", "#e34948", "black"), name = NULL, drop = FALSE) +
  scale_shape_manual(values = c(16, 1), name = NULL) +
  coord_cartesian(xlim = lim, clip = "off") +
  labs(x = "cross-ancestry genetic correlation (95 % CI)", y = NULL,
       title = "Cross-ancestry genetic correlation of AUD (Popcorn)",
       caption = paste0("Popcorn (regression estimator); 1000G hg38 scores, MAF ≥ 5 % in both populations; HapMap3 SNPs without the LDSC N filter; per-variant effective N.\n",
                        "Red = caution (h² Z 2–4). Pairs with h² Z < 2 (every pair with AoU AFR alone or PAU2 EAS) are not estimable and not shown (Supplementary Table 6). AFR and AMR are admixed: 1000G LD is approximate.\n",
                        "Black: PAU2's published estimates (Zhou et al. 2023). Intervals beyond [-0.25, 1.25] are clipped.")) +
  theme_minimal(base_size = 9) +
  theme(plot.margin = margin(5, 60, 5, 5), legend.position = "bottom", legend.box = "vertical",
        panel.grid.minor = element_blank(), panel.spacing.y = unit(10, "pt"),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 10),
        axis.text.y.left = element_text(hjust = 1),
        plot.caption = element_text(hjust = 0, size = 7), plot.caption.position = "plot",
        plot.title = element_text(face = "bold"), plot.title.position = "plot")
h <- 1.8 + 0.34 * nrow(unique(x[, .(pair_label, panel)]))
if (slides) {
  g$layers[[4]]$aes_params$size <- 3.6
  g <- g + guides(colour = guide_legend(nrow = 2)) + labs(title = NULL, caption = NULL) + theme(axis.text.y = element_text(size = 12), strip.text.y.left = element_text(size = 13),
                                                       legend.text = element_text(size = 11), axis.title.x = element_text(size = 12))
  ggsave(file.path(out, "popcorn_forest_slides.png"), g, width = 12, height = 8, dpi = 200, bg = "white")
  cat("wrote", file.path(out, "popcorn_forest_slides.png"), "\n")
} else {
  ggsave(file.path(out, "popcorn_forest.pdf"), g, width = 11, height = h, device = cairo_pdf)
  ggsave(file.path(out, "popcorn_forest.png"), g, width = 11, height = h, dpi = 300, bg = "white")
  cat("wrote", file.path(out, "popcorn_forest.{pdf,png}"), "\n")
}
