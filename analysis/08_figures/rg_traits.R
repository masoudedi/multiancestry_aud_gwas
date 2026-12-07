#!/usr/bin/env Rscript
# Genetic correlations of AUD with other traits (analysis/03_heritability_rg/rgx_*.py; results/rg_traits/panukb).
#   rg_pau2_panel.{pdf,png}  Fig. 4c: PAU2's comparison traits (Zhou et al. 2023, Supplementary Table 15), EUR: rg with
#                            95% CI for AoU AUD, AoU + PAU2 AUD and PAU2 AUD (same pipeline, Pan-UKB LD), and PAU2's
#                            published rg (PAU EUR, 1000G LD) as an open diamond. Traits grouped by domain, ordered by
#                            PAU2's rg. Filled point: FDR q < 0.05 within the panel; open point: not significant.
#   rg_aou_vs_pau2.{pdf,png} Supplementary Fig. 4a: AoU AUD rg against PAU2 AUD rg for the OpenGWAS screen traits with
#                            interpretable estimates, 95% CI bars; labelled: |z_diff| > 3.
#   rg_screen_top.{pdf,png}  Supplementary Fig. 4b: OpenGWAS screen traits with FDR q < 0.05 for the AoU + PAU2 meta, up
#                            to 60 (largest |rg| per domain), rg of the three AUD datasets.
# Colours: AoU #e34948, AoU + PAU2 #2a78d6, PAU2 #6b6b6b.
# Usage (repo root): Rscript analysis/08_figures/rg_traits.R results/rg_traits/panukb results/figures/rg_traits \
#          results/rg_traits/cancer_liver/rg_cancer_liver.tsv
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel)})
args <- commandArgs(TRUE)
d <- if (length(args) >= 1) args[1] else "results/rg_traits/panukb"
out <- if (length(args) >= 2) args[2] else "results/figures/rg_traits"
# optional 3rd argument: rg_cancer_liver.tsv (rgx_cancer_liver.py); its digestive-organ cancer row (UK Biobank, Neale
# lab) is added to the PAU2 panel as "Cancer"
cancer_file <- if (length(args) >= 3) args[3] else NA
# domains top to bottom
DOM_ORDER <- c("Substance use", "Risk taking", "Psychiatric and neurological", "Cognition and education",
               "Anthropometric and metabolic", "Cancer")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
col <- c("AoU" = "#e34948", "AoU + PAU2" = "#2a78d6", "PAU2 AUD" = "#6b6b6b")
theme_set(theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "top",
                                               strip.text = element_text(face = "bold", hjust = 0)))

# ---- PAU2 panel -------------------------------------------------------------------------------------------------------
w <- fread(file.path(d, "rg_pau2_panel.tsv"))[panel == "EUR" & match != "unavailable"]
dom <- function(t) fcase(
  grepl("alcohol|drinks|opioid|cannabis|smok|cigarettes|no2a", t, ignore.case = TRUE), "Substance use",
  grepl("ptsd|depress|neurot|worry|bipolar|schizo|cross-disorder|attention|autism|obsessive|tourette|insomnia|alzheimer",
        t, ignore.case = TRUE), "Psychiatric and neurological",
  grepl("risk|sexual|speeding", t, ignore.case = TRUE), "Risk taking",
  grepl("educational|intelligence|cognitive", t, ignore.case = TRUE), "Cognition and education",
  default = "Anthropometric and metabolic")
w[, domain := dom(pau2_trait)]
lab <- function(x, m) paste0(x, ifelse(m == "substitute", " *", ""))
w[, trait := lab(pau2_trait, match)]
long <- rbindlist(list(
  w[, .(trait, domain, pau2_rg, who = "AoU", rg = rg_AoU_AUD_EUR, se = se_AoU_AUD_EUR, q = q_pau2_AoU_AUD_EUR)],
  w[, .(trait, domain, pau2_rg, who = "AoU + PAU2", rg = rg_META_AUD_EUR, se = se_META_AUD_EUR, q = q_pau2_META_AUD_EUR)],
  w[, .(trait, domain, pau2_rg, who = "PAU2 AUD", rg = rg_PAU2_AUD_EUR, se = se_PAU2_AUD_EUR, q = q_pau2_PAU2_AUD_EUR)]))
long <- long[is.finite(rg)]
ord <- w[order(match(domain, DOM_ORDER), pau2_rg), trait]
if (!is.na(cancer_file) && file.exists(cancer_file)) {
  cx <- fread(cancer_file)[trait == "Malignant neoplasm of digestive organs" & AUD_dataset %in% c("AoU", "AoU+PAU2", "PAU2 AUD")]
  cx <- cx[, .(trait = "Cancer of digestive organs", domain = "Cancer", pau2_rg = NA_real_,
              who = c("AoU" = "AoU", "AoU+PAU2" = "AoU + PAU2", "PAU2 AUD" = "PAU2 AUD")[AUD_dataset], rg, se, q)]
  long <- rbind(long, cx)
  ord <- c(ord, "Cancer of digestive organs")
}
ord <- ord[ord %in% long$trait]  # traits with an estimate only (no empty rows)
long[, trait := factor(trait, levels = ord)]
long[, who := factor(who, levels = names(col))]
long[, domain := factor(domain, levels = DOM_ORDER)]
long[, sig := !is.na(q) & q < 0.05]
off <- c("AoU" = 0.25, "AoU + PAU2" = 0, "PAU2 AUD" = -0.25)  # rows placed by hand (dodge fails for horizontal bars)
long[, y := as.integer(trait) + off[as.character(who)]]
pub <- unique(long[is.finite(pau2_rg), .(trait, domain, pau2_rg, y = as.integer(trait))])
brk <- unique(long[, .(trait, domain, y = as.integer(trait))])
p <- ggplot(long, aes(y = y, x = rg, colour = who)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_linerange(aes(xmin = pmax(rg - 1.96 * se, -1.2), xmax = pmin(rg + 1.96 * se, 1.2)), linewidth = 0.4) +
  geom_point(aes(shape = sig), size = 1.6, fill = "white") +
  geom_point(data = pub, aes(y = y, x = pau2_rg), inherit.aes = FALSE, shape = 5, size = 1.8, colour = "black") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = "FDR q < 0.05", `FALSE` = "q >= 0.05"),
                     name = NULL) +
  scale_colour_manual(values = col, name = NULL) +
  scale_y_continuous(breaks = brk$y, labels = as.character(brk$trait), expand = expansion(add = 0.5)) +
  facet_grid(domain ~ ., scales = "free_y", space = "free_y", switch = "y") +
  coord_cartesian(xlim = c(-1, 1.05)) +
  labs(x = expression(r[g] ~ "with AUD (95% CI)"), y = NULL,
       caption = paste0("Open diamond: PAU2 published (PAU EUR, 1000 Genomes LD).\n",
                        "* substitute for the dataset PAU2 used (Supplementary Table 21).")) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
        panel.grid.major.y = element_blank(), plot.caption = element_text(hjust = 0, size = 7),
        legend.box = "vertical", legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0, "pt"))
h <- 1.2 + 0.19 * length(ord) + 0.25 * uniqueN(long$domain)
ggsave(file.path(out, "rg_pau2_panel.pdf"), p, width = 7.2, height = h)
ggsave(file.path(out, "rg_pau2_panel.png"), p, width = 7.2, height = h, dpi = 300, bg = "white")

# ---- AoU vs PAU2 AUD, every trait -------------------------------------------------------------------------------------
# the OpenGWAS screen traits only (the set the text counts: interpretable estimates, r, FDR differences),
# coloured by a difference at FDR < 0.05 (BH over the screen), and only a few traits labelled with short names that
# the legend defines (the |z| > 3 labels were unreadable)
ab <- fread(file.path(d, "rg_screen.tsv"))[status %in% c("valid", "caution") & is.finite(rg_AoU_AUD_EUR) & is.finite(rg_PAU2_AUD_EUR)]
ab[, `:=`(rg_a = rg_AoU_AUD_EUR, rg_b = rg_PAU2_AUD_EUR)]
ab[, z := (rg_a - rg_b) / sqrt(se_AoU_AUD_EUR^2 + se_PAU2_AUD_EUR^2)]
ab[, q := p.adjust(2 * pnorm(-abs(z)), "BH")]
LAB <- c("finn-b-AUD" = "AUD (FinnGen)", "ieu-b-73" = "DPW", "ukb-b-5779" = "AIF", "ebi-a-GCST90000514" = "GORD",
         "ukb-b-6306" = "Health", "ebi-a-GCST90013868" = "CAD", "ieu-a-1239" = "EA", "ebi-a-GCST006250" = "IQ",
         "ukb-b-7408" = "Income", "ebi-a-GCST90014007" = "HDL", "ieu-b-5118" = "BMI")
ab[, lab := LAB[trait_id]]
r <- ab[, cor(rg_a, rg_b)]
p2 <- ggplot(ab, aes(rg_b, rg_a)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2, linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(aes(colour = q < 0.05), size = 0.9, alpha = 0.7) +
  geom_text_repel(aes(label = lab), size = 2.8, fontface = "bold", min.segment.length = 0, segment.size = 0.3,
                  box.padding = 0.5, max.overlaps = Inf, seed = 1, na.rm = TRUE) +
  scale_colour_manual(values = c(`FALSE` = "#6b6b6b", `TRUE` = "#e34948"),
                      labels = c(`FALSE` = "not different", `TRUE` = "different (FDR < 0.05)"), name = "AoU vs PAU2") +
  coord_equal(xlim = c(-0.8, 1), ylim = c(-0.8, 1)) +
  labs(x = expression(r[g] ~ "with PAU2 AUD (EUR)"), y = expression(r[g] ~ "with AoU AUD (EUR)"),
       subtitle = sprintf("OpenGWAS screen: %d traits; Pearson r = %.2f", nrow(ab), r)) +
  theme(plot.title.position = "plot")
ggsave(file.path(out, "rg_aou_vs_pau2.pdf"), p2, width = 5.2, height = 5.4)
ggsave(file.path(out, "rg_aou_vs_pau2.png"), p2, width = 5.2, height = 5.4, dpi = 300, bg = "white")

# ---- OpenGWAS screen, top traits ---------------------------------------------------------------------------------------
s <- fread(file.path(d, "rg_screen.tsv"))
s <- s[status %in% c("valid", "caution") & !is.na(q_screen_META_AUD_EUR) & q_screen_META_AUD_EUR < 0.05]
if (nrow(s) > 0) {
  s <- s[order(-abs(rg_META_AUD_EUR))][seq_len(min(.N, 60))]
  # shorter names and a wider x range
  s[, name := paste0(ifelse(nchar(trait_name) > 42, paste0(substr(trait_name, 1, 40), "…"), trait_name), " (", trait_id, ")")]
  sl <- rbindlist(list(s[, .(name, who = "AoU", rg = rg_AoU_AUD_EUR, se = se_AoU_AUD_EUR)],
                       s[, .(name, who = "AoU + PAU2", rg = rg_META_AUD_EUR, se = se_META_AUD_EUR)],
                       s[, .(name, who = "PAU2 AUD", rg = rg_PAU2_AUD_EUR, se = se_PAU2_AUD_EUR)]))
  sl[, name := factor(name, levels = s[order(rg_META_AUD_EUR), name])]
  sl[, who := factor(who, levels = names(col))]
  p3 <- ggplot(sl[is.finite(rg)], aes(y = name, x = rg, colour = who)) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_linerange(aes(xmin = rg - 1.96 * se, xmax = rg + 1.96 * se), linewidth = 0.35,
                   position = position_dodge2(width = 0.7, reverse = TRUE)) +
    geom_point(size = 1.2, position = position_dodge2(width = 0.7, reverse = TRUE)) +
    scale_colour_manual(values = col, name = NULL) +
    coord_cartesian(xlim = c(min(-1, sl[is.finite(rg), min(rg - 1.96 * se)]), max(1.05, sl[is.finite(rg), max(rg + 1.96 * se)]))) +
    labs(x = expression(r[g] ~ "(95% CI)"), y = NULL,
         subtitle = "OpenGWAS screen: 60 traits with FDR q < 0.05 for AoU + PAU2 AUD and the largest |rg|") +
    theme(plot.title.position = "plot")
  hh <- 1.2 + 0.17 * nrow(s)
  ggsave(file.path(out, "rg_screen_top.pdf"), p3, width = 7.5, height = hh, limitsize = FALSE)
  ggsave(file.path(out, "rg_screen_top.png"), p3, width = 7.5, height = hh, dpi = 300, bg = "white", limitsize = FALSE)
}
cat("figures in", out, "\n")
