#!/usr/bin/env Rscript
# Manhattan plots (single, or double/Miami when two files are given) in the style of the AoU notebooks.
#
# Reads any of these (the type is found from the header; all may be .gz or plain):
#   post_meta_qc.py output  MarkerName, P-value, CHR/POS (hg19), CHR_hg38/POS_hg38
#   METAL output            MarkerName, P-value (positions only if MarkerName is chr:pos:...)
#   REGENIE                 CHROM, GENPOS (hg38), ID, LOG10P (+ rsid, pos_hg19 if present)
#   PAU2                    SNP_ID, Chrosome, Position (hg19), PValue
#
# One plot:
#   Rscript analysis/08_figures/manhattan_plots.R --file1 eur_QCed.tsv.gz --label1 "AoU + PAU2 EUR" \
#       --out eur_manhattan.png --title "AUD, EUR meta-analysis"
# Double plot (file1 on top, file2 mirrored below):
#   Rscript analysis/08_figures/manhattan_plots.R --file1 AUD.tsv.gz --label1 "AUD" \
#       --file2 AUD_inout.tsv.gz --label2 "AUD_inout" --out eur_AUD_vs_inout.png
# Many plots in one run (a file used by several plots is read once):
#   Rscript analysis/08_figures/manhattan_plots.R --batch plots.tsv --outdir figures/
#   Batch file: tab-separated, one plot per row, '#' lines ignored. Columns: out, file1, label1 and
#   optionally file2, label2, title, subtitle, build, ymax, label_top, label_snps, min_log10p,
#   highlight, highlight_label.
#
# Options (all optional except --file1/--out or --batch):
#   --build hg38|hg19   positions to use (default hg38). A file without that build (e.g. PAU2, hg19
#                       only) falls back to the other one, with a message.
#   --ymax auto|none|N  truncate the y axis at N; auto = 50 when any -log10(p) > 60 (default auto)
#   --label-top N       label the N strongest lead SNPs of each panel (default 15; 0 = none)
#   --label-snps a,b    always label these SNPs (ID or rsID), e.g. rs2066702
#   --labels FILE       SNP -> label table (default plot_labels.tsv next to this script); others show the rsID/ID
#   --exclude FILE      IDs to leave out, one per line (default plot_exclude.txt next to this script)
#   --highlight FILE    regions to draw in green (TSV with CHR, start, end in the plot build), e.g.
#                       loci not reported by PAU2; --highlight-label sets the caption text
#   --min-log10p X      drop points below this -log10(p) when reading (default 1)
#   --thin yes|no       merge overlapping points below -log10(p) = 3 (default yes; same picture, faster)
#   --width 12 --height 8 --dpi 300   figure size (inches) and resolution
#   --outdir DIR        folder for the outputs of --batch
# Outputs: the figure (.png or .pdf from --out) and <out>_leads.tsv (lead SNPs, 500 kb loci).
# Needs: data.table, ggplot2, ggrepel, patchwork; gzip and awk on the PATH.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

GWS_LOG10P <- -log10(5e-8)
COLORS <- c("1" = "#4b9dba", "0" = "#f19b57", "hl" = "#1a9850",  # odd chromosomes blue, even orange; highlight green
            "lab" = "grey25", "lab_hl" = "#1a9850")  # label text: other loci dark grey, highlighted (new) loci green

# Chromosome lengths (UCSC), so every plot and both panels of a double plot share one x axis
CHR_LEN <- list(
  hg38 = c(248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636,
           138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189, 90338345,
           83257441, 80373285, 58617616, 64444167, 46709983, 50818468, 156040895),
  hg19 = c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022,
           141213431, 135534747, 135006516, 133851895, 115169878, 107349540, 102531392, 90354753,
           81195210, 78077248, 59128983, 63025520, 48129895, 51304566, 155270560)
)

SCRIPT_DIR <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})

DEFAULTS <- list(
  file1 = NA, label1 = NA, file2 = NA, label2 = NA, out = NA, title = "", subtitle = "",
  build = "hg38", ymax = "auto", label_top = "15", label_snps = "", label_short = "no",
  labels = file.path(SCRIPT_DIR, "plot_labels.tsv"), exclude = file.path(SCRIPT_DIR, "plot_exclude.txt"),
  highlight = NA, highlight_label = "highlighted regions",
  min_log10p = "1", thin = "yes", width = "12", height = "8", dpi = "300", batch = NA, outdir = NA
)

usage <- function() {
  lines <- readLines(file.path(SCRIPT_DIR, "manhattan_plots.R"), n = 45)
  cat(sub("^# ?", "", lines[grepl("^#", lines)][-1]), sep = "\n")
}

parse_args <- function(args) {
  o <- list()
  i <- 1
  while (i <= length(args)) {
    k <- args[i]
    if (!startsWith(k, "--")) stop("unexpected argument: ", k, call. = FALSE)
    k <- gsub("-", "_", sub("^--", "", k))
    if (k %in% c("help", "h")) { o$help <- TRUE; i <- i + 1; next }
    if (!k %in% names(DEFAULTS)) stop("unknown option --", gsub("_", "-", k), call. = FALSE)
    if (i == length(args)) stop("missing value for --", gsub("_", "-", k), call. = FALSE)
    o[[k]] <- args[i + 1]
    i <- i + 2
  }
  o
}

# ---------------------------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------------------------
pick <- function(h, cands) {
  x <- cands[cands %in% h]
  if (length(x)) x[1] else NA_character_
}

POS_COLS <- list(
  hg38 = list(chr = c("CHR_hg38", "CHROM"), pos = c("POS_hg38", "GENPOS")),
  hg19 = list(chr = c("CHR", "Chrosome", "Chromosome", "CHROM"), pos = c("POS", "Position", "pos_hg19", "POS_hg19"))
)

# Fast reader: awk keeps SNP, CHR, BP, -log10(p) and rsID for points with -log10(p) >= min_lp.
# P values are converted from their text, so values below 1e-308 (e.g. 1e-400) stay exact. A P of exactly 0 (METAL
# writes 0 when P < ~1e-308) is recomputed from the Zscore column if there is one (normal tail, Mills ratio).
AWK_PROG <- '
BEGIN { OFS = "\t" }
NR == 1 { next }
{
  if (c > 0) { ch = $c; bp = $q } else { split($s, a, ":"); ch = a[1]; bp = a[2] }
  sub(/^chr/, "", ch)
  if (ch == "X") ch = "23"
  if (ch !~ /^[0-9]+$/ || bp !~ /^[0-9]+$/) { nopos++; next }
  v = $k
  if (islog) { if (v !~ /^[0-9.eE+-]+$/) next; lp = v + 0 }
  else if (v ~ /^[0-9.]+[eE][-+]?[0-9]+$/) { split(v, e, /[eE]/); if (e[1] + 0 <= 0) next; lp = -(log(e[1] + 0) / log(10) + e[2]) }
  else if (v ~ /^[0-9.]+$/) {
    if (v + 0 <= 0) {
      if (zc == 0) next
      zz = $zc + 0; if (zz < 0) zz = -zz; if (zz < 30) next
      lp = (zz * zz / 2 + log(zz) + 0.5 * log(2 * 3.141592653589793) - log(2)) / log(10); pzero++
    } else lp = -log(v + 0) / log(10)
  }
  else next
  if (lp >= minlp) print $s, ch, bp, lp, (r > 0 ? $r : ".")
}
END {
  if (nopos) printf "  note: %d rows without a position (or not on chr1-22/X) were skipped\\n", nopos > "/dev/stderr"
  if (pzero) printf "  note: %d rows with P = 0: -log10(p) computed from the Zscore\\n", pzero > "/dev/stderr"
}'

read_gwas <- function(path, build, min_lp, thin) {
  if (!file.exists(path)) stop("file not found: ", path, call. = FALSE)
  h <- strsplit(trimws(system(paste("gzip -dcf", shQuote(path), "2>/dev/null | head -n 1"), intern = TRUE)), "[ \t]+")[[1]]
  snp <- pick(h, c("MarkerName", "SNP_ID", "ID", "SNP"))
  rsid <- pick(h, c("rsid", "RSID", "rsID"))
  logp <- pick(h, "LOG10P")
  p <- pick(h, c("P-value", "PValue", "P", "pval"))
  if (is.na(snp) || (is.na(logp) && is.na(p)))
    stop("cannot find SNP and P columns in ", path, "\n  header: ", paste(h, collapse = " "), call. = FALSE)
  used <- build
  chr <- pick(h, POS_COLS[[build]]$chr)
  pos <- pick(h, POS_COLS[[build]]$pos)
  if (is.na(chr) || is.na(pos)) {
    other <- setdiff(names(POS_COLS), build)
    chr <- pick(h, POS_COLS[[other]]$chr)
    pos <- pick(h, POS_COLS[[other]]$pos)
    used <- if (!is.na(chr) && !is.na(pos)) other else "ID"
    if (used == "ID") {  # only if the IDs really are chr:pos:... (not rsIDs)
      first <- system(paste("gzip -dcf", shQuote(path), "2>/dev/null | head -n 1001 | tail -n 1000"), intern = TRUE)
      ids <- vapply(strsplit(trimws(first), "[ \t]+"), `[`, "", match(snp, h))
      if (mean(grepl("^(chr)?([0-9]+|X):[0-9]+", ids)) < 0.9)
        stop(basename(path), " has no position columns and its IDs are not chr:pos (e.g. ", ids[1],
             "). Use the post_meta_qc.py output (run with --pos-file), which has CHR/POS and CHR_hg38/POS_hg38.",
             call. = FALSE)
    }
    message("  note: no ", build, " positions in ", basename(path), "; using ",
            if (used == "ID") "chr:pos from the SNP ID" else paste(used, "positions"))
  }
  idx <- function(x) if (is.na(x)) 0L else match(x, h)
  zcol <- pick(h, c("Zscore", "Z"))
  vars <- sprintf("-v s=%d -v c=%d -v q=%d -v r=%d -v zc=%d -v k=%d -v islog=%d -v minlp=%s",
                  idx(snp), idx(chr), idx(pos), idx(rsid), idx(zcol), if (is.na(logp)) idx(p) else idx(logp),
                  as.integer(!is.na(logp)), format(min_lp))
  cmd <- paste("gzip -dcf", shQuote(path), "| awk", vars, shQuote(AWK_PROG))
  t0 <- Sys.time()
  d <- fread(cmd = cmd, sep = "\t", header = FALSE, col.names = c("SNP", "CHR", "BP", "LOG10P", "RSID"),
             colClasses = c("character", "integer", "integer", "numeric", "character"), showProgress = FALSE)
  if (!nrow(d)) {
    stop("no plottable rows in ", path, if (used == "ID") " (the IDs carry no positions; use the post_meta_qc.py output)" else "",
         call. = FALSE)
  }
  n_read <- nrow(d)
  if (thin) {  # merge points that overlap on screen; strong signals are never touched
    d[, `:=`(bin = BP %/% 50000L, lb = round(LOG10P, 2))]
    d <- rbind(unique(d[LOG10P < 3], by = c("CHR", "bin", "lb")), d[LOG10P >= 3])
    d[, c("bin", "lb") := NULL]
  }
  message(sprintf("  read %s: %s points with -log10(p) >= %s (%s plotted), positions %s, %.0f s",
                  basename(path), format(n_read, big.mark = ","), min_lp, format(nrow(d), big.mark = ","),
                  used, as.numeric(Sys.time() - t0, units = "secs")))
  list(data = d, build = used)
}

read_labels <- function(path) {
  if (is.na(path) || !nzchar(path) || !file.exists(path)) return(character())
  l <- fread(path, sep = "\t", colClasses = "character", header = TRUE)
  setNames(l$label, trimws(l$SNP))
}

read_highlight <- function(path) {
  if (is.na(path) || !nzchar(path)) return(data.table(CHR = integer(), start = numeric(), end = numeric()))
  if (!file.exists(path)) stop("highlight file not found: ", path, call. = FALSE)
  h <- fread(path, sep = "\t", colClasses = list(character = "CHR"))
  if (!all(c("CHR", "start", "end") %in% names(h))) stop("highlight file needs CHR, start, end columns", call. = FALSE)
  h[, CHR := sub("^chr", "", CHR)][CHR == "X", CHR := "23"]
  h[, .(CHR = as.integer(CHR), start = as.numeric(start), end = as.numeric(end))]
}

read_exclude <- function(path) {
  if (is.na(path) || !nzchar(path) || !file.exists(path)) return(character())
  x <- trimws(readLines(path, warn = FALSE))
  unique(x[nzchar(x) & !startsWith(x, "#")])
}

# ---------------------------------------------------------------------------------------------
# Lead SNPs and labels
# ---------------------------------------------------------------------------------------------
find_leads <- function(d, window_kb = 500) {
  hits <- d[LOG10P > GWS_LOG10P]
  if (!nrow(hits)) return(hits)
  setorder(hits, CHR, BP)
  hits[, locus := cumsum(c(TRUE, diff(CHR) != 0L | diff(BP) > window_kb * 1000))]
  leads <- hits[hits[, .I[which.max(LOG10P)], by = locus]$V1]
  leads[, locus := NULL][order(-LOG10P)]
}

# P as text from -log10(p), exact also below 1e-308 (where 10^-x is 0)
p_text <- function(lp) {
  e <- ceiling(lp)
  ifelse(lp < 4, sprintf("%.3g", 10^-lp), paste0(sprintf("%.3g", 10^(e - lp)), "e-", e))
}

label_text <- function(snp, rsid, labmap) {
  out <- unname(labmap[snp])
  miss <- is.na(out) & rsid != "."
  out[miss] <- unname(labmap[rsid[miss]])
  still <- is.na(out)
  out[still] <- ifelse(rsid[still] != ".", rsid[still], snp[still])
  out
}

pick_labels <- function(d, leads, top, force, labmap) {
  sel <- head(leads, top)
  if (length(force)) {
    f <- d[SNP %in% force | RSID %in% force][order(-LOG10P)]
    sel <- unique(rbind(sel, f[!duplicated(SNP)]), by = "SNP")
  }
  if (nrow(sel)) sel[, text := label_text(SNP, RSID, labmap)]
  sel
}

# ---------------------------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------------------------
theme_manhattan <- theme_minimal() +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.ticks.y = element_line(color = "black"),
    panel.border = element_blank(),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, face = "italic", hjust = 0.5),
    plot.margin = margin(t = 5, r = 10, b = 5, l = 10)
  )

axis_table <- function(build) {
  len <- CHR_LEN[[if (build %in% names(CHR_LEN)) build else "hg38"]]
  off <- c(0, cumsum(as.numeric(len))[-length(len)])
  data.table(CHR = seq_along(len), off = off, center = off + len / 2,
             lab = c(as.character(1:22), "X"))
}

panel <- function(d, lab, ax, cutoff, top_y, down, ylab, show_x, hl) {
  place <- function(x) {
    x <- merge(x, ax[, .(CHR, off)], by = "CHR")
    x[, `:=`(x = BP + off, is_trunc = !is.null(cutoff) & LOG10P > if (is.null(cutoff)) Inf else cutoff)]
    x[, y := if (is.null(cutoff)) LOG10P else pmin(LOG10P, cutoff)]
    x
  }
  d <- place(d)
  d[, col := as.character(CHR %% 2)]
  for (i in seq_len(nrow(hl))) d[CHR == hl$CHR[i] & BP >= hl$start[i] & BP <= hl$end[i], col := "hl"]
  lab <- if (nrow(lab)) place(lab) else lab
  if (nrow(lab)) lab[, show := ifelse(is_trunc, sprintf("%s\n(-log10P=%.1f)", text, LOG10P), text)]
  if (nrow(lab)) {  # labels of loci in a highlighted region (new loci) are drawn in the highlight colour
    lab[, lcol := "lab"]
    for (i in seq_len(nrow(hl))) lab[CHR == hl$CHR[i] & BP >= hl$start[i] & BP <= hl$end[i], lcol := "lab_hl"]
  }
  present <- ax[CHR %in% unique(d$CHR)]

  p <- ggplot(d, aes(x = x, y = y)) +
    geom_point(data = d[is_trunc == FALSE & col != "hl"], aes(color = col), alpha = 0.75, size = 0.9) +
    geom_point(data = d[is_trunc == TRUE & col != "hl"], aes(color = col), shape = 17, size = 2) +
    geom_point(data = d[is_trunc == FALSE & col == "hl"], aes(color = col), alpha = 0.9, size = 1.4) +
    geom_point(data = d[is_trunc == TRUE & col == "hl"], aes(color = col), shape = 17, size = 2.4) +
    scale_color_manual(values = COLORS) +
    geom_hline(yintercept = GWS_LOG10P, color = "red", linetype = "dashed", linewidth = 0.4) +
    scale_x_continuous(breaks = present$center, labels = present$lab, expand = c(0.005, 0)) +
    labs(y = ylab, x = if (show_x) "Chromosome" else NULL) +
    theme_manhattan
  if (nrow(lab)) {
    p <- p +
      geom_point(data = lab[is_trunc == FALSE], color = "red", size = 1.2) +
      geom_point(data = lab[is_trunc == TRUE], color = "red", shape = 17, size = 2.2) +
      geom_label_repel(  # small nudge on a truncated axis, so labels of capped points stay inside it
        data = lab, aes(label = show, color = lcol),
        nudge_y = (if (is.null(cutoff)) 5 else 2) * (if (down) -1 else 1), direction = "both",
        segment.size = 0.2, box.padding = 0.6, min.segment.length = 0, size = 3,
        ylim = if (down) c(NA, -(GWS_LOG10P + 1.7)) else c(GWS_LOG10P + 1.7, NA),
        max.overlaps = Inf, seed = 1
      )
  }
  if (is.null(cutoff)) {
    lim <- c(0, top_y)
    br <- waiver()
    br_lab <- waiver()
  } else {
    lim <- c(0, cutoff + 3)
    br <- pretty(c(0, cutoff))
    br <- unique(c(br[br < cutoff], cutoff))
    br_lab <- c(head(br, -1), paste0("≥", cutoff))
  }
  p <- p + if (down) {
    scale_y_reverse(expand = c(0, 0), limits = rev(lim), breaks = br, labels = br_lab)
  } else {
    scale_y_continuous(expand = c(0, 0), limits = lim, breaks = br, labels = br_lab)
  }
  if (!show_x) p <- p + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.line.x = element_blank())
  p
}

make_plot <- function(o, cache, labmap, excl) {
  files <- Filter(function(f) !is.na(f) && nzchar(f), c(o$file1, o$file2))
  if (!length(files) || is.na(o$out) || !nzchar(o$out)) stop("each plot needs file1 and out", call. = FALSE)
  out <- if (!is.na(o$outdir) && nzchar(o$outdir) && !grepl("^/", o$out)) file.path(o$outdir, o$out) else o$out
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  message("Plot: ", out)
  build <- o$build
  if (!build %in% names(CHR_LEN)) stop("--build must be hg38 or hg19", call. = FALSE)
  min_lp <- as.numeric(o$min_log10p)
  thin <- tolower(o$thin) %in% c("yes", "true", "1")

  panels <- lapply(seq_along(files), function(i) {
    key <- paste(files[i], build, min_lp, thin, sep = "|")
    if (is.null(cache[[key]])) cache[[key]] <- read_gwas(files[i], build, min_lp, thin)
    g <- cache[[key]]
    d <- if (length(excl)) g$data[!(SNP %in% excl | RSID %in% excl)] else g$data
    lbl <- c(o$label1, o$label2)[i]
    list(d = d, build = g$build, label = if (is.na(lbl) || !nzchar(lbl)) basename(files[i]) else lbl)
  })
  builds <- unique(vapply(panels, `[[`, "", "build"))
  if (length(setdiff(builds, build))) message("  note: positions used: ", paste(builds, collapse = ", "))

  max_lp <- max(vapply(panels, function(p) max(p$d$LOG10P), 0))
  cutoff <- switch(tolower(o$ymax),
                   auto = if (max_lp > 60) 50 else NULL,
                   none = NULL,
                   as.numeric(o$ymax))
  if (!is.null(cutoff) && max_lp <= cutoff) cutoff <- NULL
  top_y <- max_lp + 10
  force <- trimws(strsplit(o$label_snps, ",")[[1]])
  force <- force[nzchar(force)]
  ax <- axis_table(build)
  hl <- read_highlight(o$highlight)
  double <- length(panels) == 2

  leads_all <- list()
  plots <- lapply(seq_along(panels), function(i) {
    pn <- panels[[i]]
    leads <- find_leads(pn$d)
    lab <- pick_labels(pn$d, leads, as.integer(o$label_top), force, labmap)
    if (nrow(lab) && tolower(o$label_short) %in% c("yes", "1", "true")) lab[, text := sub(" \\(.*\\)$", "", text)]  # gene only
    if (nrow(leads)) {
      leads[, `:=`(label = label_text(SNP, RSID, labmap), P = p_text(LOG10P), panel = pn$label)]
      leads_all[[i]] <<- leads
    }
    message(sprintf("  %s: %d lead SNPs (500 kb loci), %d labelled", pn$label, nrow(leads), nrow(lab)))
    ylab <- if (double) bquote(atop(.(pn$label), -log[10](p))) else expression(-log[10](p))
    panel(pn$d, lab, ax, cutoff, top_y, down = (i == 2), ylab = ylab, show_x = (!double || i == 2), hl = hl)
  })

  trunc_note <- NULL
  if (!is.null(cutoff)) {
    over <- unlist(lapply(seq_along(panels), function(i) {
      l <- leads_all[i][[1]]
      if (is.null(l)) character() else l[LOG10P > cutoff, label]
    }))
    trunc_note <- paste0("Truncated at -log10(p) = ", cutoff,
                         if (length(over)) paste0("; above: ", paste(unique(over), collapse = ", ")) else "")
  }
  title <- if (nzchar(o$title)) o$title else if (!double) panels[[1]]$label else paste(panels[[1]]$label, "vs", panels[[2]]$label)
  subtitle <- paste(c(if (nzchar(o$subtitle)) o$subtitle, trunc_note), collapse = "\n")
  caption <- paste0("Dashed line: p = 5e-8. Positions: ", paste(builds, collapse = "/"), ".",
                    if (nrow(hl)) paste0(" Green: ", o$highlight_label, " (", nrow(hl), ").") else "")

  fig <- if (double) {
    (plots[[1]] / plots[[2]]) + plot_annotation(
      title = title, subtitle = if (nzchar(subtitle)) subtitle else NULL, caption = caption,
      theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
                    plot.subtitle = element_text(size = 12, face = "italic", hjust = 0.5)))
  } else {
    plots[[1]] + labs(title = title, subtitle = if (nzchar(subtitle)) subtitle else NULL, caption = caption)
  }

  dev <- if (grepl("\\.png$", out, ignore.case = TRUE) && isTRUE(capabilities("cairo"))) list(type = "cairo") else list()
  do.call(ggsave, c(list(filename = out, plot = fig, width = as.numeric(o$width), height = as.numeric(o$height),
                         units = "in", dpi = as.numeric(o$dpi), bg = "white"), dev))
  leads_out <- rbindlist(leads_all, fill = TRUE)
  lead_file <- sub("\\.[^.]+$", "_leads.tsv", out)
  if (nrow(leads_out)) {
    fwrite(leads_out[, .(panel, SNP, RSID, label, CHR, BP, LOG10P, P)], lead_file, sep = "\t")
  } else {
    fwrite(data.table(panel = character(), SNP = character()), lead_file, sep = "\t")
  }
  message("  wrote ", out, " and ", basename(lead_file))
}

# ---------------------------------------------------------------------------------------------
main <- function() {
  cli <- parse_args(commandArgs(trailingOnly = TRUE))
  if (isTRUE(cli$help) || !length(cli)) { usage(); quit(status = 0) }
  base <- modifyList(DEFAULTS, cli)
  labmap <- read_labels(base$labels)
  excl <- read_exclude(base$exclude)
  cache <- new.env()

  if (!is.na(base$batch)) {
    lines <- readLines(base$batch, warn = FALSE)
    lines <- lines[nzchar(trimws(lines)) & !grepl("^\\s*#", lines)]
    rows <- fread(text = paste(lines, collapse = "\n"), sep = "\t", colClasses = "character", na.strings = "", header = TRUE)
    unknown <- setdiff(names(rows), names(DEFAULTS))
    if (length(unknown)) stop("unknown batch columns: ", paste(unknown, collapse = ", "), call. = FALSE)
    n_ok <- 0
    for (i in seq_len(nrow(rows))) {
      row <- as.list(rows[i])
      row <- row[!is.na(unlist(row)) & nzchar(unlist(row))]
      res <- tryCatch({ make_plot(modifyList(base, row), cache, labmap, excl); TRUE },
                      error = function(e) { message("  ERROR (row ", i, "): ", conditionMessage(e)); FALSE })
      n_ok <- n_ok + res
    }
    message(sprintf("Done: %d of %d plots written.", n_ok, nrow(rows)))
    if (n_ok < nrow(rows)) quit(status = 1)
  } else {
    make_plot(base, cache, labmap, excl)
  }
}

main()
