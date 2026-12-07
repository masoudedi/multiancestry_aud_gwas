# E02. Zeisel 2018 (mouse nervous system, 10x; Bioconductor scRNAseq 2.6.0 copy, EH4706-4708):
# mean UMI per cell for each level-4 class (TaxonomyRank4, "39 broad cell types") and each level-5 cluster
# (ClusterName, 265; clusters with < 20 cells dropped later, as in PGC-MDD 2025 / Bryois 2020).
# Mean of raw UMI counts per cell type; normalisation to TPM-like totals happens in e03 (after the gene filter).
#   Rscript e02_zeisel_aggregate.R <resource dir> <out dir>
suppressMessages({library(Matrix); library(S4Vectors)})
a <- commandArgs(TRUE); res <- a[1]; out <- a[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
counts <- readRDS(file.path(res, "EH4706_counts.rds"))
rowd <- readRDS(file.path(res, "EH4707_rowdata.rds"))
cold <- readRDS(file.path(res, "EH4708_coldata.rds"))
cat("counts", dim(counts), "class", class(counts), "\n")
cat("rowData cols:", paste(colnames(rowd), collapse = ", "), "\n")
cat("colData cols:", paste(head(colnames(cold), 60), collapse = ", "), "\n")
stopifnot(ncol(counts) == nrow(cold))
genes <- if (!is.null(rownames(counts))) rownames(counts) else rownames(rowd)
for (lv in c("TaxonomyRank4", "ClusterName")) {
  g <- as.character(cold[[lv]])
  f <- factor(g)
  # cells x types indicator, then genes x types sums / n cells
  ind <- sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)))
  s <- as.matrix(counts %*% ind)
  n <- tabulate(as.integer(f), nlevels(f))
  m <- sweep(s, 2, n, "/")
  colnames(m) <- levels(f); rownames(m) <- genes
  write.table(data.frame(gene = genes, m, check.names = FALSE), gzfile(file.path(out, paste0("zeisel2018_", lv, "_mean.tsv.gz"))),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(celltype = levels(f), n_cells = n), file.path(out, paste0("zeisel2018_", lv, "_ncells.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat(lv, ":", nlevels(f), "types; cells per type min", min(n), "; types with < 20 cells:", sum(n < 20), "\n")
}
# level-5 cluster -> level-4 class and description, for labels
keep <- intersect(c("ClusterName", "TaxonomyRank1", "TaxonomyRank2", "TaxonomyRank3", "TaxonomyRank4", "Description", "Region", "Neurotransmitter", "Tissue"), colnames(cold))
lab <- unique(as.data.frame(cold[, keep]))
lab <- lab[!duplicated(lab$ClusterName), ]
write.table(lab, file.path(out, "zeisel2018_cluster_labels.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("done\n")
# gene symbols for the Ensembl mouse accessions (row names of the mean tables)
write.table(data.frame(accession = rowd$Accession, symbol = rowd$Gene), file.path(out, "zeisel2018_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
