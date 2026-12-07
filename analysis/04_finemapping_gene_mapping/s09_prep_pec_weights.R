# S9 input: PsychENCODE DLPFC FUSION weights (Gandal et al. 2018; resource.psychencode.org PEC_TWAS_weights) made usable
# with a 1000 Genomes EUR LD reference. The released .wgt.RDat files name SNPs chr:pos (hg19) and come without a .pos
# file. Each file is rewritten with rsIDs (matched to the reference on chromosome, hg19 position and alleles, either
# orientation; unmatched SNPs dropped) and PEC_TWAS_weights_rsid.pos is written with gene coordinates (hg19).
#
#   Rscript s09_prep_pec_weights.R <weights dir> <LD reference prefix> <gene map> <out dir>
#
# The LD reference must be dense (all 1000G SNPs), because the PsychENCODE models use 1000G-imputed SNPs: the MAGMA
# 1000G EUR reference split by chromosome, which is then also the panel's FUSION --ref_ld_chr.
args <- commandArgs(trailingOnly = TRUE)
wdir <- args[1]; ldref <- args[2]; gmap <- args[3]; out <- args[4]
suppressMessages(library(data.table))
dir.create(file.path(out, "PEC_TWAS_weights_rsid"), recursive = TRUE, showWarnings = FALSE)

bim <- rbindlist(lapply(1:22, function(c) fread(sprintf("%s%d.bim", ldref, c),
                                                header = FALSE, col.names = c("CHR", "RSID", "CM", "BP", "A1", "A2"))))
bim[, key := paste0(CHR, ":", BP)]
bim <- bim[!duplicated(key)]
setkey(bim, key)
gm <- fread(gmap)[, .(ID = Ensgid, CHR = Chrom_hg19, P0 = Start_hg19, P1 = End_hg19)]

files <- list.files(wdir, pattern = "\\.wgt\\.RDat$")
pos <- vector("list", length(files))
kept <- dropped <- 0
for (i in seq_along(files)) {
  load(file.path(wdir, files[i]))   # snps, wgt.matrix, cv.performance, hsq, hsq.pv, N.tot
  m <- bim[J(as.character(snps$V2))]
  ok <- !is.na(m$RSID) & ((m$A1 == snps$V5 & m$A2 == snps$V6) | (m$A1 == snps$V6 & m$A2 == snps$V5))
  kept <- kept + sum(ok); dropped <- dropped + sum(!ok)
  if (sum(ok) == 0) next
  snps <- snps[ok, ]; snps$V2 <- m$RSID[ok]
  wgt.matrix <- wgt.matrix[ok, , drop = FALSE]; rownames(wgt.matrix) <- snps$V2
  save(snps, wgt.matrix, cv.performance, hsq, hsq.pv, N.tot,
       file = file.path(out, "PEC_TWAS_weights_rsid", files[i]))
  id <- sub("\\.wgt\\.RDat$", "", files[i])
  pos[[i]] <- data.table(WGT = file.path("PEC_TWAS_weights_rsid", files[i]), ID = id)
}
pos <- merge(rbindlist(pos), gm, by = "ID", all.x = TRUE)
miss <- pos[is.na(CHR)]
pos <- pos[!is.na(CHR) & CHR %in% as.character(1:22)]
fwrite(pos[, .(PANEL = "PsychENCODE_DLPFC", WGT, ID, CHR, P0, P1)], file.path(out, "PEC_TWAS_weights_rsid.pos"), sep = "\t")
cat(sprintf("genes written %d (no hg19 coordinates %d); SNPs kept %d, dropped %d (%.1f%%)\n",
            nrow(pos), nrow(miss), kept, dropped, 100 * dropped / (kept + dropped)))
