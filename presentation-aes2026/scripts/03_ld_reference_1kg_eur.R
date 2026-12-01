# LD reference for LDpred2 from 1000 Genomes EUR (503 samples, hg19 plink at /path/to/reference/magma/g1000_eur), restricted to the HapMap3+ variants, per chromosome, as the LDpred2 tutorial does with 1000G.
suppressPackageStartupMessages({library(bigsnpr); library(data.table)})
NCORES <- 14; OUTD <- "/path/to/reference/prs_ld/ld1kg_eur"; dir.create(OUTD, showWarnings = FALSE, recursive = TRUE); TMP <- "/path/to/scratch/ld1kg"; dir.create(TMP, showWarnings = FALSE, recursive = TRUE)
map <- readRDS("/path/to/reference/prs_ld/map_hm3_plus.rds")
bed <- "/path/to/reference/magma/g1000_eur/g1000_eur.bed"; bim <- fread(sub("bed$", "bim", bed), header = FALSE); keep <- which(bim$V2 %in% map$rsid & bim$V1 %in% 1:22)
cat("1KG EUR variants", nrow(bim), "; in HapMap3+ map:", length(keep), "\n")
rds <- file.path(TMP, "g1000_eur_hm3.rds"); if (!file.exists(rds)) snp_readBed2(bed, backingfile = sub("\\.rds$", "", rds), ind.col = keep, ncores = NCORES)
obj <- snp_attach(rds); G <- obj$genotypes; CHR <- obj$map$chromosome; POS <- obj$map$physical.pos; RS <- obj$map$marker.ID
# impute the few missing genotypes (1000G phase 3 is essentially complete)
G2 <- snp_fastImputeSimple(G, method = "mean2", ncores = NCORES)
POS2 <- snp_asGeneticPos(CHR, POS, dir = TMP, ncores = NCORES)   # downloads the 1000G OMNI genetic maps (hg19) once
map_ld <- list()
for (chr in 1:22) { ind.chr <- which(CHR == chr); cat(sprintf("chr %d: %d variants\n", chr, length(ind.chr)))
  corr0 <- snp_cor(G2, ind.col = ind.chr, size = 3 / 1000, infos.pos = POS2[ind.chr], ncores = NCORES)
  saveRDS(corr0, file.path(OUTD, sprintf("LD_chr%d.rds", chr))); map_ld[[chr]] <- data.frame(chr = chr, pos = POS[ind.chr], rsid = RS[ind.chr], a0 = obj$map$allele2[ind.chr], a1 = obj$map$allele1[ind.chr], ind = seq_along(ind.chr)) }
saveRDS(do.call(rbind, map_ld), file.path(OUTD, "map_ld1kg.rds")); cat("done\n")
