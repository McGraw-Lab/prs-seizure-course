# Lassosum weights for one harmonised trait, as in the corrected manuscript run.
# Usage: Rscript 07_lassosum.R <trait> [ncores] Output: derived/immune_prs/weights/<trait>.lassosum.txt (rsid a0 a1 beta) + QC line (lambda, nonzero count)
suppressPackageStartupMessages({library(data.table); library(lassosum); library(parallel)})
args <- commandArgs(trailingOnly = TRUE); trait <- args[1]; NCORES <- if (length(args) > 1) as.integer(args[2]) else 8
DER <- "/path/to/project/genetic_data/derived/immune_prs"; W <- file.path(DER, "weights"); dir.create(W, showWarnings = FALSE, recursive = TRUE)
ss <- readRDS(file.path(DER, "sumstats", paste0(trait, ".rds"))); setDT(ss); ss <- ss[is.finite(p) & p > 0 & is.finite(beta) & is.finite(n_eff) & n_eff > 0]; ss[p < 1e-300, p := 1e-300]
cor <- p2cor(p = ss$p, n = ss$n_eff, sign = ss$beta); keep_c <- is.finite(cor); if (any(!keep_c)) cat("dropping", sum(!keep_c), "SNPs whose per-SNP N is too small for their statistic (p2cor NA)\n"); ss <- ss[keep_c]; cor <- cor[keep_c]; ref <- "/path/to/reference/magma/g1000_eur/g1000_eur"
cl <- makeCluster(NCORES); out <- lassosum.pipeline(cor = cor, chr = ss$chr, pos = ss$pos, A1 = ss$a1, A2 = ss$a0, snp = ss$rsid, ref.bfile = ref, LDblocks = "EUR.hg19", s = 0.2, cluster = cl); stopCluster(cl)
v <- pseudovalidate(out); best <- v$best.s; lam <- v$best.lambda; j <- which(out$lambda == lam); k <- which(out$s == best)
beta <- out$beta[[k]][, j]; keep <- beta != 0; sumstats_used <- out$sumstats
res <- data.table(rsid = sumstats_used$snp, a0 = sumstats_used$A2, a1 = sumstats_used$A1, beta = beta)[keep]
fwrite(res, file.path(W, paste0(trait, ".lassosum.txt")), sep = "\t"); qc <- data.frame(trait = trait, s = best, lambda = lam, n_input = nrow(ss), n_used = nrow(sumstats_used), n_nonzero = sum(keep), pseudoval = max(v$validation.table$value, na.rm = TRUE))
qf <- "/path/to/project/outputs/immune_prs/07_lassosum_qc.tsv"; fwrite(qc, qf, sep = "\t", append = file.exists(qf)); print(qc)
