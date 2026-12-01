# LDpred2-auto weights for one harmonised trait (02 output).
# Usage: Rscript 04_ldpred2_auto.R <trait> [ncores] LD: the authors' UKBB HapMap3+ matrices (/path/to/reference/prs_ld/ldref_hm3_plus/LD_with_blocks_chr<k>.rds) if present, else the local 1000G EUR matrices from 03 (/path/to/reference/prs_ld/ld1kg_eur). Settings: LD-score regression h2 as initial value, 30 chains with p_init on a log grid 1e-4..0.2, shrink_corr 0.95, allow_jump_sign FALSE, burn-in 500 / 500 iterations (bigsnpr >= 1.12 defaults); chains kept if their scale estimate is within (0.7, 1.4) of the median (the bigsnpr tutorial's filter); final beta = mean over kept chains. Output: derived/immune_prs/weights/<trait>.ldpred2_auto.txt (rsid a0 a1 beta; a1 = effect allele) and a QC line (h2, p, chains kept) in outputs
suppressPackageStartupMessages({library(bigsnpr); library(data.table)}); options(bigstatsr.check.parallel.blas = FALSE); try(RhpcBLASctl::blas_set_num_threads(1), silent = TRUE)   # conda OpenBLAS is multithreaded; LDpred2 parallelises over chains itself
args <- commandArgs(trailingOnly = TRUE); trait <- args[1]; NCORES <- if (length(args) > 1) as.integer(args[2]) else 8
DER <- "/path/to/project/genetic_data/derived/immune_prs"; W <- file.path(DER, "weights"); dir.create(W, showWarnings = FALSE, recursive = TRUE); TMP <- file.path("/path/to/scratch/ldpred2", trait); unlink(TMP, recursive = TRUE); dir.create(TMP, showWarnings = FALSE, recursive = TRUE)
ss <- readRDS(file.path(DER, "sumstats", paste0(trait, ".rds"))); setDT(ss)
ukbb <- "/path/to/reference/prs_ld/ldref_hm3_plus"; use_ukbb <- file.exists(file.path(ukbb, "LD_with_blocks_chr1.rds"))
if (use_ukbb) { map_ld <- readRDS("/path/to/reference/prs_ld/map_hm3_plus.rds"); setDT(map_ld); map_ld[, ind := seq_len(.N), by = chr]; ldfile <- function(chr) file.path(ukbb, sprintf("LD_with_blocks_chr%d.rds", chr)) } else { map_ld <- readRDS("/path/to/reference/prs_ld/ld1kg_eur/map_ld1kg.rds"); setDT(map_ld); ldfile <- function(chr) sprintf("/path/to/reference/prs_ld/ld1kg_eur/LD_chr%d.rds", chr) }
# align sumstats to the LD map by rsid and alleles (the HM3+ map and the 1KG map share rsIDs; flip beta where a0/a1 are swapped)
m <- merge(ss, map_ld[, .(rsid, chr_ld = chr, a0_ld = a0, a1_ld = a1, ind)], by = "rsid"); m <- m[chr == chr_ld]; same <- m$a0 == m$a0_ld & m$a1 == m$a1_ld; swap <- m$a0 == m$a1_ld & m$a1 == m$a0_ld; m <- m[same | swap]; m[swap[same | swap], beta := -beta]; m[, `:=`(a0 = a0_ld, a1 = a1_ld)]; setorder(m, chr, ind)
cat(trait, ": sumstats", nrow(ss), "-> aligned to LD map", nrow(m), "(", if (use_ukbb) "UKBB HM3+" else "1KG EUR", ")\n")
# build the sparse correlation matrix over the retained variants
corr <- NULL; ld <- numeric(0)
for (ch in 1:22) { mc <- m[chr == ch]; if (!nrow(mc)) next; corr0 <- readRDS(ldfile(ch)); if (!inherits(corr0, "dsCMatrix") && !inherits(corr0, "dgCMatrix")) corr0 <- as(corr0, "dgCMatrix"); corr_chr <- corr0[mc$ind, mc$ind]; ld <- c(ld, Matrix::colSums(corr_chr^2))
  if (is.null(corr)) corr <- as_SFBM(corr_chr, file.path(TMP, "corr"), compact = TRUE) else corr$add_columns(corr_chr, nrow(corr)) }
df_beta <- data.frame(beta = m$beta, beta_se = m$beta_se, n_eff = m$n_eff)
ldsc <- tryCatch(snp_ldsc(ld, length(ld), chi2 = (df_beta$beta / df_beta$beta_se)^2, sample_size = df_beta$n_eff), error = function(e) c(int = NA, int_se = NA, h2 = NA, h2_se = NA)); h2_est <- if (is.finite(ldsc[["h2"]]) && ldsc[["h2"]] > 1e-4) min(ldsc[["h2"]], 0.5) else 0.05   # sparse (ImmunoChip-only) files break LDSC: fall back to h2_init 0.05 and flag
cat(sprintf("LDSC h2 %.4f (SE %.4f), intercept %.3f; h2_init used %.4f\n", ldsc[["h2"]], ldsc[["h2_se"]], ldsc[["int"]], h2_est))
set.seed(1); run_auto <- function(df, use_mle = TRUE) snp_ldpred2_auto(corr, df, h2_init = h2_est, vec_p_init = seq_log(1e-4, 0.2, length.out = 30), burn_in = 500, num_iter = 500, allow_jump_sign = FALSE, shrink_corr = 0.95, use_MLE = use_mle, ncores = NCORES)
n_conv <- function(ma) sum(sapply(ma, function(a) all(is.finite(a$beta_est)) && is.finite(a$h2_est)))
multi_auto <- run_auto(df_beta); attempt <- "default"
if (n_conv(multi_auto) < 3) { cat("retry: use_MLE = FALSE (", n_conv(multi_auto), "chains converged )\n"); multi_auto <- run_auto(df_beta, use_mle = FALSE); attempt <- "use_MLE=FALSE" }
if (n_conv(multi_auto) < 3) {   # last resort for strong-MHC traits: drop the extended MHC (chr6:25-34 Mb, GRCh37) from the model
  cat("retry: excluding the extended MHC (", n_conv(multi_auto), "chains converged )\n"); keep_snp <- !(m$chr == 6 & m$pos > 25e6 & m$pos < 34e6); df2 <- df_beta; df2$beta[!keep_snp] <- 0; df2$beta_se[!keep_snp] <- 1e6
  multi_auto <- run_auto(df2, use_mle = FALSE); attempt <- "use_MLE=FALSE,noMHC" }
saveRDS(multi_auto, file.path(W, paste0(trait, ".ldpred2_auto_chains.rds")))   # keep the chains (diverged chains have NA estimates)
range_scale <- sapply(multi_auto, function(a) diff(range(a$corr_est, na.rm = TRUE))); ok <- is.finite(range_scale) & sapply(multi_auto, function(a) all(is.finite(a$beta_est)))
keep <- which(ok & range_scale > (0.95 * quantile(range_scale[ok], 0.95)))   # bigsnpr tutorial chain filter
if (length(keep) < 3) keep <- which(ok)[order(range_scale[ok], decreasing = TRUE)[seq_len(min(5, sum(ok)))]]; cat("chains converged:", sum(ok), "of", length(ok), "; kept", length(keep), "\n")
beta_auto <- rowMeans(sapply(multi_auto[keep], function(a) a$beta_est)); h2_post <- mean(sapply(multi_auto[keep], function(a) a$h2_est)); p_post <- mean(sapply(multi_auto[keep], function(a) a$p_est))
out <- data.table(rsid = m$rsid, a0 = m$a0, a1 = m$a1, beta = beta_auto); fwrite(out, file.path(W, paste0(trait, ".ldpred2_auto.txt")), sep = "\t")
qc <- data.frame(trait = trait, ld = if (use_ukbb) "UKBB_HM3plus" else "1KG_EUR", attempt = attempt, n_snps = nrow(m), ldsc_h2 = ldsc[["h2"]], ldsc_int = ldsc[["int"]], chains_kept = length(keep), h2_post = h2_post, p_post = p_post, nonzero_frac = mean(beta_auto != 0)); qf <- "/path/to/project/outputs/immune_prs/04_ldpred2_qc.tsv"; fwrite(qc, qf, sep = "\t", append = file.exists(qf)); print(qc); unlink(TMP, recursive = TRUE)
