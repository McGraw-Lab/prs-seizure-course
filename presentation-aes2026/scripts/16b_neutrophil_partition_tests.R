# Partition tests for the neutrophil-count LDpred2-auto PRS using the 16 gene sets.
# Usage: Rscript 16b_neutrophil_partition_tests.R [draws=2000]. Output: outputs/immune_prs/16b_partition.txt, 16b_partition.csv, 16b_null_z.csv
options(bigstatsr.check.parallel.blas = FALSE); suppressPackageStartupMessages({library(data.table); library(survival); library(bigsnpr); library(jsonlite)})
args <- commandArgs(trailingOnly = TRUE); NDRAW <- if (length(args) >= 1) as.integer(args[1]) else 2000; set.seed(16)
SETS_JSON <- if (length(args) >= 2) args[2] else NULL; SUMM_TSV <- if (length(args) >= 3) args[3] else NULL; PREFIX <- if (length(args) >= 4) args[4] else "16b_partition"; GENE_IDX <- if (length(args) >= 5) args[5] else NULL
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); PW <- file.path(DER, "pathway"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, paste0(PREFIX, ".txt")), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
L("=== 16b: neutrophil-count PRS partition tests; gene-matched null draws ", NDRAW, " ===")
# ---- genotype contributions ---------------------------------------------------------------------------------------------------------
ws <- fread(file.path(PW, "weight_snps.tsv"), colClasses = list(character = c("rsid", "chr", "a1_bim", "a2", "a0", "a1_w"))); fam <- fread(paste0(file.path(DER, "target/target_hm3plus"), ".fam"), header = FALSE, colClasses = "character")
key <- fread(file.path(G, "derived/stage2_corrected/g3/cohort_key.tsv"), colClasses = "character"); S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id"))
fam$record_id <- key$record_id[match(fam$V2, key$iid)]; rows <- which(fam$record_id %in% S$record_id); L("target samples ", nrow(fam), "; in EUR analysis set ", length(rows))
CACHE <- "/path/to/scratch/immune_prs_loco/neutrophil_C.rds"
if (file.exists(CACHE)) { C <- readRDS(CACHE); tot <- rowSums(C); L("contribution matrix loaded from cache: ", nrow(C), " x ", ncol(C)) } else {
bk <- file.path("/path/to/scratch/immune_prs_loco", "neutrophil_fbm"); dir.create(dirname(bk), showWarnings = FALSE, recursive = TRUE); if (file.exists(paste0(bk, ".rds"))) file.remove(paste0(bk, ".rds"), paste0(bk, ".bk"))
rds <- snp_readBed2(paste0(file.path(DER, "target/target_hm3plus"), ".bed"), backingfile = bk, ind.row = rows, ind.col = ws$bim_idx, ncores = 8); obj <- snp_attach(rds); Gm <- obj$genotypes
# bigsnpr codes the count of allele2 (.bim column 6, the reference/'A2' allele is counted as 0 copies ... verified empirically below against the plink2 total)
beta <- ws$beta; same <- ws$a1_w == ws$a2; opp <- ws$a1_w == ws$a1_bim; beta[!same & !opp] <- 0; L("effect allele == bim allele2: ", sum(same), "; == bim allele1: ", sum(opp), "; neither: ", sum(!same & !opp))
C <- matrix(0, nrow = length(rows), ncol = nrow(ws)); blk <- split(seq_len(nrow(ws)), ceiling(seq_len(nrow(ws)) / 50000))
for (b in blk) { X <- Gm[, b]; mu <- colMeans(X, na.rm = TRUE); for (j in seq_along(b)) { v <- X[, j]; v[is.na(v)] <- mu[j]; X[, j] <- v }; C[, b] <- X * rep(beta[b], each = nrow(X)) }
# orientation check against plink2 (05): effect allele = a1_w; bigsnpr count is of one bim allele; flip columns where the counted allele is a0 instead of a1_w
tot <- rowSums(C); ss <- fread(file.path(DER, "scores/neutrophil_count.ldpred2_auto.sscore")); sc_col <- setdiff(grep("_SUM$", names(ss), value = TRUE), c("NAMED_ALLELE_DOSAGE_SUM", "ALLELE_CT"))[1]; pl <- ss[[sc_col]][match(fam$V2[rows], as.character(ss$IID))]
r1 <- cor(tot, pl); C2 <- C; C2[, same] <- 2 * rep(beta[same], each = nrow(C)) - C[, same]; C2[, opp] <- -C[, opp]; r2 <- cor(rowSums(C2), pl)  # not used unless r1 is wrong
# determine the counted allele: if bigsnpr counts allele1 (bim col 5), SNPs with a1_w == allele1 are right as is and those with a1_w == allele2 need (2 - count); try both conventions
tryA <- C; tryA[, same] <- 2 * rep(beta[same], each = nrow(C)) - C[, same]; rA <- cor(rowSums(tryA), pl)   # convention: count = allele1 copies
tryB <- C; tryB[, opp] <- 2 * rep(beta[opp], each = nrow(C)) - C[, opp]; rB <- cor(rowSums(tryB), pl)      # convention: count = allele2 copies
L(sprintf("orientation check vs plink2 total: raw r %.4f | assuming bigsnpr counts bim allele1: r %.4f | counts bim allele2: r %.4f", r1, rA, rB))
if (rA >= rB) { C <- tryA; L("using convention: bigsnpr count = bim allele1 copies") } else { C <- tryB; L("using convention: bigsnpr count = bim allele2 copies") }; rm(tryA, tryB, C2); invisible(gc())
tot <- rowSums(C); L(sprintf("reconstructed total vs plink2 05 score: r %.5f (n %d)", cor(tot, pl), length(pl)))
saveRDS(C, CACHE) }
# ---- outcome data -------------------------------------------------------------------------------------------------------------------
rid <- fam$record_id[rows]; cp <- fread(file.path(TR, "modelB_counting_process.csv"), colClasses = list(character = "record_id"))[dr == 1]; cb <- cp[, .(record_id, start, stop, event, surg_tv, onset_young, PC1, PC2)][record_id %in% rid]
source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R"); pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, .(dr, PC1, PC2, surg_tv)])); f <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(f$est, D, f$emax, c(0, 0))
occ <- data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu); occ <- merge(occ, pat[, .(record_id, dr, PC1, PC2)], by = "record_id")[record_id %in% rid]
mb <- match(cb$record_id, rid); mo <- match(occ$record_id, rid)
zB <- function(sc) { z <- as.numeric(scale(sc)); m <- coxph(Surv(start, stop, event) ~ zb + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cbind(cb, zb = z[mb])); co <- summary(m)$coefficients["zb", ]; c(est = unname(co["coef"]), se = unname(co["robust se"]), z = unname(co["z"]), p = unname(co["Pr(>|z|)"])) }
zO <- function(sc) { z <- as.numeric(scale(sc)); m <- glm(frac_O ~ zo + PC1 + PC2 + dr, data = cbind(occ, zo = z[mo]), family = quasibinomial(), weights = fu); co <- summary(m)$coefficients["zo", ]; c(est = unname(co[1]), se = unname(co[2]), z = unname(co[3]), p = unname(co[4])) }
zB2 <- function(sc, comp) { z <- as.numeric(scale(sc)); zc <- as.numeric(scale(comp)); m <- coxph(Surv(start, stop, event) ~ zb + zc + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cbind(cb, zb = z[mb], zc = zc[mb])); co <- summary(m)$coefficients["zb", ]; c(est = unname(co["coef"]), se = unname(co["robust se"]), z = unname(co["z"]), p = unname(co["Pr(>|z|)"])) }
zO2 <- function(sc, comp) { z <- as.numeric(scale(sc)); zc <- as.numeric(scale(comp)); m <- glm(frac_O ~ zo + zc + PC1 + PC2 + dr, data = cbind(occ, zo = z[mo], zc = zc[mo]), family = quasibinomial(), weights = fu); co <- summary(m)$coefficients["zo", ]; c(est = unname(co[1]), se = unname(co[2]), z = unname(co[3]), p = unname(co[4])) }
fmt <- function(lab, r, eff = "HR") sprintf("%-46s %s %.2f (%.2f-%.2f) z %+.2f p %.4f", lab, eff, exp(r["est"]), exp(r["est"] - 1.96 * r["se"]), exp(r["est"] + 1.96 * r["se"]), r["z"], r["p"])
# ---- sets ---------------------------------------------------------------------------------------------------------------------------
sets <- fromJSON(if (is.null(SETS_JSON)) file.path(PW, "neutrophil_set_snps.json") else SETS_JSON); summ <- fread(if (is.null(SUMM_TSV)) file.path(OUT, "16_sets_summary.tsv") else SUMM_TSV); mhc_idx <- fromJSON(file.path(PW, "neutrophil_set_snps.json"))[["MHC_block"]]; sets[["MHC_block"]] <- mhc_idx; mhc <- sets[["MHC_block"]] + 1; s_mhc <- rowSums(C[, mhc]); s_nomhc <- tot - s_mhc
L("\nfull score (MHC included), n Model B ", length(unique(cb$record_id)), " events ", sum(cb$event), "; occupancy n ", nrow(occ)); L("   ", fmt("full score, Model B", zB(tot))); L("   ", fmt("full score, occupancy (all)", zO(tot), "OR")); L("   ", fmt("MHC block alone, Model B", zB(s_mhc))); L("   ", fmt("MHC block alone, occupancy", zO(s_mhc), "OR")); L("   ", fmt("full minus MHC, Model B", zB(s_nomhc)))
gene_snps <- fromJSON(if (is.null(GENE_IDX)) file.path(PW, "gene_snp_index.json") else GENE_IDX); universe <- names(gene_snps); ngen <- length(universe)
res <- list(); nullz <- list()
for (i in seq_len(nrow(summ))) { nm <- summ$set[i]; if (nm == "MHC_block") next; idx <- sets[[nm]] + 1; v <- numeric(ncol(C)); v[idx] <- 1; s_in <- as.numeric(C %*% v); s_comp <- s_nomhc - s_in
  rB <- zB(s_in); rO <- zO(s_in); cB <- zB(s_comp); cO <- zO(s_comp); gB <- zB2(s_in, s_comp); gO <- zO2(s_in, s_comp); r2 <- cor(s_in, tot)^2
  L(sprintf("\n-- %s [%s] genes %d, SNPs %d (%.1f%% of weighted SNPs), r2 with full score %.3f", nm, summ$family[i], summ$genes_with_snps[i], length(idx), 100 * length(idx) / ncol(C), r2))
  L("   ", fmt("in-set alone, Model B", rB)); L("   ", fmt("complement alone, Model B", cB)); L("   ", fmt("in-set given complement, Model B", gB)); L("   ", fmt("in-set alone, occupancy (all)", rO, "OR")); L("   ", fmt("complement alone, occupancy", cO, "OR")); L("   ", fmt("in-set given complement, occupancy", gO, "OR"))
  pB <- pO <- NA; if (summ$family[i] %in% c("primary", "secondary")) { ng <- summ$genes_with_snps[i]; zb <- zo <- numeric(NDRAW)
    for (d in seq_len(NDRAW)) { ridx <- unique(unlist(gene_snps[sample.int(ngen, ng)], use.names = FALSE)) + 1; sr <- if (length(ridx) < 60000) rowSums(C[, ridx, drop = FALSE]) else { v <- numeric(ncol(C)); v[ridx] <- 1; as.numeric(C %*% v) }; zb[d] <- zB(sr)["z"]; zo[d] <- zO(sr)["z"] }
    pB <- (sum(zb >= rB["z"]) + 1) / (NDRAW + 1); pO <- (sum(zo >= rO["z"]) + 1) / (NDRAW + 1); pB2 <- (sum(abs(zb) >= abs(rB["z"])) + 1) / (NDRAW + 1); pO2 <- (sum(abs(zo) >= abs(rO["z"])) + 1) / (NDRAW + 1)
    L(sprintf("   competitive (gene-matched, %d draws of %d genes): Model B z %+.2f, null mean %+.2f sd %.2f, p(one-sided, z >= obs) %.4f, two-sided %.4f | occupancy z %+.2f, null mean %+.2f sd %.2f, p %.4f, two-sided %.4f", NDRAW, ng, rB["z"], mean(zb), sd(zb), pB, pB2, rO["z"], mean(zo), sd(zo), pO, pO2))
    nullz[[nm]] <- data.table(set = nm, draw = seq_len(NDRAW), z_modelB = zb, z_occ = zo) } else pB2 <- pO2 <- NA
  res[[nm]] <- data.table(set = nm, family = summ$family[i], genes = summ$genes_with_snps[i], n_snps = length(idx), r2_full = r2, hr_in = exp(rB["est"]), p_in = rB["p"], z_in = rB["z"], hr_comp = exp(cB["est"]), p_comp = cB["p"], hr_in_given_comp = exp(gB["est"]), p_in_given_comp = gB["p"], or_occ_in = exp(rO["est"]), p_occ_in = rO["p"], z_occ_in = rO["z"], or_occ_comp = exp(cO["est"]), p_occ_comp = cO["p"], or_occ_in_given_comp = exp(gO["est"]), p_occ_in_given_comp = gO["p"], p_comp_modelB = pB, p_comp_modelB_2s = pB2, p_comp_occ = pO, p_comp_occ_2s = pO2) }
R <- rbindlist(res); fwrite(R, file.path(OUT, paste0(PREFIX, ".csv"))); if (length(nullz)) fwrite(rbindlist(nullz), file.path(OUT, paste0(PREFIX, "_null_z.csv")))
if (any(R$family == "primary")) L("\nprimary family (", sum(R$family == "primary"), " sets): smallest in-set Model B p ", sprintf("%.4f", min(R[family == "primary"]$p_in)), " (", R[family == "primary"][which.min(p_in)]$set, "); smallest competitive one-sided p ", sprintf("%.4f", min(R[family == "primary"]$p_comp_modelB, na.rm = TRUE)), " (", R[family == "primary"][which.min(p_comp_modelB)]$set, ")")
close(log)
