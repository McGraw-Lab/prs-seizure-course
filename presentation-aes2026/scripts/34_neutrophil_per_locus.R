# Per-locus analysis of the neutrophil-count LDpred2-auto PRS.
options(bigstatsr.check.parallel.blas = FALSE); suppressPackageStartupMessages({library(data.table); library(survival); library(bigsnpr); library(jsonlite)}); set.seed(34)
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); PW <- file.path(DER, "pathway"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, "34_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
L("=== 34: per-locus analysis of the neutrophil-count PRS (360 loci, Model B v2) ===")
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
rid <- fam$record_id[rows]; cp <- fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id"))[dr == 1]; cb <- cp[, .(record_id, start, stop, event, surg_tv, onset_young, PC1, PC2)][record_id %in% rid]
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
# ---- loci ---------------------------------------------------------------------------------------------------------------------------
loci <- fread(file.path(OUT, "33d_gwas_loci.tsv")); ws$mhc <- as.logical(ws$mhc); K <- nrow(loci); memb <- vector("list", K)
for (l in seq_len(K)) memb[[l]] <- which(ws$chr == as.character(loci$chr[l]) & ws$pos >= loci$start_hg19[l] & ws$pos <= loci$end_hg19[l] & !ws$mhc)
stopifnot(!any(duplicated(unlist(memb)))); L("loci ", K, "; SNPs in loci ", length(unlist(memb)), " (", sprintf("%.1f", 100 * length(unlist(memb)) / ncol(C)), "% of weighted SNPs)")
SL <- sapply(memb, function(ix) rowSums(C[, ix, drop = FALSE])); fB <- zB(tot); fO <- zO(tot)
L("full score: ", fmt("Model B", fB), " | ", fmt("occupancy", fO, "OR"), "; n Model B ", length(unique(cb$record_id)), " events ", sum(cb$event), "; occupancy n ", nrow(occ))
res <- rbindlist(lapply(seq_len(K), function(l) { s <- SL[, l]; a <- zB(s); b <- zO(s); la <- zB(tot - s); lb <- zO(tot - s)
  data.table(locus = l, chr = loci$chr[l], lead_pos_hg19 = loci$lead_pos_hg19[l], lead_rsid = loci$lead_rsid[l], lead_p = loci$lead_p[l], lead_genes = loci$lead_genes[l], neutrophil_set_genes = loci$neutrophil_set_genes[l], n_snps = length(memb[[l]]),
             var_share = var(s) / var(tot), r_full = cor(s, tot), hr = exp(a["est"]), hr_lo = exp(a["est"] - 1.96 * a["se"]), hr_hi = exp(a["est"] + 1.96 * a["se"]), z_B = a["z"], p_B = a["p"],
             or = exp(b["est"]), or_lo = exp(b["est"] - 1.96 * b["se"]), or_hi = exp(b["est"] + 1.96 * b["se"]), z_O = b["z"], p_O = b["p"], hr_full_without = exp(la["est"]), z_full_without_B = la["z"], or_full_without = exp(lb["est"]), z_full_without_O = lb["z"]) }))
res$q_B <- p.adjust(res$p_B, "BH"); res$q_O <- p.adjust(res$p_O, "BH"); fwrite(res, file.path(OUT, "34_per_locus.csv"))
L(sprintf("\nBonferroni threshold %.2e. Model B: min p %.2e, loci below Bonferroni %d, q < .10: %d, p < .05: %d (expected %.0f). Occupancy: min p %.2e, below Bonferroni %d, q < .10: %d, p < .05: %d", .05 / K, min(res$p_B), sum(res$p_B < .05 / K), sum(res$q_B < .1), sum(res$p_B < .05), .05 * K, min(res$p_O), sum(res$p_O < .05 / K), sum(res$q_O < .1), sum(res$p_O < .05)))
L(sprintf("direction: loci with z > 0, Model B %d/%d (binomial p %.3f); occupancy %d/%d (p %.3f)", sum(res$z_B > 0), K, binom.test(sum(res$z_B > 0), K)$p.value, sum(res$z_O > 0), K, binom.test(sum(res$z_O > 0), K)$p.value))
for (o in c("B", "O")) { z <- res[[paste0("z_", o)]]; zf <- if (o == "B") fB["z"] else fO["z"]; Q <- sum((z - res$r_full * zf)^2); Q0 <- sum(z^2); m <- lm(z ~ 0 + res$r_full)
  L(sprintf("outcome %s: mean z %+.3f, sd z %.3f; sum z^2 %.1f (chi2 %d, p %.3f); heterogeneity Q about the diffuse expectation %.1f (p %.3f); slope of z on r_full %.2f (se %.2f; diffuse expectation %.2f)", o, mean(z), sd(z), Q0, K, pchisq(Q0, K, lower.tail = FALSE), Q, pchisq(Q, K, lower.tail = FALSE), coef(m), summary(m)$coefficients[1, 2], zf)) }
L(sprintf("leave-one-locus-out full score: HR range %.3f to %.3f (full %.3f); OR range %.3f to %.3f (full %.3f)", min(res$hr_full_without), max(res$hr_full_without), exp(fB["est"]), min(res$or_full_without), max(res$or_full_without), exp(fO["est"])))
show <- function(d) paste(capture.output(print(d[, .(chr, lead_pos_hg19, lead_rsid, lead_p = sprintf("%.0e", lead_p), genes = substr(lead_genes, 1, 26), neut = substr(neutrophil_set_genes, 1, 30), var_pct = round(100 * var_share, 2), HR = sprintf("%.2f (%.2f-%.2f)", hr, hr_lo, hr_hi), p_B = sprintf("%.4f", p_B), OR = sprintf("%.2f (%.2f-%.2f)", or, or_lo, or_hi), p_O = sprintf("%.4f", p_O), HR_wo = round(hr_full_without, 3), OR_wo = round(or_full_without, 3))], row.names = FALSE, nrows = 100)), collapse = "\n")
options(width = 260); L("\n-- 15 loci with the smallest Model B p"); L(show(res[order(p_B)][1:15])); L("\n-- 15 loci with the smallest occupancy p"); L(show(res[order(p_O)][1:15]))
L("\n-- 20 strongest GWAS loci (by lead P) and the 9q34 SEC16A/CARD9 locus (named a priori)"); L(show(res[order(lead_p)][1:20])); L(show(res[lead_rsid == "rs3812591"]))
L("\n-- 10 loci whose removal lowers the full-score Model B HR most"); L(show(res[order(hr_full_without)][1:10])); L("\n-- 10 loci whose removal lowers the full-score occupancy OR most"); L(show(res[order(or_full_without)][1:10]))
# ---- cumulative by GWAS strength ----------------------------------------------------------------------------------------------------
ord <- order(loci$lead_p); cum <- rbindlist(lapply(c(1, 2, 3, 5, 10, 20, 50, 100, 200, K), function(k) { s <- rowSums(SL[, ord[seq_len(k)], drop = FALSE]); a <- zB(s); b <- zO(s); ca <- zB(tot - s); cbb <- zO(tot - s)
  data.table(top_k = k, var_share = var(s) / var(tot), r2_full = cor(s, tot)^2, hr = exp(a["est"]), hr_lo = exp(a["est"] - 1.96 * a["se"]), hr_hi = exp(a["est"] + 1.96 * a["se"]), p_B = a["p"], or = exp(b["est"]), or_lo = exp(b["est"] - 1.96 * b["se"]), or_hi = exp(b["est"] + 1.96 * b["se"]), p_O = b["p"], hr_rest = exp(ca["est"]), p_rest_B = ca["p"], or_rest = exp(cbb["est"]), p_rest_O = cbb["p"]) }))
fwrite(cum, file.path(OUT, "34_cumulative.csv")); L("\n-- cumulative score of the top-k loci by GWAS lead P (and the rest of the full score)")
L(paste(capture.output(print(cum[, .(top_k, r2_full = round(r2_full, 3), HR = sprintf("%.2f (%.2f-%.2f)", hr, hr_lo, hr_hi), p_B = sprintf("%.4f", p_B), OR = sprintf("%.2f (%.2f-%.2f)", or, or_lo, or_hi), p_O = sprintf("%.4f", p_O), HR_rest = round(hr_rest, 2), OR_rest = round(or_rest, 2))], row.names = FALSE)), collapse = "\n")); close(log)
