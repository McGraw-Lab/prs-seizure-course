# 34b (post hoc calibration of 34).
options(bigstatsr.check.parallel.blas = FALSE); suppressPackageStartupMessages({library(data.table); library(survival); library(bigsnpr); library(jsonlite); library(parallel)}); set.seed(3402)
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); PW <- file.path(DER, "pathway"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, "34b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
L("=== 34b: permutation calibration of the per-locus analysis ===")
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
loci <- fread(file.path(OUT, "33d_gwas_loci.tsv")); ws$mhc <- as.logical(ws$mhc); K <- nrow(loci)
SL <- sapply(seq_len(K), function(l) rowSums(C[, which(ws$chr == as.character(loci$chr[l]) & ws$pos >= loci$start_hg19[l] & ws$pos <= loci$end_hg19[l] & !ws$mhc), drop = FALSE])); rm(C); invisible(gc())
res <- fread(file.path(OUT, "34_per_locus.csv")); ub <- unique(mb); uo <- unique(mo)   # patients (rows of SL) in each analysis
stat <- function(M, f) { z <- apply(M, 2, function(s) f(s)["z"]); c(sd = sd(z), ss = sum(z^2), maxabs = max(abs(z)), n05 = sum(2 * pnorm(-abs(z)) < .05), npos = sum(z > 0)) }
permM <- function(u) { M <- SL; M[u, ] <- SL[sample(u), ]; M }
obsB <- stat(SL, zB); obsO <- stat(SL, zO); NP <- 300
pg <- rbindlist(mclapply(seq_len(NP), function(i) { set.seed(34020 + i); a <- stat(permM(ub), zB); b <- stat(permM(uo), zO); data.table(perm = i, sd_B = a["sd"], ss_B = a["ss"], max_B = a["maxabs"], n05_B = a["n05"], npos_B = a["npos"], sd_O = b["sd"], ss_O = b["ss"], max_O = b["maxabs"], n05_O = b["n05"], npos_O = b["npos"]) }, mc.cores = 12))
fwrite(pg, file.path(OUT, "34b_perm_global.csv")); pp <- function(o, n) (sum(n >= o) + 1) / (length(n) + 1)
for (o in c("B", "O")) { ob <- if (o == "B") obsB else obsO
  L(sprintf("outcome %s (%d permutations): observed sd z %.3f | null mean %.3f (2.5-97.5%%: %.3f-%.3f), p %.4f; sum z^2 %.1f | null mean %.1f, p %.4f; max |z| %.2f | null median %.2f, 95th pct %.2f, family-wise p %.4f; loci p < .05: %d | null mean %.1f, p %.4f; loci z > 0: %d | null mean %.1f, p %.4f",
    o, NP, ob["sd"], mean(pg[[paste0("sd_", o)]]), quantile(pg[[paste0("sd_", o)]], .025), quantile(pg[[paste0("sd_", o)]], .975), pp(ob["sd"], pg[[paste0("sd_", o)]]), ob["ss"], mean(pg[[paste0("ss_", o)]]), pp(ob["ss"], pg[[paste0("ss_", o)]]),
    ob["maxabs"], median(pg[[paste0("max_", o)]]), quantile(pg[[paste0("max_", o)]], .95), pp(ob["maxabs"], pg[[paste0("max_", o)]]), as.integer(ob["n05"]), mean(pg[[paste0("n05_", o)]]), pp(ob["n05"], pg[[paste0("n05_", o)]]), as.integer(ob["npos"]), mean(pg[[paste0("npos_", o)]]), pp(ob["npos"], pg[[paste0("npos_", o)]]))) }
skew <- function(x) mean((x - mean(x))^3) / sd(x)^3
for (l in res[p_B < .05 / K]$locus) { s <- SL[, l]; zs <- as.numeric(scale(s[ub])); o <- zB(s); nz <- unlist(mclapply(seq_len(5000), function(i) { set.seed(77000 + i); v <- s; v[ub] <- s[sample(ub)]; zB(v)["z"] }, mc.cores = 12))
  ev <- cb[, .(ev = sum(event)), by = record_id]; top <- rid[ub][order(-abs(zs))[1:3]]; shr <- sum(ev[record_id %in% top]$ev) / sum(ev$ev)
  L(sprintf("locus chr%d:%d (%s): model z %+.2f, model p %.1e; permutation p (two-sided, 5000) %.4f; null sd of z %.2f; score skewness %.2f, largest |standardised value| %.1f, patients beyond 3 SD %d; the 3 most extreme patients hold %.0f%% of relapses",
    res$chr[l], res$lead_pos_hg19[l], res$lead_genes[l], o["z"], o["p"], (sum(abs(nz) >= abs(o["z"])) + 1) / 5001, sd(nz), skew(s[ub]), max(abs(zs)), sum(abs(zs) > 3), 100 * shr)) }
close(log)
