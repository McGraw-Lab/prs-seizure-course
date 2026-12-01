# Outcome tests for the chromatin partition of the neutrophil-count PRS (sets from 35;).
options(bigstatsr.check.parallel.blas = FALSE); suppressPackageStartupMessages({library(data.table); library(survival); library(bigsnpr); library(jsonlite)}); set.seed(35)
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); PW <- file.path(DER, "pathway"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, "35b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log); flush(log) }
L("=== 35b: chromatin partition tests (Model B v2); circular-shift null ===")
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
sets <- fromJSON(file.path(PW, "chromatin_set_snps.json")); summ <- fread(file.path(OUT, "35_sets_summary.tsv")); ws$mhc <- as.logical(ws$mhc); s_mhc <- rowSums(C[, which(ws$mhc)]); s_nomhc <- tot - s_mhc; N <- ncol(C); NS <- 1000
V <- matrix(0, N, nrow(summ), dimnames = list(NULL, summ$set)); for (nm in summ$set) V[sets[[nm]] + 1, nm] <- 1; SS <- C %*% V
L("full score: ", fmt("Model B", zB(tot)), " | ", fmt("occupancy", zO(tot), "OR"), "; n Model B ", length(unique(cb$record_id)), " events ", sum(cb$event), "; occupancy n ", nrow(occ))
obs <- lapply(summ$set, function(nm) list(B = zB(SS[, nm]), O = zO(SS[, nm]))); names(obs) <- summ$set
nzB <- nzO <- matrix(NA, NS, nrow(summ), dimnames = list(NULL, summ$set)); offs <- sample.int(N - 1, NS)
for (d in seq_len(NS)) { o <- offs[d]; Sd <- C %*% V[c((N - o + 1):N, 1:(N - o)), , drop = FALSE]; for (nm in summ$set) { nzB[d, nm] <- zB(Sd[, nm])["z"]; nzO[d, nm] <- zO(Sd[, nm])["z"] }; if (d %% 100 == 0) L("   null draw ", d, " of ", NS, " at ", format(Sys.time(), "%H:%M:%S")) }
fwrite(rbind(data.table(outcome = "B", nzB), data.table(outcome = "O", nzO)), file.path(OUT, "35b_null_z.csv"))
res <- rbindlist(lapply(seq_len(nrow(summ)), function(i) { nm <- summ$set[i]; s <- SS[, nm]; cp <- s_nomhc - s; rB <- obs[[nm]]$B; rO <- obs[[nm]]$O; cB <- zB(cp); cO <- zO(cp); gB <- zB2(s, cp); gO <- zO2(s, cp)
  pB <- (sum(nzB[, nm] >= rB["z"]) + 1) / (NS + 1); pO <- (sum(nzO[, nm] >= rO["z"]) + 1) / (NS + 1); pB2 <- (sum(abs(nzB[, nm] - mean(nzB[, nm])) >= abs(rB["z"] - mean(nzB[, nm]))) + 1) / (NS + 1); pO2 <- (sum(abs(nzO[, nm] - mean(nzO[, nm])) >= abs(rO["z"] - mean(nzO[, nm]))) + 1) / (NS + 1)
  L(sprintf("\n-- %s [%s] SNPs %d (%.1f%%), share of score variance %.3f, r2 with full score %.3f", nm, summ$family[i], summ$n_snps[i], summ$pct_snps[i], var(s) / var(tot), cor(s, tot)^2))
  L("   ", fmt("in-set alone, Model B", rB)); L("   ", fmt("complement alone, Model B", cB)); L("   ", fmt("in-set given complement, Model B", gB)); L("   ", fmt("in-set alone, occupancy (all)", rO, "OR")); L("   ", fmt("complement alone, occupancy", cO, "OR")); L("   ", fmt("in-set given complement, occupancy", gO, "OR"))
  L(sprintf("   circular-shift null (%d): Model B z %+.2f, null mean %+.2f sd %.2f, p one-sided %.4f, two-sided about null mean %.4f | occupancy z %+.2f, null mean %+.2f sd %.2f, p one-sided %.4f, two-sided %.4f", NS, rB["z"], mean(nzB[, nm]), sd(nzB[, nm]), pB, pB2, rO["z"], mean(nzO[, nm]), sd(nzO[, nm]), pO, pO2))
  data.table(set = nm, family = summ$family[i], n_snps = summ$n_snps[i], pct_snps = summ$pct_snps[i], var_share = var(s) / var(tot), r2_full = cor(s, tot)^2, hr_in = exp(rB["est"]), hr_lo = exp(rB["est"] - 1.96 * rB["se"]), hr_hi = exp(rB["est"] + 1.96 * rB["se"]), p_in = rB["p"], z_in = rB["z"], hr_comp = exp(cB["est"]), hr_in_given_comp = exp(gB["est"]), p_in_given_comp = gB["p"],
             or_in = exp(rO["est"]), or_lo = exp(rO["est"] - 1.96 * rO["se"]), or_hi = exp(rO["est"] + 1.96 * rO["se"]), p_occ_in = rO["p"], z_occ_in = rO["z"], or_comp = exp(cO["est"]), or_in_given_comp = exp(gO["est"]), p_occ_in_given_comp = gO["p"], p_shift_B = pB, p_shift_B_2s = pB2, p_shift_O = pO, p_shift_O_2s = pO2) }))
fwrite(res, file.path(OUT, "35b_partition.csv"))
# ---- joint models -------------------------------------------------------------------------------------------------------------------
J <- c("Prog_only", "Neut_only", "Both_prog_and_neut", "Neither"); wald <- function(b, Vc, Cm) { d <- Cm %*% b; q <- as.numeric(t(d) %*% solve(Cm %*% Vc %*% t(Cm)) %*% d); c(chisq = q, df = nrow(Cm), p = pchisq(q, nrow(Cm), lower.tail = FALSE)) }
for (sc in c("per SD of each score", "common scale (units of the full-score SD)")) { X <- if (sc == "per SD of each score") scale(SS[, J]) else SS[, J] / sd(tot); colnames(X) <- c("prog", "neut", "both", "neither")
  mB <- coxph(Surv(start, stop, event) ~ prog + neut + both + neither + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cbind(cb, X[mb, ])); mO <- glm(frac_O ~ prog + neut + both + neither + PC1 + PC2 + dr, data = cbind(occ, X[mo, ]), family = quasibinomial(), weights = fu)
  L("\n-- joint model, ", sc); for (k in 1:4) { nmk <- colnames(X)[k]; a <- summary(mB)$coefficients[nmk, ]; b <- summary(mO)$coefficients[nmk, ]
    L(sprintf("   %-8s Model B HR %.2f (%.2f-%.2f) p %.4f | occupancy OR %.2f (%.2f-%.2f) p %.4f", nmk, exp(a["coef"]), exp(a["coef"] - 1.96 * a["robust se"]), exp(a["coef"] + 1.96 * a["robust se"]), a["Pr(>|z|)"], exp(b[1]), exp(b[1] - 1.96 * b[2]), exp(b[1] + 1.96 * b[2]), b[4])) }
  if (sc != "per SD of each score") { bB <- coef(mB)[1:4]; vB <- vcov(mB)[1:4, 1:4]; bO <- coef(mO)[2:5]; vO <- vcov(mO)[2:5, 2:5]; c1 <- matrix(c(-1, 1, 0, 0), 1); c3 <- rbind(c(1, -1, 0, 0), c(1, 0, -1, 0), c(1, 0, 0, -1))
    w1 <- wald(bB, vB, c1); w3 <- wald(bB, vB, c3); x1 <- wald(bO, vO, c1); x3 <- wald(bO, vO, c3)
    L(sprintf("   Wald Neut_only = Prog_only: Model B chi2 %.2f p %.4f | occupancy chi2 %.2f p %.4f;  homogeneity of the 4 coefficients (3 df): Model B chi2 %.2f p %.4f | occupancy chi2 %.2f p %.4f", w1["chisq"], w1["p"], x1["chisq"], x1["p"], w3["chisq"], w3["p"], x3["chisq"], x3["p"])) } }
close(log)
