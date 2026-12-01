# Empirical family-wise p for the best hit of the panel.
# Usage: Rscript 14_permutation_familywise.R [B=1000] [seed=1] Output: outputs/immune_prs/14_permutation.txt, 14_permutation_minp.csv
suppressPackageStartupMessages({library(data.table); library(survival)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R")
args <- commandArgs(trailingOnly = TRUE); B <- if (length(args) >= 1) as.integer(args[1]) else 1000; set.seed(if (length(args) >= 2) as.integer(args[2]) else 1)
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); zc <- grep("\\.(ldpred2_auto|prscs|lassosum)$", names(S), value = TRUE); zc <- zc[!grepl("^(GGE|height|GGE_manuscript)\\.", zc)]
clean <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))
clean[, `:=`(age_onset_binned = factor(age_onset_binned, levels = c("0-18", "18-33", "33-51", "51-87")), imaging_category = factor(imaging_category, levels = c("normal", "nonspecific", "other_lesion", "HS")))]
COV <- c(paste0("PC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal")
d0 <- merge(clean, S[, c("record_id", zc), with = FALSE], by = "record_id"); d0$dr <- as.integer(d0$severity4 %in% 3:4); d0$L4 <- as.integer(d0$severity4 == 4); d0 <- d0[complete.cases(d0[, COV, with = FALSE])]
BUILD <- Sys.getenv("MODELB_BUILD", ""); SFX <- if (BUILD == "") "" else paste0("_", BUILD)
cp <- fread(file.path(TR, if (BUILD == "") "modelB_counting_process.csv" else paste0("modelB_counting_process_", BUILD, ".csv")), colClasses = list(character = "record_id"))[dr == 1]; cb <- cp[, .(record_id, start, stop, event, surg_tv, onset_young, PC1, PC2)][record_id %in% S$record_id]
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, .(dr, PC1, PC2, surg_tv)])); f <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(f$est, D, f$emax, c(0, 0))
occ <- data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu); occ <- merge(occ, pat[, .(record_id, dr, PC1, PC2)], by = "record_id")[record_id %in% S$record_id]
# design matrices once; the score column is swapped in per cell
X1 <- model.matrix(as.formula(paste("~", paste(COV, collapse = "+"))), d0); y1 <- d0$dr; i4 <- d0$dr == 1; y4 <- d0$L4[i4]; X4 <- X1[i4, ]
pcell <- function(Sx) { # Sx: data.table record_id + zc columns (possibly permuted); returns min p over cells and the per-cell p vector
  m1 <- match(d0$record_id, Sx$record_id); mb <- match(cb$record_id, Sx$record_id); mo <- match(occ$record_id, Sx$record_id); ps <- c()
  for (k in zc) { z <- Sx[[k]]; z1 <- z[m1]; zb <- z[mb]; zo <- z[mo]
    g <- suppressWarnings(glm.fit(cbind(z1, X1), y1, family = binomial())); p1 <- 2 * pnorm(-abs(coef(g)[1] / sqrt(diag(chol2inv(g$qr$qr[1:ncol(X1) + 1, 1:ncol(X1) + 1, drop = FALSE]))[1])))
    g <- suppressWarnings(glm.fit(cbind(z1[i4], X4), y4, family = binomial())); p4 <- 2 * pnorm(-abs(coef(g)[1] / sqrt(diag(chol2inv(g$qr$qr[1:ncol(X4) + 1, 1:ncol(X4) + 1, drop = FALSE]))[1])))
    m <- coxph(Surv(start, stop, event) ~ zb + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cbind(cb, zb = zb)); p2 <- summary(m)$coefficients["zb", "Pr(>|z|)"]
    oa <- glm(frac_O ~ zo + PC1 + PC2 + dr, data = cbind(occ, zo = zo), family = quasibinomial(), weights = fu); p3a <- summary(oa)$coefficients["zo", 4]
    od <- glm(frac_O ~ zo + PC1 + PC2, data = cbind(occ, zo = zo)[dr == 1], family = quasibinomial(), weights = fu); p3d <- summary(od)$coefficients["zo", 4]
    ps <- c(ps, setNames(c(p1, p2, p3a, p3d, p4), paste0(k, "|", c("1", "2", "3all", "3DR", "4")))) }
  ps }
obs <- pcell(S); log <- file(file.path(OUT, paste0("14_permutation", SFX, ".txt")), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
L("14 family-wise permutation: ", length(zc), " scores x 5 outcome cells = ", length(obs), " tests; B = ", B); o <- sort(obs)[1:8]; for (i in seq_along(o)) L(sprintf("   observed rank %d: %-45s p %.2e", i, names(o)[i], o[i]))
minp <- numeric(B); n <- nrow(S); for (b in seq_len(B)) { Sp <- copy(S); Sp[, (zc) := S[sample(n), zc, with = FALSE]]; minp[b] <- min(pcell(Sp)); if (b %% 50 == 0) cat("perm", b, "\n") }
fwrite(data.table(perm = seq_len(B), min_p = minp), file.path(OUT, paste0("14_permutation_minp", SFX, ".csv")))
L(sprintf("empirical family-wise p for the best observed cell (%s, p %.2e): %.4f (%d / %d permutations with min p <= observed)", names(o)[1], o[1], (sum(minp <= o[1]) + 1) / (B + 1), sum(minp <= o[1]), B))
for (thr in c(obs["neutrophil_count.ldpred2_auto|2"], obs["neutrophil_count.ldpred2_auto|3all"], obs["neutrophil_count.ldpred2_auto|3DR"])) L(sprintf("   P(min p over the family <= %.2e) = %.4f", thr, (sum(minp <= thr) + 1) / (B + 1)))
L(sprintf("permutation min-p quantiles: 5%% %.2e, 50%% %.2e; the 5%% quantile is the family-wise .05 threshold", quantile(minp, .05), median(minp))); close(log)
