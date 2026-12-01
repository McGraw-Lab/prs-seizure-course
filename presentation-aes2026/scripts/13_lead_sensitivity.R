# Sensitivity checks for leads from the interim/final 09 pass.
# Usage: Rscript 13_lead_sensitivity.R [trait] [method]. Output: outputs/immune_prs/13_<trait>_<method>.txt (+ _loco.csv)
suppressPackageStartupMessages({library(data.table); library(survival); library(brglm2)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R")
args <- commandArgs(trailingOnly = TRUE); trait <- if (length(args) >= 1) args[1] else "neutrophil_count"; meth <- if (length(args) >= 2) args[2] else "ldpred2_auto"; sc <- paste0(trait, ".", meth)
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, sprintf("13_%s_%s.txt", trait, meth)), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); S$z <- S[[sc]]
clean <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))
clean[, `:=`(age_onset_binned = factor(age_onset_binned, levels = c("0-18", "18-33", "33-51", "51-87")), imaging_category = factor(imaging_category, levels = c("normal", "nonspecific", "other_lesion", "HS")))]
FULL <- c(paste0("PC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal")
hr <- function(lab, est, se) L(sprintf("   %-58s %.2f (%.2f-%.2f)  p %.4f", lab, exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se), 2 * pnorm(-abs(est / se))))
L("== 13 sensitivity: ", sc)
# (a) Model B marginal Cox, base vs full covariates
cp <- fread(file.path(TR, "modelB_counting_process.csv"), colClasses = list(character = "record_id"))[dr == 1]
cb <- merge(cp[, .(record_id, start, stop, event, surg_tv, onset_young, PC1, PC2)], S[, .(record_id, z)], by = "record_id"); cb <- merge(cb, clean[, c("record_id", FULL), with = FALSE], by = "record_id", suffixes = c("", ".c"))
m0 <- coxph(Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cb); hr("(a) Model B, base covariates (as 09)", coef(m0)["z"], sqrt(m0$var[1, 1]))
mf <- coxph(as.formula(paste("Surv(start, stop, event) ~ z + surg_tv +", paste(FULL, collapse = "+"), "+ cluster(record_id)")), data = cb); hr("(a) Model B, PC1-10 + onset bins + MRI + EEG + surgery", coef(mf)["z"], sqrt(mf$var[1, 1]))
L(sprintf("      n patients %d, events %d (full-covariate rows %d / %d)", length(unique(cb$record_id)), m0$nevent, mf$n, m0$n))
# (b) gamma-frailty Cox on collapsed spells
cb <- cb[order(record_id, start)]; cb$spell <- cumsum(c(TRUE, !(cb$record_id[-1] == cb$record_id[-nrow(cb)] & abs(cb$start[-1] - cb$stop[-nrow(cb)]) < 1e-9)))
sp <- cb[, .(start = min(start), stop = max(stop), event = max(event), surg_tv = surg_tv[.N], z = z[1], PC1 = PC1[1], PC2 = PC2[1]), by = .(record_id, spell)]
m1 <- coxph(Surv(start, stop, event) ~ z + PC1 + PC2 + surg_tv + frailty(record_id, distribution = "gamma"), data = sp); hr("(b) Model B gamma-frailty Cox (spells)", coef(m1)["z"], sqrt(m1$var[1, 1]))
# (c) mixed random-intercept CTMC (all patients with dr covariate, as 322/327), and (d) occupancy with full covariates
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat <- merge(pat, S[, .(record_id, z)], by = "record_id")
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag, z)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
ctmc_ll_patient <- function(a_SO, a_OS, b, D, off_SO = 0, off_OS = 0) { k <- ncol(D$X); off_SO <- rep_len(off_SO, D$n); off_OS <- rep_len(off_OS, D$n); qso <- exp(a_SO + off_SO[D$pid] + drop(D$X %*% b[1:k])); qos <- exp(a_OS + off_OS[D$pid] + drop(D$X %*% b[(k + 1):(2 * k)])); s <- qso + qos; E <- exp(-s * D$dt); piO <- qso / s
  p12 <- piO * (1 - E); p11 <- 1 - p12; p21 <- (1 - piO) * (1 - E); p22 <- 1 - p21; a1 <- numeric(D$n); a2 <- numeric(D$n); lw <- numeric(D$n); f <- D$idx == 1; y1 <- D$y[f]; a1[D$pid[f]] <- as.numeric(y1 != 2); a2[D$pid[f]] <- as.numeric(y1 != 1)
  for (j in 2:D$maxidx) { r <- which(D$idx == j); if (!length(r)) break; id <- D$pid[r]; e1 <- as.numeric(D$y[r] != 2); e2 <- as.numeric(D$y[r] != 1); n1 <- (a1[id] * p11[r] + a2[id] * p21[r]) * e1; n2 <- (a1[id] * p12[r] + a2[id] * p22[r]) * e2; sc <- pmax((n1 + n2), 1e-300); a1[id] <- n1 / sc; a2[id] <- n2 / sc; lw[id] <- lw[id] + log(sc) }
  lw }
gh <- function(n) { i <- 1:(n - 1); a <- sqrt(i / 2); CM <- diag(0, n); CM[cbind(i, i + 1)] <- a; CM[cbind(i + 1, i)] <- a; e <- eigen(CM, symmetric = TRUE); list(x = sqrt(2) * e$values, w = e$vectors[1, ]^2) }; Q <- gh(9); grid <- expand.grid(i = 1:9, j = 1:9)
cols <- c("z", "dr", "PC1", "PC2", "surg_tv"); k <- length(cols); D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, cols, with = FALSE]))
f0 <- optim(c(log(0.3), log(0.3), rep(0, 2 * k)), function(p) -sum(ctmc_ll_patient(p[1], p[2], p[3:(2 + 2 * k)], D)), method = "BFGS", hessian = TRUE, control = list(maxit = 5000, reltol = 1e-10)); se0 <- sqrt(pmax(diag(solve(f0$hessian)), 0))
hr("(c) plain CTMC relapse (S->O), all patients + dr", f0$par[3], se0[3]); hr("(c) plain CTMC remission (O->S)", f0$par[3 + k], se0[3 + k])
re_negll <- function(par) { a <- par[1:2]; b <- par[3:(2 + 2 * k)]; sg <- exp(par[(3 + 2 * k):(4 + 2 * k)]); acc <- numeric(D$n); for (r in seq_len(nrow(grid))) acc <- acc + Q$w[grid$i[r]] * Q$w[grid$j[r]] * exp(ctmc_ll_patient(a[1], a[2], b, D, off_SO = rep(sg[1] * Q$x[grid$i[r]], D$n), off_OS = rep(sg[2] * Q$x[grid$j[r]], D$n))); -sum(log(pmax(acc, 1e-300))) }
fr <- optim(c(f0$par, log(1.5), log(1.2)), re_negll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-9)); Hr <- optimHess(fr$par, re_negll); ser <- sqrt(pmax(diag(tryCatch(solve(Hr), error = function(e) matrix(NA, length(fr$par), length(fr$par)))), 0))
hr("(c) mixed CTMC relapse (random intercepts)", fr$par[3], ser[3]); hr("(c) mixed CTMC remission", fr$par[3 + k], ser[3 + k])
Dd <- hmm2_prepare(ob[dr == 1], ob[dr == 1]$record_id, ob[dr == 1]$t_years, ob[dr == 1]$y, X = as.data.frame(ob[dr == 1, c("z", "PC1", "PC2", "surg_tv"), with = FALSE])); kd <- 4
fd <- optim(c(log(0.3), log(0.3), rep(0, 2 * kd)), function(p) -sum(ctmc_ll_patient(p[1], p[2], p[3:(2 + 2 * kd)], Dd)), method = "BFGS", hessian = TRUE, control = list(maxit = 5000, reltol = 1e-10)); sed <- sqrt(pmax(diag(solve(fd$hessian)), 0))
hr("(c) plain CTMC relapse, DR only", fd$par[3], sed[3]); hr("(c) plain CTMC remission, DR only", fd$par[3 + kd], sed[3 + kd]); hr("(c) stationary odds of ongoing (b_SO - b_OS), DR only", fd$par[3] - fd$par[3 + kd], sqrt(sed[3]^2 + sed[3 + kd]^2))
f <- hmm2_fit(D, cols, fix_e = c(0, 0)); oc <- hmm2_occupancy(f$est, D, f$emax, c(0, 0)); occ <- data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu); occ <- merge(occ, pat[, .(record_id, dr, PC1, PC2, z)], by = "record_id"); occ <- merge(occ, clean[, c("record_id", FULL), with = FALSE], by = "record_id", suffixes = c("", ".c"))
for (sub in c("all", "DR")) { dd <- if (sub == "DR") occ[dr == 1] else occ; m <- glm(as.formula(paste("frac_O ~ z + PC1 + PC2", if (sub == "all") "+ dr" else "")), data = dd, family = quasibinomial(), weights = fu); co <- summary(m)$coefficients["z", ]; hr(paste0("(d) occupancy, base covariates (", sub, ", n ", nrow(dd), ")"), co[1], co[2])
  m <- glm(as.formula(paste("frac_O ~ z +", paste(FULL, collapse = "+"), if (sub == "all") "+ dr" else "")), data = dd, family = quasibinomial(), weights = fu); co <- summary(m)$coefficients["z", ]; hr(paste0("(d) occupancy, full covariates (", sub, ")"), co[1], co[2]) }
# (e) correlations
oth <- intersect(c("GGE.ldpred2_auto", "height.ldpred2_auto", "lymphocyte_count.ldpred2_auto", "monocyte_count.ldpred2_auto", "eosinophil_count.ldpred2_auto", "CRP.ldpred2_auto", "IL18.ldpred2_auto", paste0(trait, ".prscs"), paste0(trait, ".lassosum"), paste0(trait, ".", meth, "_noMHC")), names(S))
L("(e) correlation of ", sc, " with other scores (EUR set):"); for (o in oth) L(sprintf("   %-40s r %.3f", o, cor(S$z, S[[o]], use = "complete.obs")))
pcs <- merge(S[, .(record_id, z)], clean[, c("record_id", paste0("PC", 1:10)), with = FALSE], by = "record_id"); L("   PC1-10 R2 of the score: ", sprintf("%.3f", summary(lm(z ~ ., data = pcs[, -1]))$r.squared))
# (f) leave-one-chromosome-out on the Model B HR (per-chromosome plink2 scores)
W <- file.path(DER, "weights", paste0(sc, ".txt")); tmp <- file.path("/path/to/scratch/immune_prs_loco", sc); dir.create(tmp, showWarnings = FALSE, recursive = TRUE); key <- fread(file.path(G, "derived/stage2_corrected/g3/cohort_key.tsv"), colClasses = "character")
tot <- NULL; per <- list(); for (ch in 1:22) { o <- file.path(tmp, paste0("chr", ch)); if (!file.exists(paste0(o, ".sscore"))) system2("plink2", c("--bfile", shQuote(file.path(DER, "target/target_hm3plus")), "--chr", ch, "--score", shQuote(W), "1 3 4 header-read cols=+scoresums,-scoreavgs", "--out", shQuote(o), "--threads 4 --silent"), stdout = FALSE, stderr = FALSE)
  s <- fread(paste0(o, ".sscore")); sc_col <- grep("_SUM$", names(s), value = TRUE); sc_col <- setdiff(sc_col, c("NAMED_ALLELE_DOSAGE_SUM", "ALLELE_CT"))[1]; per[[ch]] <- data.table(IID = as.character(s$IID), v = s[[sc_col]]); setnames(per[[ch]], "v", paste0("chr", ch)) }
P <- Reduce(function(a, b) merge(a, b, by = "IID"), per); idc <- grep("IID|iid", names(key), value = TRUE)[1]; rc <- grep("record_id", names(key), value = TRUE)[1]; P <- merge(P, key[, c(idc, rc), with = FALSE], by.x = "IID", by.y = idc); setnames(P, rc, "record_id")
P$total <- rowSums(P[, paste0("chr", 1:22), with = FALSE]); chk <- merge(P[, .(record_id, total)], S[, .(record_id, z)], by = "record_id"); L(sprintf("(f) per-chromosome scores sum to the 05 score: r %.4f", cor(chk$total, chk$z)))
loco <- rbindlist(lapply(1:22, function(ch) { P$loco <- P$total - P[[paste0("chr", ch)]]; d <- merge(cb, P[, .(record_id, loco)], by = "record_id"); d <- d[record_id %in% S$record_id]; d$zl <- as.numeric(scale(d$loco)); m <- coxph(Surv(start, stop, event) ~ zl + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = d); data.table(dropped_chr = ch, hr = exp(coef(m)["zl"]), lo = exp(coef(m)["zl"] - 1.96 * sqrt(m$var[1, 1])), hi = exp(coef(m)["zl"] + 1.96 * sqrt(m$var[1, 1])), p = summary(m)$coefficients["zl", "Pr(>|z|)"]) }))
fwrite(loco, file.path(OUT, sprintf("13_%s_%s_loco.csv", trait, meth))); L("(f) leave-one-chromosome-out Model B HR (base covariates): range ", sprintf("%.2f-%.2f", min(loco$hr), max(loco$hr)), "; max p ", sprintf("%.4f", max(loco$p)), "; chromosome whose removal weakens most: ", loco$dropped_chr[which.min(loco$hr)])
for (i in seq_len(nrow(loco))) L(sprintf("   drop chr%-2d  HR %.2f (%.2f-%.2f) p %.4f", loco$dropped_chr[i], loco$hr[i], loco$lo[i], loco$hi[i], loco$p[i]))
close(log)
