# Clinical utility of the neutrophil-count PRS.
suppressPackageStartupMessages({library(data.table); library(survival); library(MASS)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R"); set.seed(26)
ROOT <- "/path/to/project"; G <- file.path(ROOT, "genetic_data"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- file.path(ROOT, "outputs/immune_prs")
log <- file(file.path(OUT, "26_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
K <- 10; REP <- 20; NB <- 1000
# ---- patient-level predictors -------------------------------------------------------------------------------------------------------
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id"))[, .(record_id, prs_raw = neutrophil_count.ldpred2_auto)]
cl <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))[, c("record_id", paste0("PC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal", "severity4"), with = FALSE]
S <- merge(S, cl, by = "record_id"); S$prs <- as.numeric(scale(resid(lm(as.formula(paste("prs_raw ~", paste0("PC", 1:10, collapse = "+"))), data = S))))
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]; dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Sex_At_Birth", "Gender_Legal_Sex"))
dem[, female := as.integer(grepl("^F", toupper(ifelse(Sex_At_Birth == "" | is.na(Sex_At_Birth), Gender_Legal_Sex, Sex_At_Birth))))]; sx <- unique(merge(link, dem[, .(EMPI, female)], by = "EMPI")[, .(record_id, female)], by = "record_id")
asm <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict")))[has_med_list == 1, .(myelo = as.integer(any(grepl("carbamazepine|oxcarbazepine|phenytoin|valproate", asm_set_strict))), mean_asm = mean(n_asm_strict)), by = record_id]
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id"))[, .(record_id, ever_surg = as.integer((!is.na(resection_ref) & resection_ref == 1) | !is.na(surgery_year_extractor)))]
P <- merge(merge(merge(S, sx, by = "record_id"), asm, by = "record_id"), pat, by = "record_id"); P[, dr := as.integer(severity4 %in% 3:4)]
P[, `:=`(age_onset_binned = factor(age_onset_binned), imaging_category = factor(ifelse(imaging_category == "" | is.na(imaging_category), "missing", imaging_category)), eeg = factor(ifelse(is.na(eeg_any_abnormal), "missing", as.character(eeg_any_abnormal))))]
P <- P[!is.na(age_onset_binned) & !is.na(female) & !is.na(mean_asm)]
P[, `:=`(on_18_33 = as.integer(age_onset_binned == "18-33"), on_33_51 = as.integer(age_onset_binned == "33-51"), on_51_87 = as.integer(age_onset_binned == "51-87"), onset_young = as.integer(age_onset_binned == "0-18"),
         mri_HS = as.integer(imaging_category == "HS"), mri_lesion = as.integer(imaging_category == "other_lesion"), mri_nonspec = as.integer(imaging_category == "nonspecific"), mri_missing = as.integer(imaging_category == "missing"),
         eeg_abn = as.integer(eeg == "1"), eeg_missing = as.integer(eeg == "missing"))]
CLIN <- "female + on_18_33 + on_33_51 + on_51_87 + mri_HS + mri_lesion + mri_nonspec + mri_missing + eeg_abn + eeg_missing + mean_asm + myelo"   # full clinical (12 terms + surgery)
CMIN <- "female + onset_young + mean_asm"                                                                                                       # compact clinical (3 terms + surgery)
L("26 clinical utility of the neutrophil-count PRS (LDpred2-auto, residualised on PC1-10). Patients with every clinical predictor: ", nrow(P), " (DR ", sum(P$dr), ")")
L("full clinical model: sex, onset-age bins, MRI category (missing as a level), EEG (missing as a level), mean strict ASM count, ever CBZ/OXC/PHT/VPA, surgery [+ DR when pooled]; compact clinical model: sex, onset < 18, mean strict ASM count, surgery [+ DR]; PRS-only model: PRS + surgery [+ DR]")
folds <- function(ids) { u <- unique(ids); f <- sample(rep(1:K, length.out = length(u))); setNames(f, u)[ids] }
auc <- function(score, y) { ok <- !is.na(y) & is.finite(score); s <- score[ok]; y <- y[ok]; if (length(unique(y)) < 2) return(NA); r <- rank(s); (sum(r[y == 1]) - sum(y == 1) * (sum(y == 1) + 1) / 2) / (sum(y == 1) * sum(y == 0)) }
lpx <- function(fit, f, nd) { X <- model.matrix(delete.response(terms(f)), data = nd); b <- coef(fit); b[is.na(b)] <- 0; drop(X[, names(b), drop = FALSE] %*% b) }
cidx <- function(d, lp) { d$lp <- lp; concordance(Surv(start, stop, event) ~ lp, data = d, reverse = TRUE)$concordance }
res <- list(); add <- function(...) res[[length(res) + 1]] <<- data.table(...)
boot_delta <- function(ids, fun) { u <- unique(ids); out <- replicate(NB, { b <- sample(u, length(u), replace = TRUE); idx <- unlist(lapply(b, function(x) which(ids == x))); fun(idx) }); quantile(out, c(.025, .975), na.rm = TRUE) }
report <- function(pop, outcome, metric, vC, vP, ci, extra = "") { L(sprintf("   %-42s clinical %.3f | + PRS %.3f | delta %+.3f (95%% CI %+.3f to %+.3f)%s", metric, vC, vP, vP - vC, ci[1], ci[2], extra)); add(population = pop, outcome = outcome, metric = metric, clinical = vC, clinical_prs = vP, delta = vP - vC, lo = ci[1], hi = ci[2]) }
# ==================================================================================================== B1/B2: Model B
cpa <- fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id"))[, .(record_id, start, stop, event, surg_tv)]
for (pop in c("drug-resistant", "all patients")) {
  d <- merge(cpa, P, by = "record_id"); if (pop == "drug-resistant") d <- d[dr == 1]; ex <- if (pop == "all patients") "+ dr" else ""
  FM <- list(clinical = as.formula(paste("Surv(start, stop, event) ~", CLIN, "+ surg_tv", ex)), compact = as.formula(paste("Surv(start, stop, event) ~", CMIN, "+ surg_tv", ex)), prs_only = as.formula(paste("Surv(start, stop, event) ~ prs + surg_tv", ex)))
  FM$clinical_prs <- update(FM$clinical, . ~ . + prs); FM$compact_prs <- update(FM$compact, . ~ . + prs)
  d <- d[order(record_id, start)]; d$spell <- cumsum(c(TRUE, !(d$record_id[-1] == d$record_id[-nrow(d)] & abs(d$start[-1] - d$stop[-nrow(d)]) < 1e-9)))
  sp <- d[, .(first_row = .I[1], start0 = start[1], stop_end = max(stop), ev = max(event)), by = spell]; sp <- sp[start0 == 0]
  sp[, y6 := fifelse(ev == 1 & stop_end <= 0.5, 1L, fifelse(stop_end >= 0.5, 0L, NA_integer_))]
  L("\n==== Model B, ", pop, ": ", uniqueN(d$record_id), " patients, ", nrow(d), " rows, ", sum(d$event), " relapses; spells starting at a seizure ", nrow(sp), " (6-month outcome known for ", sum(!is.na(sp$y6)), ", relapsed by 6 months ", sum(sp$y6, na.rm = TRUE), ")")
  mC <- coxph(update(FM$clinical, . ~ . + cluster(record_id)), data = d); mP <- coxph(update(FM$clinical_prs, . ~ . + cluster(record_id)), data = d); co <- summary(mP)$coefficients["prs", ]
  L(sprintf("   in sample (full clinical + PRS): PRS HR %.2f (%.2f-%.2f) robust p %.5f; naive LR chi2 %.1f (1 df) p %.5f; in-sample C clinical %.3f, clinical + PRS %.3f", co["exp(coef)"], exp(co["coef"] - 1.96 * co["robust se"]), exp(co["coef"] + 1.96 * co["robust se"]), co["Pr(>|z|)"], 2 * (mP$loglik[2] - mC$loglik[2]), pchisq(2 * (mP$loglik[2] - mC$loglik[2]), 1, lower.tail = FALSE), cidx(d, predict(mC, type = "lp")), cidx(d, predict(mP, type = "lp"))))
  OOF <- lapply(FM, function(x) matrix(NA, nrow(d), REP))
  for (r in 1:REP) { f <- folds(d$record_id); for (k in 1:K) { tr <- f != k; te <- f == k; for (nm in names(FM)) { fit <- coxph(FM[[nm]], data = d[tr]); OOF[[nm]][te, r] <- lpx(fit, FM[[nm]], d[te]) } } }
  CI <- sapply(OOF, function(M) mean(apply(M, 2, function(v) cidx(d, v)))); A6 <- sapply(OOF, function(M) mean(apply(M, 2, function(v) auc(v[sp$first_row], sp$y6)), na.rm = TRUE)); ML <- lapply(OOF, rowMeans)
  L(sprintf("   out-of-fold C-index: full clinical %.3f | compact clinical %.3f | PRS only %.3f | full clinical + PRS %.3f | compact clinical + PRS %.3f", CI["clinical"], CI["compact"], CI["prs_only"], CI["clinical_prs"], CI["compact_prs"]))
  L(sprintf("   out-of-fold AUC, relapse within 6 months: full clinical %.3f | compact %.3f | PRS only %.3f | full + PRS %.3f | compact + PRS %.3f", A6["clinical"], A6["compact"], A6["prs_only"], A6["clinical_prs"], A6["compact_prs"]))
  for (pair in list(c("clinical", "clinical_prs", "full clinical"), c("compact", "compact_prs", "compact clinical"))) { a <- pair[1]; b <- pair[2]
    ci <- boot_delta(d$record_id, function(ix) cidx(d[ix], ML[[b]][ix]) - cidx(d[ix], ML[[a]][ix])); report(pop, "Model B relapse hazard", paste0("C-index, ", pair[3], " vs + PRS"), CI[a], CI[b], ci)
    sid <- d$record_id[sp$first_row]; ci <- boot_delta(sid, function(ix) auc(ML[[b]][sp$first_row][ix], sp$y6[ix]) - auc(ML[[a]][sp$first_row][ix], sp$y6[ix])); report(pop, "Model B relapse hazard", paste0("AUC 6-month relapse, ", pair[3], " vs + PRS"), A6[a], A6[b], ci) }
  add(population = pop, outcome = "Model B relapse hazard", metric = "C-index, PRS only", clinical = NA, clinical_prs = CI["prs_only"], delta = NA, lo = NA, hi = NA); add(population = pop, outcome = "Model B relapse hazard", metric = "AUC 6-month relapse, PRS only", clinical = NA, clinical_prs = A6["prs_only"], delta = NA, lo = NA, hi = NA)
  # ---- B2 patient-level relapse rate
  pr <- d[, .(events = sum(event), expo = sum(stop - start), surg = max(surg_tv)), by = record_id]; pr <- merge(pr, P, by = "record_id")[expo > 0]
  for (CS in c("full", "compact")) { CL <- if (CS == "full") CLIN else CMIN; L("   -- ", CS, " clinical set")
  gC <- as.formula(paste("events ~", CL, "+ surg", if (pop == "all patients") "+ dr" else "", "+ offset(log(expo))")); gP <- update(gC, . ~ . + prs)
  nC <- glm.nb(gC, data = pr); nP <- glm.nb(gP, data = pr); L(sprintf("   patient relapse rate (negative binomial, %d patients, %d relapses, %.0f seizure-free years): in-sample PRS rate ratio %.2f (%.2f-%.2f) p %.4f; LR p %.4f", nrow(pr), sum(pr$events), sum(pr$expo), exp(coef(nP)["prs"]), exp(confint.default(nP)["prs", 1]), exp(confint.default(nP)["prs", 2]), summary(nP)$coefficients["prs", 4], pchisq(2 * (logLik(nP) - logLik(nC)), 1, lower.tail = FALSE)))
  pC <- pP <- matrix(NA, nrow(pr), REP); for (r in 1:REP) { f <- folds(pr$record_id); for (k in 1:K) { tr <- f != k; te <- f == k; a <- tryCatch(glm.nb(gC, data = pr[tr]), error = function(e) glm(gC, data = pr[tr], family = quasipoisson())); b <- tryCatch(glm.nb(gP, data = pr[tr]), error = function(e) glm(gP, data = pr[tr], family = quasipoisson())); pC[te, r] <- predict(a, newdata = pr[te], type = "response"); pP[te, r] <- predict(b, newdata = pr[te], type = "response") } }
  devR2 <- function(y, mu, mu0) { dv <- function(m) 2 * sum(ifelse(y > 0, y * log(y / m), 0) - (y - m)); 1 - dv(mu) / dv(mu0) }
  mu0 <- pr$expo * sum(pr$events) / sum(pr$expo); mC_ <- rowMeans(pC); mP_ <- rowMeans(pP); rr <- pr$events / pr$expo
  vC <- mean(sapply(1:REP, function(r) devR2(pr$events, pC[, r], mu0))); vP <- mean(sapply(1:REP, function(r) devR2(pr$events, pP[, r], mu0)))
  ci <- boot_delta(pr$record_id, function(ix) devR2(pr$events[ix], mP_[ix], mu0[ix]) - devR2(pr$events[ix], mC_[ix], mu0[ix])); report(pop, "patient relapse rate", paste0("Poisson deviance R2, ", CS, " clinical vs + PRS"), vC, vP, ci)
  sC <- cor(mC_ / pr$expo, rr, method = "spearman"); sP <- cor(mP_ / pr$expo, rr, method = "spearman"); ci <- boot_delta(pr$record_id, function(ix) cor(mP_[ix] / pr$expo[ix], rr[ix], method = "spearman") - cor(mC_[ix] / pr$expo[ix], rr[ix], method = "spearman")); report(pop, "patient relapse rate", paste0("Spearman predicted vs observed rate, ", CS, " clinical vs + PRS"), sC, sP, ci)
  if (pop == "drug-resistant" && CS == "compact") fwrite(data.table(pred_clin = round(mC_ / pr$expo, 3), pred_prs = round(mP_ / pr$expo, 3), observed = round(rr, 3), expo = round(pr$expo, 2)), file.path(OUT, "26_rate_calibration.csv")) } }
# ==================================================================================================== A1: Model A burden
panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id")); pa <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id"))
pa <- pa[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2 & record_id %in% P$record_id]; pa$dr <- as.integer(pa$severity4 %in% 3:4); pa$surg_year <- pa$surgery_year_extractor; pa$res_flag <- as.integer(pa$resection_ref == 1); pa$res_flag[is.na(pa$res_flag)] <- 0
pcs <- P[, .(record_id, sPC1 = as.numeric(scale(PC1)), sPC2 = as.numeric(scale(PC2)))]; pa <- merge(pa[, .(record_id, dr, surg_year, res_flag)], pcs, by = "record_id")
ob <- merge(panel[record_id %in% pa$record_id], pa, by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, .(dr, sPC1, sPC2, surg_tv)])); fo <- hmm2_fit(D, c("dr", "sPC1", "sPC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(fo$est, D, fo$emax, c(0, 0))
occ <- merge(data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), P, by = "record_id"); occ <- merge(occ, pat, by = "record_id", suffixes = c("", ".p"))
for (pop in c("drug-resistant", "all patients")) { d <- if (pop == "drug-resistant") occ[dr == 1] else occ
  for (CS in c("full", "compact")) { CL <- if (CS == "full") CLIN else CMIN
  qC <- as.formula(paste("frac_O ~", CL, "+ ever_surg", if (pop == "all patients") "+ dr" else "")); qP <- update(qC, . ~ . + prs)
  L("\n==== [", CS, " clinical set] Model A burden (fraction of follow-up ongoing), ", pop, ": ", nrow(d), " patients")
  mP <- glm(qP, data = d, family = quasibinomial(), weights = fu); co <- summary(mP)$coefficients["prs", ]; L(sprintf("   in sample: PRS OR %.2f (%.2f-%.2f) p %.5f", exp(co[1]), exp(co[1] - 1.96 * co[2]), exp(co[1] + 1.96 * co[2]), co[4]))
  pC <- pP <- matrix(NA, nrow(d), REP); for (r in 1:REP) { f <- folds(d$record_id); for (k in 1:K) { tr <- f != k; te <- f == k; a <- glm(qC, data = d[tr], family = quasibinomial(), weights = fu); b <- glm(qP, data = d[tr], family = quasibinomial(), weights = fu); pC[te, r] <- predict(a, newdata = d[te], type = "response"); pP[te, r] <- predict(b, newdata = d[te], type = "response") } }
  wR2 <- function(y, p, w) 1 - sum(w * (y - p)^2) / sum(w * (y - weighted.mean(y, w))^2)
  vC <- mean(sapply(1:REP, function(r) wR2(d$frac_O, pC[, r], d$fu))); vP <- mean(sapply(1:REP, function(r) wR2(d$frac_O, pP[, r], d$fu))); mC_ <- rowMeans(pC); mP_ <- rowMeans(pP)
  ci <- boot_delta(d$record_id, function(ix) wR2(d$frac_O[ix], mP_[ix], d$fu[ix]) - wR2(d$frac_O[ix], mC_[ix], d$fu[ix])); report(pop, "Model A burden", paste0("weighted R2, ", CS, " clinical vs + PRS"), vC, vP, ci)
  yb <- as.integer(d$frac_O > 0.5); vC <- mean(sapply(1:REP, function(r) auc(pC[, r], yb))); vP <- mean(sapply(1:REP, function(r) auc(pP[, r], yb)))
  ci <- boot_delta(d$record_id, function(ix) auc(mP_[ix], yb[ix]) - auc(mC_[ix], yb[ix])); report(pop, "Model A burden", paste0("AUC ongoing > half of follow-up, ", CS, " clinical vs + PRS"), vC, vP, ci, sprintf("  [%d of %d patients]", sum(yb), length(yb)))
  if (pop == "drug-resistant" && CS == "compact") fwrite(data.table(pred_clin = round(mC_, 3), pred_prs = round(mP_, 3), observed = round(d$frac_O, 3), fu = round(d$fu, 2)), file.path(OUT, "26_burden_calibration.csv")) } }
fwrite(rbindlist(res), file.path(OUT, "26_utility.csv")); close(log)
