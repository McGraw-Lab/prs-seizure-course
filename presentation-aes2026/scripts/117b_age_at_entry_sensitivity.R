# Age at the first determinable visit as a sensitivity covariate in the four primary cells.
suppressPackageStartupMessages({library(data.table); library(survival)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R")
G <- "/path/to/project/genetic_data"; TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
SC <- c("LDpred2-auto" = "neutrophil_count.ldpred2_auto", "PRS-CS" = "neutrophil_count.prscs", "lassosum" = "neutrophil_count.lassosum")
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id")); rid <- S$record_id
rd <- function(f) merge(fread(file.path(TR, f), colClasses = list(character = "record_id"))[record_id %in% rid, .(record_id, start, stop, event, stage, surg_tv, onset_young, PC1, PC2, dr)], S[, c("record_id", SC), with = FALSE], by = "record_id")
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat$onset_young <- as.integer(pat$age_onset_binned == "0-18")
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, .(dr, PC1, PC2, surg_tv)])); f <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(f$est, D, f$emax, c(0, 0))
occ <- merge(merge(data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pat[, .(record_id, dr, PC1, PC2, onset_young)], by = "record_id"), ob[, .(surg_ever = max(surg_tv)), by = record_id], by = "record_id")[record_id %in% rid]
occ <- merge(occ, S[, c("record_id", SC), with = FALSE], by = "record_id")
cp <- rd("modelB_counting_process_v2.csv"); ROOT <- "/path/to/project"
pl <- fread(file.path(TR, "panel_long_lsd_v2.csv"), colClasses = list(character = "record_id"))[state != "U", .(nd1 = as.Date(min(substr(note_date, 1, 10)))), by = record_id]
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]
dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Date_of_Birth")); dem[, dob := as.Date(Date_of_Birth, tryFormats = c("%m/%d/%Y", "%Y-%m-%d"))]
ag <- merge(pl, unique(merge(link, dem[, .(EMPI, dob)], by = "EMPI")[, .(record_id, dob)], by = "record_id"), by = "record_id"); ag[, A := as.numeric(nd1 - dob) / 365.25 / 10]
cp <- merge(cp, ag[, .(record_id, A)], by = "record_id", all.x = TRUE); occ <- merge(occ, ag[, .(record_id, A)], by = "record_id", all.x = TRUE); occ <- occ[!is.na(onset_young)]
log <- file(file.path(OUT, "117b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }; res <- list()
L("=== 117b: age at the first determinable visit (per 10 y) added to the four primary cells ===")
L(sprintf("age missing: relapse table patients %d of %d; time-ongoing patients %d of %d; median age at entry %.0f y (IQR %.0f-%.0f)", uniqueN(cp[is.na(A)]$record_id), uniqueN(cp$record_id), sum(is.na(occ$A)), nrow(occ), 10 * median(occ$A, na.rm = TRUE), 10 * quantile(occ$A, .25, na.rm = TRUE), 10 * quantile(occ$A, .75, na.rm = TRUE)))
out <- function(outcome, set, mth, model, term, b, se, p, n, sc) { res[[length(res) + 1]] <<- data.table(outcome = outcome, set = set, method = mth, model = model, term = term, est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = p, patients = n)
  L(sprintf("   %-16s %-18s %-12s %-22s %-16s %s %.2f (%.2f-%.2f) p %.4f | patients %d", outcome, set, mth, model, term, sc, exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p, n)) }
for (set in c("drug-resistant", "all patients + DR")) { all <- set != "drug-resistant"; d <- if (all) cp else cp[dr == 1]; d <- d[!is.na(A)]; o <- if (all) occ else occ[dr == 1]; o <- o[!is.na(A)]
  for (mth in names(SC)) { k <- SC[mth]; for (wa in c(FALSE, TRUE)) { lab <- if (wa) "+ age at entry" else "primary covariates"
    m <- coxph(as.formula(paste0("Surv(start, stop, event) ~ ", k, if (wa) " + A" else "", if (all) " + dr" else "", " + onset_young + PC1 + PC2 + surg_tv + cluster(record_id)")), data = d); co <- summary(m)$coefficients
    out("relapse hazard", set, mth, lab, "PRS per SD", co[k, "coef"], co[k, "robust se"], co[k, "Pr(>|z|)"], uniqueN(d$record_id), "HR"); if (wa) out("relapse hazard", set, mth, lab, "age per 10 y", co["A", "coef"], co["A", "robust se"], co["A", "Pr(>|z|)"], uniqueN(d$record_id), "HR")
    g <- glm(as.formula(paste0("frac_O ~ ", k, if (wa) " + A" else "", if (all) " + dr" else "", " + onset_young + PC1 + PC2 + surg_ever")), data = o, family = quasibinomial(), weights = fu); cg <- summary(g)$coefficients
    out("time ongoing", set, mth, lab, "PRS per SD", cg[k, 1], cg[k, 2], cg[k, 4], nrow(o), "OR"); if (wa) out("time ongoing", set, mth, lab, "age per 10 y", cg["A", 1], cg["A", 2], cg["A", 4], nrow(o), "OR") } } }
fwrite(rbindlist(res), file.path(OUT, "117b_results.csv")); close(log)
