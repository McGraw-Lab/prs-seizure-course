# Pre-specified sensitivity analyses of the relapse model to frequent seizures and inferred dates.
suppressPackageStartupMessages({library(data.table); library(survival)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R")
G <- "/path/to/project/genetic_data"; TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id")); rid <- S$record_id
SC <- c("LDpred2-auto" = "neutrophil_count.ldpred2_auto", "PRS-CS" = "neutrophil_count.prscs", "lassosum" = "neutrophil_count.lassosum")
fl <- fread(file.path(TR, "frequency_flags_104.csv"), colClasses = list(character = "record_id"))
rd <- function(f) merge(fread(file.path(TR, f), colClasses = list(character = "record_id"))[record_id %in% rid, .(record_id, start, stop, event, stage, surg_tv, onset_young, PC1, PC2, dr)], S[, c("record_id", SC), with = FALSE], by = "record_id")
cp <- rd("modelB_counting_process_v2.csv"); cps <- rd("modelB_counting_process_v2stated.csv")
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat$onset_young <- as.integer(pat$age_onset_binned == "0-18")
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, .(dr, PC1, PC2, surg_tv)])); f <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(f$est, D, f$emax, c(0, 0))
occ <- merge(merge(data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pat[, .(record_id, dr, PC1, PC2, onset_young)], by = "record_id"), ob[, .(surg_ever = max(surg_tv)), by = record_id], by = "record_id")[record_id %in% rid]
occ <- merge(occ, S[, c("record_id", SC), with = FALSE], by = "record_id")
log <- file(file.path(OUT, "104b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }; res <- list()
cox <- function(d, k, all) { if (sum(d$event) < 10) return(NULL); m <- coxph(as.formula(paste0("Surv(start, stop, event) ~ ", k, if (all) " + dr" else "", " + onset_young + PC1 + PC2 + surg_tv + cluster(record_id)")), data = d); co <- summary(m)$coefficients[k, ]; c(est = unname(co["coef"]), se = unname(co["robust se"]), p = unname(co["Pr(>|z|)"]), n = uniqueN(d$record_id), ev = m$nevent, py = sum(d$stop - d$start)) }
qb <- function(d, k, all) { m <- glm(as.formula(paste0("frac_O ~ ", k, if (all) " + dr" else "", " + onset_young + PC1 + PC2 + surg_ever")), data = d, family = quasibinomial(), weights = fu); co <- summary(m)$coefficients[k, ]; c(est = unname(co[1]), se = unname(co[2]), p = unname(co[4]), n = sum(complete.cases(d[, .(onset_young)])), ev = NA, py = NA) }
keep <- function(d, flag) if (is.null(flag)) d else d[!(record_id %in% fl$record_id[fl[[flag]] == 1])]
SPEC <- list(list("S0 primary (all eligible patients)", NULL, "v2", 0), list("S1 excluding patients ever daily", "ever_daily", "v2", 0), list("S2 excluding patients ever weekly or daily", "ever_weekly_plus", "v2", 0), list("S3 excluding patients ever monthly or more", "ever_monthly_plus", "v2", 0),
             list("S4 stated dates only", NULL, "stated", 0), list("S5a time since last seizure >= 6 mo", NULL, "v2", 0.5), list("S5b time since last seizure >= 12 mo", NULL, "v2", 1), list("S6 >= 6 mo, excluding ever weekly or daily", "ever_weekly_plus", "v2", 0.5))
for (sp in SPEC) { L("\n== ", sp[[1]]); base <- if (sp[[3]] == "stated") cps else cp; d0 <- keep(base, sp[[2]]); if (sp[[4]] > 0) d0 <- d0[start >= sp[[4]] - 1e-9]
  for (set in c("drug-resistant", "all patients + DR")) { all <- set != "drug-resistant"; d <- if (all) d0 else d0[dr == 1]
    for (mth in names(SC)) { r <- cox(d, SC[mth], all); if (is.null(r)) { L(sprintf("   relapse hazard, %-18s %-12s too few events", set, mth)); next }
      res[[length(res) + 1]] <- data.table(analysis = sp[[1]], outcome = "relapse hazard (HR)", set = set, method = mth, est = exp(r["est"]), lo = exp(r["est"] - 1.96 * r["se"]), hi = exp(r["est"] + 1.96 * r["se"]), p = r["p"], patients = r["n"], events = r["ev"], person_years = round(r["py"]))
      L(sprintf("   relapse hazard, %-18s %-12s HR %.2f (%.2f-%.2f) p %.4f | patients %d, relapses %d, person-years %.0f", set, mth, exp(r["est"]), exp(r["est"] - 1.96 * r["se"]), exp(r["est"] + 1.96 * r["se"]), r["p"], r["n"], r["ev"], r["py"])) }
    if (sp[[3]] == "v2" && sp[[4]] == 0) { o <- keep(occ, sp[[2]]); o <- if (all) o else o[dr == 1]; o <- o[!is.na(onset_young)]
      for (mth in names(SC)) { r <- qb(o, SC[mth], all); res[[length(res) + 1]] <- data.table(analysis = sp[[1]], outcome = "time with ongoing seizures (OR)", set = set, method = mth, est = exp(r["est"]), lo = exp(r["est"] - 1.96 * r["se"]), hi = exp(r["est"] + 1.96 * r["se"]), p = r["p"], patients = nrow(o), events = NA, person_years = NA)
        L(sprintf("   time ongoing,   %-18s %-12s OR %.2f (%.2f-%.2f) p %.4f | patients %d", set, mth, exp(r["est"]), exp(r["est"] - 1.96 * r["se"]), exp(r["est"] + 1.96 * r["se"]), r["p"], nrow(o))) } } } }
L("\n== descriptive: relapse table (v2), all patients, by highest frequency category ever recorded")
cp2 <- merge(cp, fl[, .(record_id, max_freq_code)], by = "record_id", all.x = TRUE); cp2[is.na(max_freq_code), max_freq_code := 0]; cp2[, grp := factor(max_freq_code, levels = c(0, 3, 4, 5), labels = c("never monthly or more", "monthly", "weekly", "daily"))]
for (g in levels(cp2$grp)) { x <- cp2[grp == g]; L(sprintf("   %-22s patients %d, relapses %d, person-years %.0f, relapses per person-year %.2f, mean PRS (LDpred2-auto, SD units) %+.2f", g, uniqueN(x$record_id), sum(x$event), sum(x$stop - x$start), sum(x$event) / sum(x$stop - x$start), mean(x[!duplicated(record_id)][[SC[1]]]))) }
L("   person-years / relapses by stage (all patients, v2): ", paste(sapply(sort(unique(cp$stage)), function(s) sprintf("%s %.0f / %d", s, sum((cp$stop - cp$start)[cp$stage == s]), sum(cp$event[cp$stage == s]))), collapse = "; "))
fwrite(rbindlist(res), file.path(OUT, "104b_results.csv")); close(log)
