# Both hypotheses under ONE full covariate set for every outcome column, corrected Model B build (v2).
suppressPackageStartupMessages({library(data.table); library(survival); library(brglm2)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R")
ROOT <- "/path/to/project"; G <- file.path(ROOT, "genetic_data"); DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- file.path(ROOT, "outputs/immune_prs")
log <- file(file.path(OUT, "29_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S1 <- fread(file.path(DER, "epilepsy_scores_matrix.csv"), colClasses = list(character = "record_id")); S2 <- fread(file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id"))
z2 <- grep("\\.(ldpred2_auto|prscs|lassosum)$", names(S2), value = TRUE); S2 <- S2[, c("record_id", z2), with = FALSE]
S <- merge(S1, S2, by = "record_id"); fam <- c(setNames(rep("H1", ncol(S1) - 1), setdiff(names(S1), "record_id")), setNames(rep("H2", length(z2)), z2)); zc <- names(fam)
clean <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))
clean[, `:=`(age_onset_binned = factor(age_onset_binned, levels = c("0-18", "18-33", "33-51", "51-87")), imaging_category = factor(imaging_category, levels = c("normal", "nonspecific", "other_lesion", "HS")))]
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]
dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Sex_At_Birth", "Gender_Legal_Sex"))
dem[, female := as.integer(grepl("^F", toupper(ifelse(Sex_At_Birth == "" | is.na(Sex_At_Birth), Gender_Legal_Sex, Sex_At_Birth))))]; sx <- unique(merge(link, dem[, .(EMPI, female)], by = "EMPI")[, .(record_id, female)], by = "record_id")
asm <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict")))[has_med_list == 1, .(myelo = as.integer(any(grepl("carbamazepine|oxcarbazepine|phenytoin|valproate", asm_set_strict))), mean_asm = mean(n_asm_strict)), by = record_id]
pat0 <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); surgflag <- pat0[, .(record_id, surg_any = as.integer(!is.na(surgery_year_extractor) | (!is.na(resection_ref) & resection_ref == 1)))]
cv <- merge(merge(clean[, c("record_id", "severity4", paste0("PC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal", "resection"), with = FALSE], sx, by = "record_id", all.x = TRUE), surgflag, by = "record_id", all.x = TRUE)
cv[is.na(surg_any), surg_any := as.integer(!is.na(resection) & resection == 1)]; cv <- merge(cv, asm, by = "record_id", all.x = TRUE)
BASE <- c("female", paste0("PC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal"); FULL_X <- c(BASE, "surg_any"); ASMV <- c("mean_asm", "myelo")
res <- list(); add <- function(k, o, spec, est, se, p, n, ev) res[[length(res) + 1]] <<- data.table(score = k, family = fam[[k]], outcome = o, covset = spec, est = est, se = se, p = p, n = n, events = ev)
# ---- cross-sectional (Firth, profile-likelihood test) ----
d0 <- merge(cv, S, by = "record_id"); d0$dr <- as.integer(d0$severity4 %in% 3:4); d0$L4 <- as.integer(d0$severity4 == 4)
panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id")); us <- panel[state != "U"][order(record_id, t_years)]; last <- us[, .(last_state = state[.N]), by = record_id]
d0 <- merge(d0, last, by = "record_id", all.x = TRUE); d0$concordant <- as.integer((d0$L4 == 1 & d0$last_state == "O") | (d0$L4 == 0 & d0$last_state == "S"))
firth <- function(y, x, d, cov) { dd <- d[complete.cases(d[, c(y, x, cov), with = FALSE])]; f <- glm(as.formula(paste(y, "~", x, "+", paste(cov, collapse = "+"))), data = dd, family = binomial(), method = "brglmFit"); f0 <- update(f, as.formula(paste(". ~ . -", x))); co <- summary(f)$coefficients[x, ]; c(unname(co[1]), unname(co[2]), pchisq(2 * (as.numeric(logLik(f)) - as.numeric(logLik(f0))), 1, lower.tail = FALSE), nrow(dd), sum(dd[[y]])) }
for (k in zc) { for (oc in list(list("1 drug resistance", "dr", d0), list("4 L4 vs L3 (DR)", "L4", d0[dr == 1]), list("4c L4 vs L3, label-concordant", "L4", d0[dr == 1 & concordant == 1]))) {
  r <- tryCatch(firth(oc[[2]], k, oc[[3]], FULL_X), error = function(e) rep(NA, 5)); add(k, oc[[1]], "full", r[1], r[2], r[3], r[4], r[5]) } }
L("cross-sectional done")
# ---- Model B (DR) ----
cp <- fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id"))[dr == 1, .(record_id, start, stop, event, surg_tv)]
cb <- merge(merge(cp, cv, by = "record_id"), S, by = "record_id"); MB <- c(BASE, "surg_tv")
for (spec in c("full", "full+ASM")) { cov <- if (spec == "full") MB else c(MB, ASMV); dd <- cb[complete.cases(cb[, cov, with = FALSE])]
  for (k in zc) { m <- coxph(as.formula(paste("Surv(start, stop, event) ~", k, "+", paste(cov, collapse = "+"), "+ cluster(record_id)")), data = dd); co <- summary(m)$coefficients[k, ]
    add(k, "2 Model B relapse hazard (DR)", spec, co["coef"], co["robust se"], co["Pr(>|z|)"], uniqueN(dd$record_id), m$nevent) } }
L("Model B done")
# ---- occupancy (same base Model A fit as 09) ----
pat <- pat0[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = ob[, .(dr, PC1, PC2, surg_tv)]); f <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(f$est, D, f$emax, c(0, 0))
occ <- data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu); occ <- merge(merge(merge(occ, pat[, .(record_id, dr)], by = "record_id"), cv[, !"severity4"], by = "record_id"), S, by = "record_id")
for (spec in c("full", "full+ASM")) { cov <- if (spec == "full") FULL_X else c(FULL_X, ASMV)
  for (sub in c("DR", "all")) { dd <- if (sub == "DR") occ[dr == 1] else occ; cc <- if (sub == "all") c(cov, "dr") else cov; dd <- dd[complete.cases(dd[, cc, with = FALSE])]
    for (k in zc) { mq <- glm(as.formula(paste("frac_O ~", k, "+", paste(cc, collapse = "+"))), data = dd, family = quasibinomial(), weights = fu); co <- summary(mq)$coefficients[k, ]
      add(k, paste0("3 fraction of follow-up ongoing (", sub, ")"), spec, co[1], co[2], co[4], nrow(dd), NA) } } }
R <- rbindlist(res); R[, c("trait", "method") := tstrsplit(score, ".", fixed = TRUE)]; R[, `:=`(effect = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]; R[, control := trait %in% c("GGE", "height")]
R[control == FALSE, q_bh := p.adjust(p, "BH"), by = .(family, outcome, method, covset)]; fwrite(R, file.path(OUT, "29_full_covariates.csv"))
L("29 full covariate set: ", length(zc), " scores (H1 ", sum(fam == "H1"), ", H2 ", sum(fam == "H2"), "); FULL = sex + PC1-10 + onset bins + MRI + EEG + surgery; FULL+ASM adds mean strict ASM count + ever CBZ/OXC/PHT/VPA (longitudinal only)")
for (o in unique(R$outcome)) for (cs in unique(R[outcome == o]$covset)) { x <- R[outcome == o & covset == cs]; L(sprintf("\n== %s [%s]  n %s", o, cs, paste(unique(x$n), collapse = "/")))
  y <- x[family == "H1"][order(method, p)]; for (i in seq_len(nrow(y))) L(sprintf("   H1 %-24s %-13s %.2f (%.2f-%.2f) p %.4f q %.3f%s", y$trait[i], y$method[i], y$effect[i], y$lo[i], y$hi[i], y$p[i], y$q_bh[i], if (!is.na(y$q_bh[i]) && y$q_bh[i] < .05) "  <-- BH" else ""))
  y <- x[family == "H2" & (q_bh < .05 | p < .01 | control | trait == "neutrophil_count")][order(method, p)]; for (i in seq_len(nrow(y))) L(sprintf("   H2 %-24s %-13s %.2f (%.2f-%.2f) p %.4f %s%s", y$trait[i], y$method[i], y$effect[i], y$lo[i], y$hi[i], y$p[i], if (y$control[i]) "(control)" else sprintf("q %.3f", y$q_bh[i]), if (!is.na(y$q_bh[i]) && y$q_bh[i] < .05) "  <-- BH" else "")) }
close(log)
