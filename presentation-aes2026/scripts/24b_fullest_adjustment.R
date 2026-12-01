# The neutrophil lead on the corrected Model B build (v2, DR) under successively fuller adjustment, for the paper's covariate review.
suppressPackageStartupMessages({library(data.table); library(survival)}); ROOT <- "/path/to/project"; G <- file.path(ROOT, "genetic_data"); TR <- file.path(G, "derived/prs_corrected/trajectory")
log <- file(file.path(ROOT, "outputs/immune_prs/24b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id"))[, .(record_id, z = neutrophil_count.ldpred2_auto)]
cp <- merge(fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id"))[dr == 1, .(record_id, start, stop, event, surg_tv, onset_young)], S, by = "record_id")
cl <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))[, c("record_id", paste0("PC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal"), with = FALSE]
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]; dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Sex_At_Birth", "Gender_Legal_Sex"))
dem[, female := as.integer(grepl("^F", toupper(ifelse(Sex_At_Birth == "" | is.na(Sex_At_Birth), Gender_Legal_Sex, Sex_At_Birth))))]; sx <- unique(merge(link, dem[, .(EMPI, female)], by = "EMPI")[, .(record_id, female)], by = "record_id")
asm <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict")))[has_med_list == 1, .(myelo = as.integer(any(grepl("carbamazepine|oxcarbazepine|phenytoin|valproate", asm_set_strict))), mean_asm = mean(n_asm_strict)), by = record_id]
d <- merge(merge(merge(cp, cl, by = "record_id"), sx, by = "record_id", all.x = TRUE), asm, by = "record_id", all.x = TRUE)
d <- d[complete.cases(d[, .(female, age_onset_binned, imaging_category, eeg_any_abnormal, myelo, mean_asm)])]
L("24b: DR patients with every covariate ", uniqueN(d$record_id), ", relapses ", sum(d$event), " (same analysis set for every row)")
specs <- list("base (09): onset<18 + PC1-2 + surgery" = "onset_young + PC1 + PC2 + surg_tv", "+ sex" = "onset_young + PC1 + PC2 + surg_tv + female", "+ PC3-10" = paste("onset_young + surg_tv + female +", paste0("PC", 1:10, collapse = "+")),
  "+ onset bins + MRI category + EEG (replacing onset<18)" = paste("surg_tv + female + age_onset_binned + imaging_category + eeg_any_abnormal +", paste0("PC", 1:10, collapse = "+")),
  "+ ASM (ever CBZ/OXC/PHT/VPA, mean strict ASM count)" = paste("surg_tv + female + age_onset_binned + imaging_category + eeg_any_abnormal + myelo + mean_asm +", paste0("PC", 1:10, collapse = "+")))
for (nm in names(specs)) { m <- coxph(as.formula(paste("Surv(start, stop, event) ~ z +", specs[[nm]], "+ cluster(record_id)")), data = d); co <- summary(m)$coefficients["z", ]
  L(sprintf("   %-58s HR %.2f (%.2f-%.2f) p %.5f", nm, co["exp(coef)"], exp(co["coef"] - 1.96 * co["robust se"]), exp(co["coef"] + 1.96 * co["robust se"]), co["Pr(>|z|)"])) }
x <- d[order(record_id, start)]; x$spell <- cumsum(c(TRUE, !(x$record_id[-1] == x$record_id[-nrow(x)] & abs(x$start[-1] - x$stop[-nrow(x)]) < 1e-9)))
sp <- x[, c(.(start = min(start), stop = max(stop), event = max(event), surg_tv = surg_tv[.N]), lapply(.SD, `[`, 1)), by = .(record_id, spell), .SDcols = c("z", "female", "age_onset_binned", "imaging_category", "eeg_any_abnormal", "myelo", "mean_asm", paste0("PC", 1:10))]
fr <- coxph(as.formula(paste("Surv(start, stop, event) ~ z + surg_tv + female + age_onset_binned + imaging_category + eeg_any_abnormal + myelo + mean_asm +", paste0("PC", 1:10, collapse = "+"), "+ frailty(record_id, distribution = 'gamma')")), data = sp)
b <- coef(fr)["z"]; se <- sqrt(fr$var[1, 1]); L(sprintf("   %-58s HR %.2f (%.2f-%.2f) p %.5f", "fullest set, gamma-frailty Cox (spells)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se)))); close(log)
