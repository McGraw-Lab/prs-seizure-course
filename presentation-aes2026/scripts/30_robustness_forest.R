# Data for the manuscript robustness forest (Fig 4B).
suppressPackageStartupMessages({library(data.table); library(survival)}); ROOT <- "/path/to/project"; G <- file.path(ROOT, "genetic_data"); TR <- file.path(G, "derived/prs_corrected/trajectory")
log <- file(file.path(ROOT, "outputs/immune_prs/30_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S <- fread(file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id"))[, .(record_id, z = neutrophil_count.ldpred2_auto, z_cs = neutrophil_count.prscs, z_ls = neutrophil_count.lassosum, z_nm = neutrophil_count.ldpred2_auto_noMHC)]
cl <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))[, c("record_id", paste0("PC", 3:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal"), with = FALSE]
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]; dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Sex_At_Birth", "Gender_Legal_Sex"))
dem[, female := as.integer(grepl("^F", toupper(ifelse(Sex_At_Birth == "" | is.na(Sex_At_Birth), Gender_Legal_Sex, Sex_At_Birth))))]; sx <- unique(merge(link, dem[, .(EMPI, female)], by = "EMPI")[, .(record_id, female)], by = "record_id")
asm <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict")))[has_med_list == 1, .(myelo = as.integer(any(grepl("carbamazepine|oxcarbazepine|phenytoin|valproate", asm_set_strict))), mean_asm = mean(n_asm_strict)), by = record_id]
ld <- function(b) { cp <- fread(file.path(TR, paste0("modelB_counting_process_", b, ".csv")), colClasses = list(character = "record_id"))[dr == 1]; merge(merge(merge(merge(cp, S, by = "record_id"), cl, by = "record_id"), sx, by = "record_id", all.x = TRUE), asm, by = "record_id", all.x = TRUE) }
fit <- function(d, rhs, z = "z") { m <- coxph(as.formula(paste("Surv(start, stop, event) ~", z, "+", rhs, "+ cluster(record_id)")), data = d); co <- summary(m)$coefficients[z, ]
  c(hr = unname(co["exp(coef)"]), lo = unname(exp(co["coef"] - 1.96 * co["robust se"])), hi = unname(exp(co["coef"] + 1.96 * co["robust se"])), p = unname(co["Pr(>|z|)"]), n = uniqueN(d$record_id), ev = sum(d$event)) }
B <- "onset_young + PC1 + PC2 + surg_tv"; PC <- paste0("PC", 1:10, collapse = " + "); FULLC <- paste("surg_tv + female + age_onset_binned + imaging_category + eeg_any_abnormal +", PC)
v2 <- ld("v2"); v2c <- v2[complete.cases(v2[, .(female, age_onset_binned, imaging_category, eeg_any_abnormal, myelo, mean_asm)])]
rows <- list(); add <- function(sec, lab, r) rows[[length(rows) + 1]] <<- data.table(section = sec, label = lab, t(r))
add("Primary", "Primary model (corrected dates)", fit(v2, B))
add("Adjustment", "+ sex", fit(v2c, paste(B, "+ female"))); add("Adjustment", "+ PCs 3-10", fit(v2c, paste("onset_young + surg_tv + female +", PC)))
add("Adjustment", "+ onset age, MRI, EEG", fit(v2c, FULLC)); add("Adjustment", "+ ASM count and class", fit(v2c, paste(FULLC, "+ myelo + mean_asm")))
x <- v2c[order(record_id, start)]; x$spell <- cumsum(c(TRUE, !(x$record_id[-1] == x$record_id[-nrow(x)] & abs(x$start[-1] - x$stop[-nrow(x)]) < 1e-9)))
sp <- x[, c(.(start = min(start), stop = max(stop), event = max(event), surg_tv = surg_tv[.N]), lapply(.SD, `[`, 1)), by = .(record_id, spell), .SDcols = c("z", "female", "age_onset_binned", "imaging_category", "eeg_any_abnormal", "myelo", "mean_asm", paste0("PC", 1:10))]
fr <- coxph(as.formula(paste("Surv(start, stop, event) ~ z +", FULLC, "+ myelo + mean_asm + frailty(record_id, distribution = 'gamma')")), data = sp); b <- unname(coef(fr)["z"]); se <- sqrt(fr$var[1, 1])
add("Adjustment", "Fully adjusted, gamma frailty", c(hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)), n = uniqueN(sp$record_id), ev = sum(sp$event)))
add("Seizure dates", "Original dates (uncorrected)", fit(ld("v1"), B)); add("Seizure dates", "Exactly dated seizures only", fit(ld("v2day"), B))
imp <- unique(v2[imputed_any == 1]$record_id); add("Seizure dates", "Excluding patients with an imputed relapse", fit(v2[!record_id %in% imp], B))
add("Score construction", "PRS-CS", fit(v2, B, "z_cs")); add("Score construction", "lassosum", fit(v2, B, "z_ls")); add("Score construction", "LDpred2-auto, MHC excluded", fit(v2, B, "z_nm"))
for (bd in c("v1", "v2day")) { d <- ld(bd); for (zz in c("z_cs", "z_ls")) L(sprintf("   [%s] %s HR %.2f p %.4f", bd, zz, fit(d, B, zz)["hr"], fit(d, B, zz)["p"])) }
R <- rbindlist(rows); fwrite(R, file.path(ROOT, "outputs/immune_prs/30_robustness_forest.csv"))
L("30 robustness forest: neutrophil-count PRS, Model B relapse HR per SD, drug-resistant patients")
for (i in seq_len(nrow(R))) L(sprintf("   %-20s %-44s HR %.2f (%.2f-%.2f) p %.5f  n %d, relapses %d", R$section[i], R$label[i], R$hr[i], R$lo[i], R$hi[i], R$p[i], R$n[i], R$ev[i])); close(log)
