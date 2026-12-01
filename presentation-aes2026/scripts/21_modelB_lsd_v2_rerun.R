# Pre-registered outcome 2.
suppressPackageStartupMessages({library(data.table); library(survival)})
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, "21_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); zc <- grep("\\.(ldpred2_auto|prscs|lassosum)(_noMHC)?$", names(S), value = TRUE)
clean <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))
clean[, `:=`(age_onset_binned = factor(age_onset_binned, levels = c("0-18", "18-33", "33-51", "51-87")), imaging_category = factor(imaging_category, levels = c("normal", "nonspecific", "other_lesion", "HS")))]
FULL <- c(paste0("PC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal"); res <- list()
hrs <- function(m, v) { co <- summary(m)$coefficients; c(hr = exp(co[v, "coef"]), lo = exp(co[v, "coef"] - 1.96 * co[v, "robust se"]), hi = exp(co[v, "coef"] + 1.96 * co[v, "robust se"]), p = co[v, "Pr(>|z|)"]) }
fmt <- function(lab, h) sprintf("   %-56s HR %.2f (%.2f-%.2f) p %.5f", lab, h[1], h[2], h[3], h[4])
for (tag in c("v1", "v2", "v2day")) {
  cp <- fread(file.path(TR, paste0("modelB_counting_process_", tag, ".csv")), colClasses = list(character = "record_id"))[dr == 1]
  cb <- merge(cp[, .(record_id, start, stop, event, surg_tv, onset_young, PC1, PC2, imputed_any)], S[, c("record_id", zc), with = FALSE], by = "record_id")
  L("\n==== build ", tag, ": DR patients ", uniqueN(cb$record_id), ", rows ", nrow(cb), ", relapses ", sum(cb$event))
  for (k in zc) { cb$zz <- cb[[k]]; m <- coxph(Surv(start, stop, event) ~ zz + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cb); h <- hrs(m, "zz")
    res[[length(res) + 1]] <- data.table(build = tag, score = k, hr = h[1], lo = h[2], hi = h[3], p = h[4], n = uniqueN(cb$record_id), events = m$nevent) }
  # neutrophil lead on this build
  cb$z <- as.numeric(scale(cb$neutrophil_count.ldpred2_auto)); L(" neutrophil-count LDpred2-auto:")
  L(fmt("base (as 09)", hrs(coxph(Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cb), "z")))
  cf <- merge(cb, clean[, c("record_id", FULL), with = FALSE], by = "record_id", suffixes = c("", ".c")); L(fmt("full covariates (PC1-10, onset bins, MRI, EEG, surgery)", hrs(coxph(as.formula(paste("Surv(start, stop, event) ~ z + surg_tv +", paste(FULL, collapse = "+"), "+ cluster(record_id)")), data = cf), "z")))
  L(fmt("dropping patients with a gap-midpoint-imputed relapse", hrs(coxph(Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cb[imputed_any == 0]), "z")))
  x <- cb[order(record_id, start)]; x$spell <- cumsum(c(TRUE, !(x$record_id[-1] == x$record_id[-nrow(x)] & abs(x$start[-1] - x$stop[-nrow(x)]) < 1e-9)))
  sp <- x[, .(start = min(start), stop = max(stop), event = max(event), surg_tv = surg_tv[.N], z = z[1], PC1 = PC1[1], PC2 = PC2[1]), by = .(record_id, spell)]
  fr <- coxph(Surv(start, stop, event) ~ z + PC1 + PC2 + surg_tv + frailty(record_id, distribution = "gamma"), data = sp); b <- coef(fr)["z"]; se <- sqrt(fr$var[1, 1]); L(sprintf("   %-56s HR %.2f (%.2f-%.2f) p %.5f", "gamma-frailty Cox (spells)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se))))
  pz <- unique(cb[, .(record_id, z)]); pz[, tert := cut(z, quantile(z, 0:3 / 3), include.lowest = TRUE, labels = c("T1", "T2", "T3"))]; cb2 <- merge(cb, pz[, .(record_id, tert)], by = "record_id")
  mt <- coxph(Surv(start, stop, event) ~ tert + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cb2); L(fmt("tertile 2 vs 1", hrs(mt, "tertT2"))); L(fmt("tertile 3 vs 1", hrs(mt, "tertT3")))
  for (alt in c("neutrophil_count.prscs", "neutrophil_count.lassosum", "neutrophil_count.ldpred2_auto_noMHC")) { cb$za <- as.numeric(scale(cb[[alt]])); L(fmt(paste0("method check: ", alt), hrs(coxph(Surv(start, stop, event) ~ za + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cb), "za"))) }
}
R <- rbindlist(res); R[, c("trait", "method") := tstrsplit(score, ".", fixed = TRUE)]; R[, control := trait %in% c("GGE", "height", "GGE_manuscript")]; R[control == FALSE, q_bh := p.adjust(p, "BH"), by = .(build, method)]; fwrite(R, file.path(OUT, "21_modelB_builds.csv"))
L("\n==== panel-wide, LDpred2-auto (MHC included): HR per SD, p and BH q on each build; sorted by v2 p")
W <- dcast(R[method == "ldpred2_auto"], trait ~ build, value.var = c("hr", "p", "q_bh")); W <- W[order(p_v2)]
L(sprintf("   %-24s %18s %18s %18s", "trait", "v1 HR (p, q)", "v2 HR (p, q)", "v2day HR (p, q)"))
for (i in seq_len(nrow(W))) L(sprintf("   %-24s %5.2f (%.3f, %s) %5.2f (%.3f, %s) %5.2f (%.3f, %s)", W$trait[i], W$hr_v1[i], W$p_v1[i], ifelse(is.na(W$q_bh_v1[i]), "ctrl", sprintf("%.3f", W$q_bh_v1[i])), W$hr_v2[i], W$p_v2[i], ifelse(is.na(W$q_bh_v2[i]), "ctrl", sprintf("%.3f", W$q_bh_v2[i])), W$hr_v2day[i], W$p_v2day[i], ifelse(is.na(W$q_bh_v2day[i]), "ctrl", sprintf("%.3f", W$q_bh_v2day[i]))))
L("\nmin BH q per build x method (non-control):"); M <- dcast(R[control == FALSE, .(q = min(q_bh)), by = .(build, method)], method ~ build, value.var = "q"); for (i in seq_len(nrow(M))) L(sprintf("   %-22s v1 %.3f  v2 %.3f  v2day %.3f", M$method[i], M$v1[i], M$v2[i], M$v2day[i]))
L("\ncells with BH q < .05 on v2: ", paste(R[build == "v2" & q_bh < .05, paste0(score)], collapse = ", "))
close(log)
