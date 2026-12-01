# Instrument check — does the neutrophil-count PRS predict note-recorded absolute neutrophil counts in our patients? Primary.
suppressPackageStartupMessages({library(data.table); library(sandwich)})
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, "23b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
V <- fread(file.path(DER, "note_cbc_values.csv"), colClasses = list(character = "record_id")); S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id"))
clean <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))[, c("record_id", paste0("PC", 1:10)), with = FALSE]
asm <- fread(file.path(G, "derived/prs_corrected/trajectory/asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict")))
mye <- asm[, .(myelo_asm = as.integer(any(grepl("carbamazepine|oxcarbazepine|phenytoin|valproate", asm_set_strict)))), by = record_id]
sc <- grep("^(neutrophil_count|lymphocyte_count|monocyte_count|eosinophil_count|height|GGE)\\.(ldpred2_auto|prscs|lassosum)(_noMHC)?$", names(S), value = TRUE)
patlev <- function(v, outpatient) { x <- if (outpatient) v[ed == 0] else v; x[, .(anc = median(log(anc), na.rm = TRUE), alc = median(log(alc), na.rm = TRUE), nlr = median(log(nlr), na.rm = TRUE), n_anc = sum(!is.na(anc)), n_alc = sum(!is.na(alc)), age = median(age, na.rm = TRUE), sex = sex[1]), by = record_id] }
fit <- function(d, y, k, extra = NULL) { d <- d[is.finite(d[[y]]) & !is.na(d$age)]; d$z <- as.numeric(scale(d[[k]])); f <- as.formula(paste(y, "~ z + sex + age +", paste(c(paste0("PC", 1:10), extra), collapse = "+"))); m <- lm(f, data = d); m0 <- lm(update(f, . ~ . - z), data = d)
  co <- summary(m)$coefficients["z", ]; pr2 <- (sum(resid(m0)^2) - sum(resid(m)^2)) / sum(resid(m0)^2); c(b = unname(co[1]), se = unname(co[2]), p = unname(co[4]), n = nrow(d), pr2 = pr2) }
res <- list()
for (op in c(TRUE, FALSE)) { P <- merge(merge(patlev(V, op), S[, c("record_id", sc), with = FALSE], by = "record_id"), clean, by = "record_id"); P <- merge(P, mye, by = "record_id", all.x = TRUE); P[is.na(myelo_asm), myelo_asm := 0L]
  for (y in c("anc", "alc", "nlr")) for (k in sc) { r <- fit(P, y, k); res[[length(res) + 1]] <- data.table(values = if (op) "outpatient" else "all notes", outcome = y, score = k, adj = "sex+age+PC1-10", b = r["b"], se = r["se"], p = r["p"], n = r["n"], partial_r2 = r["pr2"]) }
  for (y in c("anc", "nlr")) for (k in grep("^neutrophil_count", sc, value = TRUE)) { r <- fit(P, y, k, "myelo_asm"); res[[length(res) + 1]] <- data.table(values = if (op) "outpatient" else "all notes", outcome = y, score = k, adj = "+ ever CBZ/OXC/PHT/VPA", b = r["b"], se = r["se"], p = r["p"], n = r["n"], partial_r2 = r["pr2"]) }
  if (op) { P$z <- as.numeric(scale(P$neutrophil_count.ldpred2_auto)); P[, tert := cut(z, quantile(z, 0:3 / 3), include.lowest = TRUE, labels = c("T1", "T2", "T3"))]; fwrite(P[is.finite(anc), .(z = round(z, 2), anc_median = round(exp(anc), 2), n_anc, tert)][order(z)], file.path(OUT, "23b_scatter.csv"))
    L("outpatient patient-level medians by neutrophil-PRS tertile (ANC x10^3/uL): ", paste(P[is.finite(anc), sprintf("%s %.2f (n %d)", tert[1], exp(median(anc)), .N), by = tert][order(tert)]$V1, collapse = "; "))
    L("   ever exposed to CBZ/OXC/PHT/VPA (320 table): ", sum(P$myelo_asm), " of ", nrow(P), "; their median outpatient ANC ", sprintf("%.2f vs %.2f", exp(median(P[myelo_asm == 1 & is.finite(anc)]$anc)), exp(median(P[myelo_asm == 0 & is.finite(anc)]$anc)))) } }
# per-note cluster-robust (outpatient notes), neutrophil and lymphocyte LDpred2
Vn <- merge(merge(V[ed == 0], S[, c("record_id", sc), with = FALSE], by = "record_id"), clean, by = "record_id")
for (pair in list(c("anc", "neutrophil_count.ldpred2_auto"), c("alc", "lymphocyte_count.ldpred2_auto"), c("anc", "height.ldpred2_auto"))) { y <- pair[1]; k <- pair[2]; d <- Vn[is.finite(get(y)) & !is.na(age)]; d$ly <- log(d[[y]]); d$z <- (d[[k]] - mean(S[[k]])) / sd(S[[k]])
  m <- lm(as.formula(paste("ly ~ z + sex + age +", paste(paste0("PC", 1:10), collapse = "+"))), data = d); vc <- vcovCL(m, cluster = ~record_id); b <- coef(m)["z"]; se <- sqrt(vc["z", "z"])
  res[[length(res) + 1]] <- data.table(values = "outpatient, per note (cluster-robust)", outcome = y, score = k, adj = "sex+age+PC1-10", b = b, se = se, p = 2 * pnorm(-abs(b / se)), n = nrow(d), partial_r2 = NA) }
R <- rbindlist(res); R[, `:=`(pct = 100 * (exp(b) - 1), lo = 100 * (exp(b - 1.96 * se) - 1), hi = 100 * (exp(b + 1.96 * se) - 1))]; fwrite(R, file.path(OUT, "23b_instrument.csv"))
L("\n== % change in the note-recorded count per SD of score (log-scale linear regression; sex, age, PC1-10)")
for (v in unique(R$values)) for (y in c("anc", "alc", "nlr")) { x <- R[values == v & outcome == y]; if (!nrow(x)) next; L("\n-- ", toupper(y), " | ", v, " (patients/notes ", x$n[1], ")")
  for (i in seq_len(nrow(x))) L(sprintf("   %-40s %-26s %+6.1f%% (%+.1f to %+.1f)  p %.4f%s", x$score[i], x$adj[i], x$pct[i], x$lo[i], x$hi[i], x$p[i], if (!is.na(x$partial_r2[i])) sprintf("  partial R2 %.3f", x$partial_r2[i]) else "")) }
close(log)
