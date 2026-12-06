# Trial emulation in the discovery cohort.
suppressPackageStartupMessages({library(data.table); library(survival)})
G <- "/path/to/project/genetic_data"; TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"; set.seed(107)
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id")); rid <- S$record_id
SC <- c("LDpred2-auto" = "neutrophil_count.ldpred2_auto", "PRS-CS" = "neutrophil_count.prscs", "lassosum" = "neutrophil_count.lassosum")
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id", character = "note_date"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2 & record_id %in% rid]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat$onset_young <- as.integer(pat$age_onset_binned == "0-18")
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag, onset_young)], by = "record_id")[order(record_id, t_years)]; ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12; ob$surg <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$d <- as.Date(substr(ob$note_date, 1, 10))
fq <- fread(file.path(TR, "noteday_frequency_107.csv"), colClasses = list(character = c("record_id", "note_date"))); ob <- merge(ob, fq[, .(record_id, note_date = substr(note_date, 1, 10), freq_cat)], by.x = c("record_id", "note_date"), by.y = c("record_id", "note_date"), all.x = TRUE)[order(record_id, d)]
ob[is.na(freq_cat), freq_cat := "not_stated"]
sz <- fread(file.path(TR, "modelB_seizures_v2.csv"), colClasses = list(character = "record_id")); sz$sd <- as.Date(substr(as.character(sz$date), 1, 10))
## candidate index note-days: state O with at least one later note-day
ob[, last_d := max(d), by = record_id]; ob[, i := seq_len(.N), by = record_id]
prev_state <- function(st) { out <- character(length(st)); last <- "none"; for (j in seq_along(st)) { out[j] <- last; if (st[j] %in% c("S", "O")) last <- st[j] }; out }
ob[, prev := prev_state(state), by = record_id]
cand <- ob[state == "O" & d < last_d]
one <- function(r) { id <- r$record_id; d0 <- r$d; s <- sz[record_id == id & sd > d0]$sd; end <- min(r$last_d, d0 + 365); ev <- length(s) > 0 && min(s) <= end; tA <- as.numeric((if (ev) min(s) else end) - d0) / 365.25
  w <- ob[record_id == id & d >= d0 + 91 & d <= d0 + 456 & state %in% c("S", "O")]; yB <- if (nrow(w)) as.integer(w$state[1] == "O") else NA_integer_; data.table(tA = pmax(tA, 1 / 365.25), eA = as.integer(ev), yB = yB) }
E <- cbind(cand[, .(record_id, d, dr, PC1, PC2, onset_young, surg, freq_cat, prev)], rbindlist(lapply(seq_len(nrow(cand)), function(k) one(cand[k]))))
E <- merge(E, S[, c("record_id", SC), with = FALSE], by = "record_id")[!is.na(onset_young)][order(record_id, d)]; E$freq_cat <- factor(E$freq_cat, levels = c("lt_monthly", "monthly_plus", "not_stated")); E$prev <- factor(E$prev, levels = c("O", "S", "none"))
for (k in SC) E[[k]] <- E[[k]] / sd(S[[k]])          # per SD of the 307-patient distribution (already SD 1; kept explicit)
F1 <- E[!duplicated(record_id)]
log <- file(file.path(OUT, "107b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }; res <- list(); m5 <- function(n) if (n > 0 && n < 5) "<5" else as.character(n)
L("== 107b trial emulation: index = first note-day with ongoing seizures followed by a later note-day")
L(sprintf("patients with an index visit: %d (drug-resistant %d); outcome A events within 12 months: %d; median follow-up for A %.2f y", nrow(F1), sum(F1$dr), sum(F1$eA), median(F1$tA)))
L(sprintf("outcome B available (determinable note-day 3-15 months after index): %d patients; ongoing at follow-up: %d (%.0f%%)", sum(!is.na(F1$yB)), sum(F1$yB, na.rm = TRUE), 100 * mean(F1$yB, na.rm = TRUE)))
L("frequency at index: ", paste(sprintf("%s %s", levels(F1$freq_cat), sapply(table(F1$freq_cat), m5)), collapse = "; "), " | previous determinable state: ", paste(sprintf("%s %s", levels(F1$prev), sapply(table(F1$prev), m5)), collapse = "; "))
L(sprintf("all eligible index note-days (sensitivity): %d in %d patients", nrow(E), uniqueN(E$record_id)))
rhs <- function(set, all, d) { v <- c("onset_young", "PC1", "PC2", "surg", if (all) "dr"); if (set == "trial") v <- c(v, "freq_cat", "prev"); v <- v[sapply(v, function(x) uniqueN(d[[x]]) > 1)]; paste(v, collapse = " + ") }
fitA <- function(d, k, set, all, cl = FALSE) coxph(as.formula(paste0("Surv(tA, eA) ~ ", k, " + ", rhs(set, all, d), if (cl) " + cluster(record_id)")), data = d)
fitB <- function(d, k, set, all) glm(as.formula(paste0("yB ~ ", k, " + ", rhs(set, all, d))), data = d[!is.na(yB)], family = binomial())
pev <- function(b, d, k, set, all, sig2) { rz <- resid(lm(as.formula(paste0(k, " ~ ", rhs(set, all, d))), data = d)); v <- b^2 * var(rz); v / (v + sig2) }
p12 <- function(m, d) { bh <- basehaz(m, centered = FALSE); H0 <- max(bh$hazard[bh$time <= 1]); lp <- predict(m, newdata = d, type = "lp", reference = "zero"); 1 - exp(-H0 * exp(lp)) }
enrich <- function(d, k, set, all) { m <- fitA(d, k, set, all); p <- p12(m, d); z <- d[[k]]; c(all = mean(p), half = mean(p[z >= median(z)]), fifth = mean(p[z >= quantile(z, .8)])) }
boot <- function(d, f, B = 2000) { ids <- unique(d$record_id); idx <- split(seq_len(nrow(d)), d$record_id); o <- replicate(B, { s <- sample(ids, replace = TRUE); tryCatch(f(d[unlist(idx[s])]), error = function(e) NA, warning = function(w) NA) }); if (is.matrix(o)) apply(o, 1, quantile, c(.025, .975), na.rm = TRUE) else quantile(o, c(.025, .975), na.rm = TRUE) }
run <- function(d, label, cl = FALSE, derive = TRUE) { L("\n== ", label)
  for (pop in c("drug-resistant", "all patients + DR", "DR, monthly or more at index")) { all <- pop == "all patients + DR"; dd <- if (all) d else d[dr == 1]; if (pop == "DR, monthly or more at index") dd <- dd[freq_cat == "monthly_plus"]
    if (uniqueN(dd$record_id) < 30) { L(sprintf("   %-30s fewer than 30 patients; not fitted", pop)); next }
    for (set in c("standard", "trial")) { if (pop == "DR, monthly or more at index" && set == "trial") dd2 <- copy(dd) else dd2 <- dd
      for (mth in names(SC)) { k <- SC[mth]
        mA <- fitA(dd2, k, set, all, cl); co <- summary(mA)$coefficients[k, ]; se <- co[if (cl) "robust se" else "se(coef)"]; b <- co["coef"]
        L(sprintf("   %-30s %-8s %-12s A next seizure   HR %.2f (%.2f-%.2f) p %.3f | patients %d, events %d", pop, set, mth, exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), co["Pr(>|z|)"], uniqueN(dd2$record_id), mA$nevent))
        res[[length(res) + 1]] <<- data.table(analysis = label, population = pop, baseline = set, method = mth, outcome = "A next seizure within 12 mo (HR)", est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = co["Pr(>|z|)"], patients = uniqueN(dd2$record_id), events = mA$nevent)
        if (!cl) { db <- dd2[!is.na(yB)]; if (nrow(db) >= 30 && min(table(db$yB)) >= 10) { mB <- fitB(dd2, k, set, all); cb <- summary(mB)$coefficients[k, ]
          L(sprintf("   %-30s %-8s %-12s B ongoing at f/u OR %.2f (%.2f-%.2f) p %.3f | patients %d, ongoing %d", pop, set, mth, exp(cb[1]), exp(cb[1] - 1.96 * cb[2]), exp(cb[1] + 1.96 * cb[2]), cb[4], nrow(db), sum(db$yB)))
          res[[length(res) + 1]] <<- data.table(analysis = label, population = pop, baseline = set, method = mth, outcome = "B ongoing at 3-15 mo (OR)", est = exp(cb[1]), lo = exp(cb[1] - 1.96 * cb[2]), hi = exp(cb[1] + 1.96 * cb[2]), p = cb[4], patients = nrow(db), events = sum(db$yB)) } else L(sprintf("   %-30s %-8s %-12s B not fitted (too few in one outcome class)", pop, set, mth)) } } }
    if (derive && pop != "DR, monthly or more at index") { k <- SC[1]
      fA <- function(x) pev(coef(fitA(x, k, "trial", all))[k], x, k, "trial", all, pi^2 / 6); fB <- function(x) { x <- x[!is.na(yB)]; pev(coef(fitB(x, k, "trial", all))[k], x, k, "trial", all, pi^2 / 3) }
      a <- fA(dd); ca <- boot(dd, fA); bb <- fB(dd); cb <- boot(dd, fB)
      L(sprintf("   %-30s derived (trial set, LDpred2-auto): partial explained variation A %.1f%% (%.1f-%.1f) -> n ratio from adjustment %.3f; B %.1f%% (%.1f-%.1f) -> n ratio %.3f", pop, 100 * a, 100 * ca[1], 100 * ca[2], 1 - a, 100 * bb, 100 * cb[1], 100 * cb[2], 1 - bb))
      en <- enrich(dd, k, "trial", all); fr <- function(x) { e <- enrich(x, k, "trial", all); c(e["all"] / e["half"], e["all"] / e["fifth"]) }; ce <- boot(dd, fr)
      L(sprintf("   %-30s enrichment (A, predicted 12-month probability): all %.2f, top half %.2f, top fifth %.2f -> n ratio top half %.2f (%.2f-%.2f), top fifth %.2f (%.2f-%.2f)", pop, en["all"], en["half"], en["fifth"], en["all"] / en["half"], ce[1, 1], ce[2, 1], en["all"] / en["fifth"], ce[1, 2], ce[2, 2]))
      z <- dd[[k]]; km <- function(x) { s <- summary(survfit(Surv(tA, eA) ~ 1, data = x), times = 1, extend = TRUE); 1 - s$surv }
      L(sprintf("   %-30s observed 12-month probability of a documented seizure (Kaplan-Meier): all %.2f, top half %.2f, bottom half %.2f", pop, km(dd), km(dd[z >= median(z)]), km(dd[z < median(z)])))
      res[[length(res) + 1]] <<- data.table(analysis = label, population = pop, baseline = "trial", method = "LDpred2-auto", outcome = c("partial explained variation A", "partial explained variation B", "n ratio enrich top half", "n ratio enrich top fifth"), est = c(a, bb, en["all"] / en["half"], en["all"] / en["fifth"]), lo = c(ca[1], cb[1], ce[1, 1], ce[1, 2]), hi = c(ca[2], cb[2], ce[2, 1], ce[2, 2]), p = NA, patients = uniqueN(dd$record_id), events = NA) } } }
run(F1, "primary: first eligible index visit per patient")
run(E, "sensitivity: all eligible index note-days, cluster-robust (outcome A only)", cl = TRUE, derive = FALSE)
L("\n== baseline information alone (trial set without the score), first index visit, all patients"); m0 <- fitA(F1, "1", "trial", TRUE); L(sprintf("   concordance for outcome A without the score %.3f; with the score %.3f", summary(m0)$concordance[1], summary(fitA(F1, SC[1], "trial", TRUE))$concordance[1]))
L("   outcome A, hazard ratios for baseline terms: ", paste(sprintf("%s %.2f", names(coef(m0)), exp(coef(m0))), collapse = "; "))
fwrite(rbindlist(res, fill = TRUE), file.path(OUT, "107b_results.csv")); close(log)
