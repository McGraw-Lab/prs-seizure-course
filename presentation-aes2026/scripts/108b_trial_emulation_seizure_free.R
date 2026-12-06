# Trial emulation from a seizure-free index visit.
suppressPackageStartupMessages({library(data.table); library(survival)})
G <- "/path/to/project/genetic_data"; TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"; set.seed(108)
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id")); rid <- S$record_id
SC <- c("LDpred2-auto" = "neutrophil_count.ldpred2_auto", "PRS-CS" = "neutrophil_count.prscs", "lassosum" = "neutrophil_count.lassosum")
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long_lsd_v2.csv"), colClasses = list(character = c("record_id", "note_date", "lsd_date")))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2 & record_id %in% rid]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat$onset_young <- as.integer(pat$age_onset_binned == "0-18")
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag, onset_young)], by = "record_id")[order(record_id, t_years)]; ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12; ob$surg <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$d <- as.Date(substr(ob$note_date, 1, 10))
pd <- function(x) { x <- ifelse(is.na(x), "", x); as.Date(ifelse(nchar(x) >= 10, substr(x, 1, 10), ifelse(nchar(x) == 7, paste0(x, "-15"), ifelse(nchar(x) == 4, paste0(x, "-07-01"), NA)))) }; ob$lsd <- pd(ob$lsd_date)
sz <- fread(file.path(TR, "modelB_seizures_v2.csv"), colClasses = list(character = "record_id")); sz$sd <- as.Date(substr(as.character(sz$date), 1, 10))
ob[, last_d := max(d), by = record_id]
prev_state <- function(st) { out <- character(length(st)); last <- "none"; for (j in seq_along(st)) { out[j] <- last; if (st[j] %in% c("S", "O")) last <- st[j] }; out }
ob <- ob[order(record_id, d)]; ob[, prev := prev_state(state), by = record_id]
cand <- ob[state == "S" & d < last_d]
one <- function(r, H) { id <- r$record_id; d0 <- r$d; s <- sz[record_id == id & sd > d0]$sd; end <- min(r$last_d, d0 + H); ev <- length(s) > 0 && min(s) <= end; tA <- as.numeric((if (ev) min(s) else end) - d0) / 365.25
  w <- ob[record_id == id & d >= d0 + 91 & d <= d0 + 456 & state %in% c("S", "O")]; yB <- if (nrow(w)) as.integer(w$state[1] == "O") else NA_integer_
  pr <- c(sz[record_id == id & sd <= d0]$sd, ob[record_id == id & d <= d0 & !is.na(lsd) & lsd <= d0]$lsd); sf <- if (length(pr)) as.numeric(d0 - max(pr)) / 365.25 else NA_real_
  data.table(tA = pmax(tA, 1 / 365.25), eA = as.integer(ev), yB = yB, sf_years = sf) }
build <- function(H) { E <- cbind(cand[, .(record_id, d, dr, PC1, PC2, onset_young, surg, prev)], rbindlist(lapply(seq_len(nrow(cand)), function(k) one(cand[k], H))))
  E <- merge(E, S[, c("record_id", SC), with = FALSE], by = "record_id")[!is.na(onset_young)][order(record_id, d)]
  E$sfdur <- factor(ifelse(is.na(E$sf_years), "unknown", ifelse(E$sf_years < 1, "lt12mo", "ge12mo")), levels = c("lt12mo", "ge12mo", "unknown")); E$prev <- factor(E$prev, levels = c("O", "S", "none")); E }
log <- file(file.path(OUT, "108b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }; res <- list(); m5 <- function(n) if (n > 0 && n < 5) "<5" else as.character(n)
rhs <- function(set, all, d) { v <- c("onset_young", "PC1", "PC2", "surg", if (all) "dr"); if (set == "trial") v <- c(v, "sfdur", "prev"); v <- v[sapply(v, function(x) uniqueN(as.character(d[[x]])) > 1)]; paste(v, collapse = " + ") }
fitA <- function(d, k, set, all, cl = FALSE) coxph(as.formula(paste0("Surv(tA, eA) ~ ", k, " + ", rhs(set, all, d), if (cl) " + cluster(record_id)")), data = d)
fitB <- function(d, k, set, all) glm(as.formula(paste0("yB ~ ", k, " + ", rhs(set, all, d[!is.na(yB)]))), data = d[!is.na(yB)], family = binomial())
pev <- function(b, d, k, set, all, sig2) { rz <- resid(lm(as.formula(paste0(k, " ~ ", rhs(set, all, d))), data = d)); v <- b^2 * var(rz); v / (v + sig2) }
pH <- function(m, d, Hy) { bh <- basehaz(m, centered = FALSE); H0 <- max(bh$hazard[bh$time <= Hy]); 1 - exp(-H0 * exp(predict(m, newdata = d, type = "lp", reference = "zero"))) }
enrich <- function(d, k, set, all, Hy) { m <- fitA(d, k, set, all); p <- pH(m, d, Hy); z <- d[[k]]; c(all = mean(p), half = mean(p[z >= median(z)]), fifth = mean(p[z >= quantile(z, .8)])) }
boot <- function(d, f, B = 2000) { ids <- unique(d$record_id); idx <- split(seq_len(nrow(d)), d$record_id); o <- replicate(B, { s <- sample(ids, replace = TRUE); tryCatch(f(d[unlist(idx[s])]), error = function(e) NA, warning = function(w) NA) }, simplify = FALSE); n <- max(lengths(o)); o <- sapply(o, function(x) if (length(x) == n) unname(x) else rep(NA_real_, n)); if (is.matrix(o)) apply(o, 1, quantile, c(.025, .975), na.rm = TRUE) else quantile(o, c(.025, .975), na.rm = TRUE) }
POP <- list(list("drug-resistant", function(d) d[dr == 1], FALSE), list("all patients + DR", function(d) d, TRUE), list("all, seizure-free < 12 mo at index", function(d) d[sfdur == "lt12mo"], TRUE), list("all, seizure-free >= 12 mo at index", function(d) d[sfdur == "ge12mo"], TRUE))
run <- function(d, label, Hy, cl = FALSE, derive = TRUE) { L("\n== ", label)
  for (P in POP) { pop <- P[[1]]; dd <- P[[2]](d); all <- P[[3]]; strat <- grepl("seizure-free", pop)
    if (uniqueN(dd$record_id) < 30 || sum(dd$eA) < 10) { L(sprintf("   %-36s fewer than 30 patients or 10 events; not fitted", pop)); next }
    for (set in c("standard", "trial")) for (mth in names(SC)) { k <- SC[mth]
      mA <- fitA(dd, k, set, all, cl); co <- summary(mA)$coefficients[k, ]; se <- co[if (cl) "robust se" else "se(coef)"]; b <- co["coef"]
      L(sprintf("   %-36s %-8s %-12s A relapse        HR %.2f (%.2f-%.2f) p %.3f | patients %d, events %d", pop, set, mth, exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), co["Pr(>|z|)"], uniqueN(dd$record_id), mA$nevent))
      res[[length(res) + 1]] <<- data.table(analysis = label, population = pop, baseline = set, method = mth, outcome = "A relapse (HR)", est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = co["Pr(>|z|)"], patients = uniqueN(dd$record_id), events = mA$nevent)
      if (!cl && derive) { db <- dd[!is.na(yB)]; if (nrow(db) >= 30 && min(table(factor(db$yB, 0:1))) >= 10) { mB <- fitB(dd, k, set, all); cb <- summary(mB)$coefficients[k, ]
        L(sprintf("   %-36s %-8s %-12s B relapsed at f/u OR %.2f (%.2f-%.2f) p %.3f | patients %d, relapsed %d", pop, set, mth, exp(cb[1]), exp(cb[1] - 1.96 * cb[2]), exp(cb[1] + 1.96 * cb[2]), cb[4], nrow(db), sum(db$yB)))
        res[[length(res) + 1]] <<- data.table(analysis = label, population = pop, baseline = set, method = mth, outcome = "B relapsed at 3-15 mo (OR)", est = exp(cb[1]), lo = exp(cb[1] - 1.96 * cb[2]), hi = exp(cb[1] + 1.96 * cb[2]), p = cb[4], patients = nrow(db), events = sum(db$yB)) } else L(sprintf("   %-36s %-8s %-12s B not fitted (fewer than 10 in one outcome class)", pop, set, mth)) } }
    if (derive && !strat) { k <- SC[1]; fA <- function(x) pev(coef(fitA(x, k, "trial", all))[k], x, k, "trial", all, pi^2 / 6); a <- fA(dd); ca <- boot(dd, fA)
      L(sprintf("   %-36s derived (trial set, LDpred2-auto): partial explained variation A %.1f%% (%.1f-%.1f) -> n ratio from adjustment %.3f", pop, 100 * a, 100 * ca[1], 100 * ca[2], 1 - a))
      en <- enrich(dd, k, "trial", all, Hy); fr <- function(x) { e <- enrich(x, k, "trial", all, Hy); c(e["all"] / e["half"], e["all"] / e["fifth"]) }; ce <- boot(dd, fr)
      L(sprintf("   %-36s enrichment (A, predicted probability of relapse by %.0f months): all %.2f, top half %.2f, top fifth %.2f -> n ratio top half %.2f (%.2f-%.2f), top fifth %.2f (%.2f-%.2f)", pop, 12 * Hy, en["all"], en["half"], en["fifth"], en["all"] / en["half"], ce[1, 1], ce[2, 1], en["all"] / en["fifth"], ce[1, 2], ce[2, 2]))
      z <- dd[[k]]; km <- function(x) 1 - summary(survfit(Surv(tA, eA) ~ 1, data = x), times = Hy, extend = TRUE)$surv
      L(sprintf("   %-36s observed probability of relapse by %.0f months (Kaplan-Meier): all %.2f, top half %.2f, bottom half %.2f", pop, 12 * Hy, km(dd), km(dd[z >= median(z)]), km(dd[z < median(z)])))
      res[[length(res) + 1]] <<- data.table(analysis = label, population = pop, baseline = "trial", method = "LDpred2-auto", outcome = c("partial explained variation A", "n ratio enrich top half", "n ratio enrich top fifth"), est = c(a, en["all"] / en["half"], en["all"] / en["fifth"]), lo = c(ca[1], ce[1, 1], ce[1, 2]), hi = c(ca[2], ce[2, 1], ce[2, 2]), p = NA, patients = uniqueN(dd$record_id), events = NA) } } }
E24 <- build(730); F24 <- E24[!duplicated(record_id)]; E12 <- build(365); F12 <- E12[!duplicated(record_id)]
L("== 108b trial emulation: index = first seizure-free note-day followed by a later note-day")
L(sprintf("patients with an index visit: %d (drug-resistant %d); relapse within 24 months: %d; within 12 months: %d; median follow-up (24-month horizon) %.2f y", nrow(F24), sum(F24$dr), sum(F24$eA), sum(F12$eA), median(F24$tA)))
L(sprintf("outcome B available: %d patients; relapsed (ongoing) at follow-up: %s", sum(!is.na(F24$yB)), m5(sum(F24$yB, na.rm = TRUE))))
L("seizure-free duration at index: ", paste(sprintf("%s %s", levels(F24$sfdur), sapply(table(F24$sfdur), m5)), collapse = "; "), " | previous determinable state: ", paste(sprintf("%s %s", levels(F24$prev), sapply(table(F24$prev), m5)), collapse = "; "))
L(sprintf("median seizure-free duration at index where known: %.1f y; all eligible index note-days (sensitivity): %d in %d patients", median(F24$sf_years, na.rm = TRUE), nrow(E24), uniqueN(E24$record_id)))
run(F24, "primary: first seizure-free index visit per patient, 24-month horizon", 2)
run(F12, "secondary: first seizure-free index visit per patient, 12-month horizon", 1, derive = FALSE)
run(E24, "sensitivity: all seizure-free index note-days, cluster-robust, 24-month horizon (outcome A only)", 2, cl = TRUE, derive = FALSE)
L("\n== baseline information alone (trial set without the score), first index visit, all patients, 24-month horizon"); m0 <- fitA(F24, "1", "trial", TRUE); L(sprintf("   concordance for relapse without the score %.3f; with the score %.3f", summary(m0)$concordance[1], summary(fitA(F24, SC[1], "trial", TRUE))$concordance[1]))
L("   hazard ratios for baseline terms: ", paste(sprintf("%s %.2f", names(coef(m0)), exp(coef(m0))), collapse = "; "))
fwrite(rbindlist(res, fill = TRUE), file.path(OUT, "108b_results.csv")); close(log)
