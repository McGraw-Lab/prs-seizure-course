# Strict ASM count as a time-varying covariate in the recurrent-event Cox model and the two-state Markov model, in all patients, drug-resistant patients and not-drug-resistant patients.
suppressPackageStartupMessages({library(data.table); library(survival)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R")
ROOT <- "/path/to/project"; G <- file.path(ROOT, "genetic_data"); DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- file.path(ROOT, "outputs/immune_prs")
log <- file(file.path(OUT, "92_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log); flush(log) }
S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); SC <- "neutrophil_count.ldpred2_auto"; S <- S[, c("record_id", SC), with = FALSE]; setnames(S, SC, "z")
asm <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict", "plan_actions"))); asml <- asm[has_med_list == 1, .(record_id, vd = as.Date(note_date), n = n_asm_strict)][order(record_id, vd)]
res <- list(); add <- function(model, set, spec, term, quantity, b, se, n, ev = NA) res[[length(res) + 1]] <<- data.table(model = model, set = set, spec = spec, term = term, quantity = quantity, beta = b, se = se, effect = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)), n_patients = n, events = ev)
F_ <- function(b, s) sprintf("%.2f (%.2f-%.2f) p %.4f", exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s), 2 * pnorm(-abs(b / s)))
# =========================================== A. Cox: rebuild of the v2 recurrent-event table with calendar dates ========================
panel <- read.csv(file.path(TR, "panel_long_lsd_v2.csv"), colClasses = "character"); panel$lsd_date[is.na(panel$lsd_date)] <- ""; pat <- read.csv(file.path(TR, "patient.csv"), colClasses = c(record_id = "character"))
pat <- pat[pat$parse_fail == 0 & !is.na(pat$prs_z) & pat$ilae3_overlap == 0 & pat$n_usable >= 1, ]
pat$dr <- as.integer(pat$severity4 %in% 3:4); pat$onset_young <- as.integer(pat$age_onset_binned == "0-18"); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0
us <- panel[panel$state != "U" & panel$record_id %in% pat$record_id, ]; us <- us[order(us$record_id, us$note_date), ]; us$nd <- as.Date(us$note_date); us$lsd <- as.Date(ifelse(us$lsd_date == "", NA, us$lsd_date))
YR <- 365.25; rows <- list()
for (id in unique(us$record_id)) {
  x <- us[us$record_id == id, ]; p <- pat[pat$record_id == id, ]; surg_y <- p$surgery_year_extractor; av <- asml[record_id == id]
  seiz <- c(); last_known <- as.Date(NA); n_imp_pat <- 0
  for (i in seq_len(nrow(x))) {
    l <- x$lsd[i]
    if (!is.na(l)) { if (is.na(last_known) || l > last_known) { if (!is.na(last_known) && l > last_known) seiz <- c(seiz, l); last_known <- l } }
    else if (x$state[i] == "O" && i > 1 && x$state[i - 1] == "S") { mid <- x$nd[i - 1] + as.numeric(x$nd[i] - x$nd[i - 1]) / 2; seiz <- c(seiz, mid); last_known <- mid; n_imp_pat <- n_imp_pat + 1 } }
  seiz <- sort(unique(as.Date(seiz, origin = "1970-01-01")))
  entry <- x$nd[1]; endfu <- x$nd[nrow(x)]; if (endfu <= entry) next
  first_l <- x$lsd[which(!is.na(x$lsd))[1]]; first_note_with_l <- x$nd[which(!is.na(x$lsd))[1]]
  starts <- c(); clock0 <- c()
  if (!is.na(first_l) && first_l < first_note_with_l) { starts <- c(starts, first_note_with_l); clock0 <- c(clock0, as.numeric(first_note_with_l - first_l) / YR) }
  for (sdt in seiz) { if (sdt >= entry && sdt < endfu) { starts <- c(starts, sdt); clock0 <- c(clock0, 0) } }
  if (!length(starts)) next
  for (j in seq_along(starts)) {
    st <- as.Date(starts[j], origin = "1970-01-01"); nxt <- seiz[seiz > st]; stop_dt <- if (length(nxt)) min(nxt) else endfu; ev <- as.integer(length(nxt) > 0 && min(nxt) <= endfu)
    if (stop_dt > endfu) { stop_dt <- endfu; ev <- 0 }
    if (stop_dt <= st) next
    t0 <- clock0[j]; t1 <- t0 + as.numeric(stop_dt - st) / YR
    base_cuts <- c(t0, t1, pmax(pmin(c(0.5, 1), t1), t0), if (!is.na(surg_y)) pmax(pmin(t0 + as.numeric(as.Date(paste0(surg_y, "-07-01")) - st) / YR, t1), t0) else NULL)
    vin <- av$vd[av$vd > st & av$vd < stop_dt]; cuts <- sort(unique(c(base_cuts, if (length(vin)) t0 + as.numeric(vin - st) / YR else NULL)))
    for (k in seq_len(length(cuts) - 1)) { a <- cuts[k]; b <- cuts[k + 1]; if (b <= a) next
      stage <- if (a < 0.5) "S1_0to6mo" else if (a < 1) "S2_6to12mo" else "S3_12mo_plus"; cal <- st + (a - t0) * YR
      surg_tv <- if (!is.na(surg_y)) as.integer(cal >= as.Date(paste0(surg_y, "-07-01"))) else p$res_flag
      w <- which(av$vd <= cal + 0.01); nasm <- if (length(w)) av$n[max(w)] else if (nrow(av)) av$n[1] else NA_integer_; pre <- as.integer(!length(w))
      rows[[length(rows) + 1]] <- data.frame(record_id = id, start = a, stop = b, event = as.integer(ev == 1 && k == length(cuts) - 1), stage = stage, dr = p$dr, onset_young = p$onset_young, PC1 = p$PC1, PC2 = p$PC2, surg_tv = surg_tv, nasm = nasm, pre = pre, spell = paste(id, j), cal_year = as.numeric(format(cal, "%Y"))) } } }
cp <- as.data.table(do.call(rbind, rows)); cp$stage <- factor(cp$stage, levels = c("S1_0to6mo", "S2_6to12mo", "S3_12mo_plus")); cp <- merge(cp, S, by = "record_id")
old <- merge(fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id")), S, by = "record_id")
L("==== 92 A. Recurrent-event Cox model with the strict ASM count in force (time-varying)")
L("-- check: rebuilt table vs published v2 table (neutrophil-count PRS, no ASM term)")
chk <- function(d, lab) for (s in list(c("all", "dr %in% 0:1"), c("drug-resistant", "dr == 1"), c("not drug-resistant", "dr == 0"))) { dd <- d[eval(parse(text = s[2]))]; f <- coxph(as.formula(paste("Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv", if (s[1] == "all") "+ dr" else "", "+ strata(stage) + cluster(record_id)")), data = dd); c_ <- summary(f)$coefficients["z", ]
  L(sprintf("   %-10s %-20s patients %3d  relapses %3d  person-years %6.1f  PRS HR %s", lab, s[1], uniqueN(dd$record_id), sum(dd$event), sum(dd$stop - dd$start), F_(c_["coef"], c_["robust se"]))) }
chk(old, "published"); chk(cp, "rebuilt")
L(sprintf("-- count in force: rows %d (published table %d); person-time with a count %.1f%%; person-time before the first listed visit (first count carried back) %.1f%%", nrow(cp), nrow(old), 100 * sum((cp$stop - cp$start)[!is.na(cp$nasm)]) / sum(cp$stop - cp$start), 100 * sum((cp$stop - cp$start)[cp$pre == 1 & !is.na(cp$nasm)]) / sum(cp$stop - cp$start)))
cpa <- cp[!is.na(nasm)]; cpa[, n4 := pmin(nasm, 4L)]
for (g in 0:1) { d <- cpa[dr == g]; py <- tapply(d$stop - d$start, d$n4, sum); ev <- tapply(d$event, d$n4, sum); L(sprintf("   %s: person-years by count in force %s; crude relapses per person-year %s", c("not drug-resistant", "drug-resistant")[g + 1], paste(sprintf("%s: %.0f", c(names(py)[-length(py)], "4+")[seq_along(py)], py), collapse = ", "), paste(sprintf("%s: %s", c(names(py)[-length(py)], "4+")[seq_along(py)], ifelse(ev < 5, "<5 events", sprintf("%.2f", ev / py))), collapse = ", "))) }
SETS <- list(c("All patients", "dr %in% 0:1"), c("Drug-resistant", "dr == 1"), c("Not drug-resistant", "dr == 0"))
for (s in SETS) { d <- cpa[eval(parse(text = s[2]))]; n <- uniqueN(d$record_id); ev <- sum(d$event); drt <- if (s[1] == "All patients") "+ dr" else ""
  L(sprintf("\n-- %s: %d patients, %d relapses, %.0f person-years", s[1], n, ev, sum(d$stop - d$start)))
  f0 <- coxph(as.formula(paste("Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv", drt, "+ strata(stage) + cluster(record_id)")), data = d); c0 <- summary(f0)$coefficients
  f1 <- coxph(as.formula(paste("Surv(start, stop, event) ~ z + nasm + onset_young + PC1 + PC2 + surg_tv", drt, "+ strata(stage) + cluster(record_id)")), data = d); c1 <- summary(f1)$coefficients
  f1x <- coxph(as.formula(paste("Surv(start, stop, event) ~ z * nasm + onset_young + PC1 + PC2 + surg_tv", drt, "+ strata(stage) + cluster(record_id)")), data = d); cx <- summary(f1x)$coefficients
  f2 <- coxph(Surv(start, stop, event) ~ nasm + stage + surg_tv + strata(record_id), data = d); c2 <- summary(f2)$coefficients
  inf <- d[, .(e = sum(event), v = uniqueN(nasm)), by = record_id][e > 0 & v > 1, .N]
  L(sprintf("   C0 PRS, published covariates                      HR %s", F_(c0["z", "coef"], c0["z", "robust se"])))
  L(sprintf("   C1 PRS, + ASM count in force                      HR %s   [change in log HR %+.0f%%]", F_(c1["z", "coef"], c1["z", "robust se"]), 100 * (c1["z", "coef"] / c0["z", "coef"] - 1)))
  L(sprintf("   C1 one additional ASM (between and within patients) HR %s", F_(c1["nasm", "coef"], c1["nasm", "robust se"])))
  L(sprintf("   C2 one additional ASM, within patient              HR %s   [patients with a relapse and a change of count: %d]", F_(c2["nasm", "coef"], c2["nasm", "se(coef)"]), inf))
  L(sprintf("   (exploratory) PRS x ASM count interaction          ratio of HRs %s", F_(cx["z:nasm", "coef"], cx["z:nasm", "robust se"])))
  add("Cox", s[1], "C0", "PRS per SD", "relapse", c0["z", "coef"], c0["z", "robust se"], n, ev); add("Cox", s[1], "C1", "PRS per SD", "relapse", c1["z", "coef"], c1["z", "robust se"], n, ev)
  add("Cox", s[1], "C1", "ASM count, per drug", "relapse", c1["nasm", "coef"], c1["nasm", "robust se"], n, ev); add("Cox", s[1], "C2 within-patient", "ASM count, per drug", "relapse", c2["nasm", "coef"], c2["nasm", "se(coef)"], inf, ev)
  add("Cox", s[1], "C1x", "PRS x ASM count", "relapse", cx["z:nasm", "coef"], cx["z:nasm", "robust se"], n, ev) }
# =========================================== B. Two-state Markov model (code as 40) =====================================================
pat0 <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id"))
pa <- pat0[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2 & record_id %in% S$record_id]; pa$dr <- as.integer(pa$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pa[[v]] <- (pa[[v]] - mean(pa[[v]], na.rm = TRUE)) / sd(pa[[v]], na.rm = TRUE)
pa$surg_year <- pa$surgery_year_extractor; pa$res_flag <- as.integer(pa$resection_ref == 1); pa$res_flag[is.na(pa$res_flag)] <- 0; pa <- merge(pa, S, by = "record_id")
pl <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
ob0 <- merge(pl[record_id %in% pa$record_id], pa[, .(record_id, z, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]
ob0$year <- as.numeric(substr(ob0$note_date, 1, 4)) + (as.numeric(substr(ob0$note_date, 6, 7)) - 0.5) / 12; ob0$surg_tv <- ifelse(!is.na(ob0$surg_year), as.integer(ob0$year >= ob0$surg_year + 0.5), ob0$res_flag); ob0$y <- ifelse(ob0$state == "S", 1L, ifelse(ob0$state == "O", 2L, 0L)); ob0 <- ob0[!duplicated(ob0[, .(record_id, t_years)])]
ob0[, tt := t_years - min(t_years), by = record_id]
ctmc_ll <- function(a_SO, a_OS, b, D) { k <- ncol(D$X); qso <- exp(a_SO + drop(D$X %*% b[1:k])); qos <- exp(a_OS + drop(D$X %*% b[(k + 1):(2 * k)])); s <- qso + qos; E <- exp(-s * D$dt); piO <- qso / s
  p12 <- piO * (1 - E); p11 <- 1 - p12; p21 <- (1 - piO) * (1 - E); p22 <- 1 - p21; a1 <- numeric(D$n); a2 <- numeric(D$n); lw <- numeric(D$n); f <- D$idx == 1; y1 <- D$y[f]; a1[D$pid[f]] <- as.numeric(y1 != 2); a2[D$pid[f]] <- as.numeric(y1 != 1)
  for (j in 2:D$maxidx) { r <- which(D$idx == j); if (!length(r)) break; id <- D$pid[r]; e1 <- as.numeric(D$y[r] != 2); e2 <- as.numeric(D$y[r] != 1); n1 <- (a1[id] * p11[r] + a2[id] * p21[r]) * e1; n2 <- (a1[id] * p12[r] + a2[id] * p22[r]) * e2; sc <- pmax(n1 + n2, 1e-300); a1[id] <- n1 / sc; a2[id] <- n2 / sc; lw[id] <- lw[id] + log(sc) }
  lw }
nllA <- function(p, D, k) { v <- -sum(ctmc_ll(p[1], p[2], p[3:(2 + 2 * k)], D)); if (is.finite(v)) v else 1e10 }
fitA <- function(ob, cols, warm = NULL) { ob <- ob[complete.cases(ob[, cols, with = FALSE])]; D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, cols, with = FALSE])); k <- length(cols)
  st <- list(zero = c(log(0.3), log(0.3), rep(0, 2 * k))); if (!is.null(warm)) { s <- st$zero; s[1:2] <- warm$par[1:2]; m <- match(cols, warm$cols); ok <- !is.na(m); s[2 + which(ok)] <- warm$par[2 + m[ok]]; s[2 + k + which(ok)] <- warm$par[2 + warm$k + m[ok]]; st$warm <- s }
  fs <- lapply(st, function(s) tryCatch(optim(s, nllA, D = D, k = k, method = "BFGS", hessian = TRUE, control = list(maxit = 20000, reltol = 1e-12)), error = function(e) NULL)); vals <- sapply(fs, function(f) if (is.null(f)) NA else f$value); f <- fs[[which.min(vals)]]
  ev <- tryCatch(eigen(f$hessian, symmetric = TRUE, only.values = TRUE)$values, error = function(e) NA); V <- tryCatch(solve(f$hessian), error = function(e) NULL); ok <- !is.null(V) && all(is.finite(diag(V))) && all(diag(V) > 0) && f$convergence == 0 && min(ev) > 1e-6
  list(par = f$par, V = V, k = k, cols = cols, n = length(unique(ob$record_id)), nobs = nrow(ob), ll = -f$value, ok = ok) }
con <- function(f, js) { i1 <- 2 + js; i2 <- 2 + f$k + js; V <- f$V; b1 <- f$par[i1]; b2 <- f$par[i2]; s1 <- sqrt(V[i1, i1]); s2 <- sqrt(V[i2, i2]); c12 <- V[i1, i2]; list(relapse = c(b1, s1), remission = c(b2, s2), odds = c(b1 - b2, sqrt(s1^2 + s2^2 - 2 * c12))) }
ob <- merge(ob0, asm[, .(record_id, note_date, n_asm_strict, has_med_list)], by = c("record_id", "note_date"), all.x = TRUE)[order(record_id, t_years)]
ob[, nasm := n_asm_strict]; ob[has_med_list != 1 | is.na(has_med_list), nasm := NA]; ob[, nasm := nafill(nasm, "locf"), by = record_id]; ob[, nasm := nafill(nasm, "nocb"), by = record_id]; nmiss <- uniqueN(ob[is.na(nasm)]$record_id); ob[is.na(nasm), nasm := median(ob$nasm, na.rm = TRUE)]
L("\n==== 92 B. Two-state Markov model with the strict ASM count at the start of each interval. Patients ", uniqueN(ob$record_id), "; visits ", nrow(ob), "; patients with no medication list at any visit (median count used): ", ifelse(nmiss < 5 & nmiss > 0, "<5", nmiss))
show <- function(f, set, spec) { L(sprintf("\n-- %s, %s [%d patients, log-likelihood %.2f, identified %s]", set, spec, f$n, f$ll, f$ok)); if (!f$ok) return(invisible())
  L(sprintf("   %-10s | %-30s | %-30s | %-30s", "term", "relapse rate ratio", "remission rate ratio", "long-run odds of ongoing"))
  for (j in which(f$cols %in% c("z", "nasm", "dr"))) { c_ <- con(f, j); L(sprintf("   %-10s | %-30s | %-30s | %-30s", f$cols[j], F_(c_$relapse[1], c_$relapse[2]), F_(c_$remission[1], c_$remission[2]), F_(c_$odds[1], c_$odds[2])))
    if (f$cols[j] != "dr") for (q in names(c_)) add("Markov", set, spec, c(z = "PRS per SD", nasm = "ASM count, per drug")[f$cols[j]], q, c_[[q]][1], c_[[q]][2], f$n) } }
for (s in SETS) { d <- ob[eval(parse(text = s[2]))]; base <- c("z", if (s[1] == "All patients") "dr", "PC1", "PC2", "surg_tv")
  m0 <- fitA(d, base); show(m0, s[1], "M0"); m1 <- fitA(d, c(base[1], "nasm", base[-1]), warm = m0); show(m1, s[1], "M1")
  if (m0$ok && m1$ok) { lr <- 2 * (m1$ll - m0$ll); L(sprintf("   ASM count on both rates, likelihood-ratio test (2 df): chi2 %.2f, p %.4f", lr, pchisq(lr, 2, lower.tail = FALSE))) } }
# =========================================== C. Descriptive: count at visits by year of follow-up ======================================
L("\n==== 92 C. Mean strict ASM count at visits with a medication list, by year of follow-up (patient-year means; cells under 5 patients suppressed)")
dv <- merge(ob0[, .(record_id, note_date, tt, z, dr)], asm[has_med_list == 1, .(record_id, note_date, n = n_asm_strict)], by = c("record_id", "note_date")); dv[, yr := pmin(floor(tt), 8)]; dv[, half := ifelse(z > median(pa$z), "upper half", "lower half")]
py <- dv[, .(m = mean(n)), by = .(record_id, yr, dr, half)]; ag <- py[, .(n_patients = .N, mean = mean(m), se = sd(m) / sqrt(.N)), by = .(dr, half, yr)][order(dr, half, yr)]; ag <- ag[n_patients >= 5]
for (g in 1:0) for (h in c("lower half", "upper half")) { a <- ag[dr == g & half == h]; L(sprintf("   %-18s PRS %-10s %s", c("not drug-resistant", "drug-resistant")[g + 1], h, paste(sprintf("y%d %.2f (n %d)", a$yr, a$mean, a$n_patients), collapse = "; "))) }
pm <- dv[, .(m = mean(n), z = z[1], dr = dr[1]), by = record_id]; for (g in 1:0) { ct <- cor.test(pm[dr == g]$m, pm[dr == g]$z); L(sprintf("   %s: correlation of the PRS with the patient's mean count r %+.2f (%.2f to %.2f), p %.3f, n %d", c("not drug-resistant", "drug-resistant")[g + 1], ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value, sum(pm$dr == g))) }
fwrite(ag, file.path(OUT, "92_asm_by_year.csv")); fwrite(rbindlist(res), file.path(OUT, "92_asm_tv_effects.csv")); close(log)
