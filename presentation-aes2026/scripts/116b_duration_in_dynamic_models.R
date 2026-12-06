# Duration of epilepsy and duration of uncontrolled seizures in the dynamic models.
suppressPackageStartupMessages({library(survival); library(data.table); library(sandwich)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R")
ROOT <- "/path/to/project"
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
panel <- read.csv(file.path(DER, "panel_long_lsd_v2.csv"), colClasses = "character"); panel$lsd_date[is.na(panel$lsd_date)] <- ""; pat <- read.csv(file.path(DER, "patient.csv"), colClasses = c(record_id = "character"))
pat <- pat[pat$parse_fail == 0 & !is.na(pat$prs_z) & pat$ilae3_overlap == 0 & pat$n_usable >= 1, ]
pat$dr <- as.integer(pat$severity4 %in% 3:4); pat$onset_young <- as.integer(pat$age_onset_binned == "0-18"); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0
us <- panel[panel$state != "U" & panel$record_id %in% pat$record_id, ]; us <- us[order(us$record_id, us$note_date), ]; us$nd <- as.Date(us$note_date); us$lsd <- as.Date(ifelse(us$lsd_date == "", NA, us$lsd_date))
fq <- read.csv(file.path(DER, "noteday_frequency_107.csv"), colClasses = "character"); us$fc <- fq$freq_cat[match(paste(us$record_id, substr(us$note_date, 1, 10)), paste(fq$record_id, substr(fq$note_date, 1, 10)))]
locf <- function(v) { o <- v; last <- NA; for (i in seq_along(v)) { if (!is.na(v[i])) last <- v[i]; o[i] <- last }; o }
WIN <- list(V0 = function(x, i) FALSE, Va = function(x, i) isTRUE(x$fc[i - 1] == "monthly_plus") && isTRUE(x$fc[i] == "monthly_plus"), Vb = function(x, i) isTRUE(x$fc[i - 1] == "monthly_plus") || isTRUE(x$fc[i] == "monthly_plus"),
            Vc = function(x, i) { cf <- locf(x$fc); isTRUE(cf[i - 1] == "monthly_plus") && isTRUE(cf[i] == "monthly_plus") }, Vd = function(x, i) TRUE)
build <- function(v) { dropped_py <<- 0; dropped_ev <<- 0; nwin <<- 0
  winfun <- function(x) { a <- c(); b <- c(); if (nrow(x) > 1) for (i in 2:nrow(x)) if (x$state[i - 1] == "O" && x$state[i] == "O" && WIN[[v]](x, i)) { a <- c(a, x$nd[i - 1]); b <- c(b, x$nd[i]) }; nwin <<- nwin + length(a); data.frame(a = as.Date(a, origin = "1970-01-01"), b = as.Date(b, origin = "1970-01-01")) }
  YR <- 365.25; seizlist <- list(); rows <- list(); n_imputed <- 0; n_relapse <- 0; n_pat_used <- 0; n_spells <- 0
  for (id in unique(us$record_id)) {
    x <- us[us$record_id == id, ]; p <- pat[pat$record_id == id, ]; surg_y <- p$surgery_year_extractor; W <- winfun(x)
    # 1. dated seizures: the set of distinct lsd values (new seizure when lsd increases); plus imputed relapses for S->O without lsd
    seiz <- c(); last_known <- as.Date(NA); n_imp_pat <- 0
    for (i in seq_len(nrow(x))) {
      l <- x$lsd[i]
      if (!is.na(l)) { if (is.na(last_known) || l > last_known) { if (!is.na(last_known) && l > last_known) { seiz <- c(seiz, l); n_relapse <- n_relapse + 1 }; last_known <- l } }
      else if (x$state[i] == "O" && i > 1 && x$state[i - 1] == "S") { mid <- x$nd[i - 1] + as.numeric(x$nd[i] - x$nd[i - 1]) / 2; seiz <- c(seiz, mid); last_known <- mid; n_imputed <- n_imputed + 1; n_imp_pat <- n_imp_pat + 1; n_relapse <- n_relapse + 1 } }
    seiz <- sort(unique(as.Date(seiz, origin = "1970-01-01"))); fl <- x$lsd[which(!is.na(x$lsd))[1]]; imp_d <- if (n_imp_pat > 0) seiz[!(seiz %in% x$lsd)] else as.Date(character(0))
    sd_all <- sort(unique(c(if (!is.na(fl)) fl else NULL, seiz))); if (length(sd_all)) seizlist[[length(seizlist) + 1]] <- data.frame(date = format(as.Date(sd_all, origin = "1970-01-01")), imputed = as.numeric(as.Date(sd_all, origin = "1970-01-01") %in% imp_d), record_id = id)
    # 2. seizure-free spells at risk of relapse: from each dated seizure (or from entry with a known clock) to the next seizure / censoring
    entry <- x$nd[1]; endfu <- x$nd[nrow(x)]; if (endfu <= entry) next
    first_l <- x$lsd[which(!is.na(x$lsd))[1]]; first_note_with_l <- x$nd[which(!is.na(x$lsd))[1]]
    starts <- c(); clock0 <- c()
    if (!is.na(first_l) && first_l < first_note_with_l) { starts <- c(starts, first_note_with_l); clock0 <- c(clock0, as.numeric(first_note_with_l - first_l) / YR) }   # spell in progress at entry, clock known
    for (sdt in seiz) { if (sdt >= entry && sdt < endfu) { starts <- c(starts, sdt); clock0 <- c(clock0, 0) } }
    if (!length(starts)) next
    n_pat_used <- n_pat_used + 1
    for (j in seq_along(starts)) {
      st <- as.Date(starts[j], origin = "1970-01-01"); nxt <- seiz[seiz > st]; stop_dt <- if (length(nxt)) min(nxt) else endfu; ev <- as.integer(length(nxt) > 0 && min(nxt) <= endfu)
      if (stop_dt > endfu) { stop_dt <- endfu; ev <- 0 }
      if (stop_dt <= st) next
      n_spells <- n_spells + 1; t0 <- clock0[j]; t1 <- t0 + as.numeric(stop_dt - st) / YR
      # split the spell at the stage boundaries (0.5 y, 1 y) and at the surgery date, to get counting-process rows with stage as a covariate
      cuts <- sort(unique(c(t0, t1, pmax(pmin(c(0.5, 1), t1), t0), if (!is.na(surg_y)) pmax(pmin(t0 + as.numeric(as.Date(paste0(surg_y, "-07-01")) - st) / YR, t1), t0) else NULL, if (nrow(W)) pmax(pmin(t0 + as.numeric(c(W$a, W$b) - st) / YR, t1), t0) else NULL)))
      for (k in seq_len(length(cuts) - 1)) { a <- cuts[k]; b <- cuts[k + 1]; if (b <= a) next
        stage <- if (a < 0.5) "S1_0to6mo" else if (a < 1) "S2_6to12mo" else "S3_12mo_plus"; cal <- st + (a - t0) * YR; mid <- st + ((a + b) / 2 - t0) * YR; if (nrow(W) && any(mid > W$a & mid <= W$b)) { dropped_py <<- dropped_py + (b - a); if (ev == 1 && k == length(cuts) - 1) dropped_ev <<- dropped_ev + 1; next }
        surg_tv <- if (!is.na(surg_y)) as.integer(cal >= as.Date(paste0(surg_y, "-07-01"))) else p$res_flag
        rows[[length(rows) + 1]] <- data.frame(record_id = id, start = a, stop = b, event = as.integer(ev == 1 && k == length(cuts) - 1), stage = stage, prs_z = p$prs_z, dr = p$dr, onset_young = p$onset_young, PC1 = p$PC1, PC2 = p$PC2, surg_tv = surg_tv, imputed_any = as.integer(n_imp_pat > 0), cal = as.numeric(format(cal, "%Y")) + (as.numeric(format(cal, "%j")) - 0.5) / 365.25, nprev = sum(seiz <= st)) } }
  }
  as.data.table(do.call(rbind, rows)) }
cp <- build("V0"); cp$record_id <- as.character(cp$record_id)
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id")); S$z <- S[["neutrophil_count.ldpred2_auto"]]; rid <- S$record_id
log <- file(file.path(OUT, "116b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }; res <- list()
add <- function(section, set, model, term, scale, b, se, p, n, extra = "", primary = FALSE) { res[[length(res) + 1]] <<- data.table(section = section, set = set, model = model, term = term, scale = scale, est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = p, patients = n, note = extra, primary = primary)
  L(sprintf("   %-18s %-40s %-22s %s %.2f (%.2f-%.2f) p %.4f | patients %d%s", set, model, term, scale, exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p, n, if (nchar(extra)) paste0(", ", extra) else "")) }
# ---- duration variables (patient level; nothing here uses follow-up after the first determinable visit) ------------------------------
on <- fread(file.path(DER, "patient_onset_v2.csv"), colClasses = list(character = "record_id")); ust <- as.data.table(us)
f1 <- ust[, .(st1 = state[1], nd1 = nd[1], lsd1 = lsd[1]), by = record_id]; f1 <- merge(f1, on[, .(record_id, onset_year_v2)], by = "record_id", all.x = TRUE)
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]
dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Date_of_Birth")); dem[, dob := as.Date(Date_of_Birth, tryFormats = c("%m/%d/%Y", "%Y-%m-%d"))]
f1 <- merge(f1, unique(merge(link, dem[, .(EMPI, dob)], by = "EMPI")[, .(record_id, dob)], by = "record_id"), by = "record_id", all.x = TRUE)
f1[, D1 := (as.integer(format(nd1, "%Y")) - onset_year_v2) / 10]; f1[, A := as.numeric(nd1 - dob) / 365.25 / 10]; f1[, last1 := fifelse(!is.na(lsd1), lsd1, fifelse(st1 == "O", nd1, as.Date(NA)))]
f1[, sf1 := pmax(as.numeric(nd1 - last1) / 365.25, 0)]; f1[, D2 := pmax(D1 * 10 - sf1, 0) / 10]; f1[, onsetA := A - D1]; f1[, ok := !is.na(D1) & !is.na(A) & !is.na(D2)]
f1 <- merge(f1, S[, .(record_id, z)], by = "record_id"); DV <- f1[, .(record_id, D1, A, D2, onsetA, ok, nd1)]
L("=== 116b: duration of epilepsy and of uncontrolled seizures in the dynamic models ===")
L(sprintf("patients with a neutrophil score and at least 1 determinable visit: %d; D1 (epilepsy duration at entry) available %d; A (age at entry) %d; D2 (active span at entry) %d; all three %d", nrow(f1), sum(!is.na(f1$D1)), sum(!is.na(f1$A)), sum(!is.na(f1$D2)), sum(f1$ok)))
q <- function(v) sprintf("%.0f (%.0f-%.0f)", median(v), quantile(v, .25), quantile(v, .75)); x <- f1[ok == TRUE]
L(sprintf("common analysis sample (all three available), years, median (IQR): epilepsy duration at entry %s; active span at entry %s; seizure-free interval at entry %s; age at entry %s; onset age %s", q(10 * x$D1), q(10 * x$D2), q(x$sf1), q(10 * x$A), q(10 * x$onsetA)))
L(sprintf("   active span equals epilepsy duration (last seizure within 1 y of entry) in %d of %d; Spearman D1 with D2 %.2f, D1 with age %.2f, D1 with onset age %.2f", sum(x$sf1 < 1), nrow(x), cor(x$D1, x$D2, method = "s"), cor(x$D1, x$A, method = "s"), cor(x$D1, x$onsetA, method = "s")))
SETS <- c("drug-resistant", "all patients + DR")
# ---- 1. relapse hazard ----------------------------------------------------------------------------------------------------------------
cp <- merge(cp[record_id %in% rid], S[, .(record_id, z)], by = "record_id"); cp <- merge(cp, DV, by = "record_id", all.x = TRUE)
m0 <- coxph(Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cp[dr == 1]); L(sprintf("\ncheck, primary relapse model reproduced (DR, all eligible): HR %.2f, patients %d, relapses %d", exp(coef(m0)["z"]), uniqueN(cp[dr == 1]$record_id), m0$nevent))
cp <- cp[ok == TRUE]; cp$s0 <- cp$start; cp <- as.data.table(survSplit(Surv(start, stop, event) ~ ., data = as.data.frame(cp), cut = 1:60, episode = "ep")); cp[, cal := cal + (start - s0)]
dy <- function(d) as.numeric(format(d, "%Y")) + (as.numeric(format(d, "%j")) - 0.5) / 365.25; cp[, D1t := D1 + pmax(cal - dy(nd1), 0) / 10]; cp[, lD1 := log(1 + 10 * D1)]; cp[, zD1 := z * D1]
fc <- function(d, rhs, all) coxph(as.formula(paste0("Surv(start, stop, event) ~ ", rhs, if (all) " + dr" else "", " + onset_young + PC1 + PC2 + surg_tv + cluster(record_id)")), data = d)
gc <- function(m, t) { co <- summary(m)$coefficients; c(b = co[t, "coef"], se = co[t, "robust se"], p = co[t, "Pr(>|z|)"]) }
tert <- function(v) { br <- quantile(v, c(1, 2) / 3); list(br = br, f = function(u) factor(findInterval(u, br), levels = 0:2, labels = c("T1", "T2", "T3"))) }
L("\n== 1. Relapse hazard (Cox, time since last seizure, cluster-robust SE; covariates of the primary model). HR per 10 y unless stated")
for (set in SETS) { all <- set != SETS[1]; d <- if (all) cp else cp[dr == 1]; n <- uniqueN(d$record_id); ex <- sprintf("relapses %d", sum(d$event)); sec <- "1 relapse hazard"
  r <- gc(fc(d, "D1", all), "D1"); add(sec, set, "D1 epilepsy duration at entry", "D1", "HR", r[1], r[2], r[3], n, ex, TRUE)
  r <- gc(fc(d, "D2", all), "D2"); add(sec, set, "D2 active span at entry", "D2", "HR", r[1], r[2], r[3], n, ex, TRUE)
  r <- gc(fc(d, "D1t", all), "D1t"); add(sec, set, "D1t duration updated in time", "D1t", "HR", r[1], r[2], r[3], n, ex)
  m <- fc(d, "D1 + A", all); for (t in c("D1", "A")) { r <- gc(m, t); add(sec, set, "D1 + age at entry", t, "HR", r[1], r[2], r[3], n, ex) }
  r <- gc(fc(d, "lD1", all), "lD1"); add(sec, set, "log(1 + years of duration)", "per log unit", "HR", r[1], r[2], r[3], n, ex)
  tt <- tert(unique(d[, .(record_id, D1)])$D1); d$T <- tt$f(d$D1); m <- fc(d, "T", all); for (t in c("TT2", "TT3")) { r <- gc(m, t); add(sec, set, sprintf("D1 thirds (cuts %.0f, %.0f y)", 10 * tt$br[1], 10 * tt$br[2]), paste(sub("T", "", t), "vs T1"), "HR", r[1], r[2], r[3], n, ex) }
  for (t in c("nprev", "log1p(nprev)")) { m <- fc(d, t, all); r <- gc(m, t); add(sec, set, "D4 earlier relapses in follow-up", if (t == "nprev") "per relapse" else "per log(1 + n)", "HR", r[1], r[2], r[3], n, ex) } }
L("\n== 1b. Neutrophil-count PRS (LDpred2-auto, per SD) in the relapse model, with and without duration terms (same patients)")
for (set in SETS) { all <- set != SETS[1]; d <- if (all) cp else cp[dr == 1]; n <- uniqueN(d$record_id); sec <- "1b PRS relapse"
  for (a in list(c("PRS alone", "z"), c("PRS + D1", "z + D1"), c("PRS + D1 + age", "z + D1 + A"), c("PRS + D2", "z + D2"), c("PRS + D1t", "z + D1t"))) { r <- gc(fc(d, a[2], all), "z"); add(sec, set, a[1], "PRS", "HR", r[1], r[2], r[3], n) }
  r <- gc(fc(d, "z + D1 + zD1", all), "zD1"); add(sec, set, "PRS x D1 interaction", "ratio of HRs per 10 y", "HR", r[1], r[2], r[3], n)
  md <- median(unique(d[, .(record_id, D1)])$D1); for (h in c("below", "above")) { dd <- if (h == "below") d[D1 <= md] else d[D1 > md]; r <- gc(fc(dd, "z", all), "z"); add(sec, set, sprintf("PRS, duration %s median (%.0f y)", h, 10 * md), "PRS", "HR", r[1], r[2], r[3], uniqueN(dd$record_id), sprintf("relapses %d", sum(dd$event))) } }
# ---- 2/3. Markov panel model and time ongoing (set-up copied from 104b) ---------------------------------------------------------------
pat <- fread(file.path(DER, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(DER, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat$onset_young <- as.integer(pat$age_onset_binned == "0-18")
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, .(dr, PC1, PC2, surg_tv)])); f <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(f$est, D, f$emax, c(0, 0))
occ <- merge(merge(data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pat[, .(record_id, dr, PC1, PC2, onset_young)], by = "record_id"), ob[, .(surg_ever = max(surg_tv)), by = record_id], by = "record_id")[record_id %in% rid]
occ <- merge(merge(occ, S[, .(record_id, z)], by = "record_id"), DV, by = "record_id", all.x = TRUE); occ <- occ[!is.na(onset_young)]
m0 <- glm(frac_O ~ z + onset_young + PC1 + PC2 + surg_ever, data = occ[dr == 1], family = quasibinomial(), weights = fu); L(sprintf("\ncheck, primary time-ongoing model reproduced (DR, all eligible): OR %.2f, patients %d", exp(coef(m0)["z"]), nrow(occ[dr == 1])))
L(sprintf("time-ongoing set: patients %d, with all three duration variables %d", nrow(occ), sum(occ$ok %in% TRUE))); occ <- occ[ok %in% TRUE]; occ[, lD1 := log(1 + 10 * D1)]; occ[, zD1 := z * D1]
ob <- merge(ob[record_id %in% rid], DV, by = "record_id")[ok == TRUE]; ob <- merge(ob, S[, .(record_id, z)], by = "record_id")[order(record_id, t_years)]
ob[, t0 := min(t_years[y != 0]), by = record_id]; ob[, D1t := D1 + (t_years - t0) / 10]; ob[, lD1 := log(1 + 10 * D1)]; ob[, zD1 := z * D1]
hf <- function(o, cols) { Dd <- hmm2_prepare(o, o$record_id, o$t_years, o$y, X = as.data.frame(o[, ..cols])); ft <- hmm2_fit(Dd, cols, fix_e = c(0, 0)); par <- ft$est; free <- !is.na(par); par[!free] <- 0
  H <- optimHess(par, hmm2_negll, D = Dd, fix_e = c(0, 0), emax = ft$emax); V <- matrix(NA, length(par), length(par), dimnames = list(names(par), names(par))); V[free, free] <- solve(H[free, free]); list(est = ft$est, V = V, ll = ft$ll, n = Dd$n, conv = ft$conv) }
ht <- function(h, t) { a <- paste0("SO:", t); b <- paste0("OS:", t); e <- h$est; V <- h$V; w <- function(x, s) c(x, s, 2 * pnorm(-abs(x / s))); list(so = w(e[a], sqrt(V[a, a])), os = w(e[b], sqrt(V[b, b])), oc = w(e[a] - e[b], sqrt(V[a, a] + V[b, b] - 2 * V[a, b]))) }
L("\n== 2. Two-state Markov panel model (no misclassification): duration on the relapse rate and on the remission rate. HR per 10 y unless stated; LR = likelihood-ratio test of the term(s) on both rates")
L("== 3. Time with ongoing seizures (quasibinomial, weights = follow-up). OR per 10 y unless stated")
PH <- list()
for (set in SETS) { all <- set != SETS[1]; o <- if (all) ob else ob[dr == 1]; base <- c(if (all) "dr", "PC1", "PC2", "surg_tv"); h0 <- hf(o, base); n <- h0$n; sec <- "2 Markov"
  mk <- function(lab, extra, terms, prim = FALSE, labs = terms, ref = h0) { h <- hf(o, c(base, extra)); lr <- 2 * (h$ll - ref$ll); df <- 2 * (length(extra) - (length(ref$est) - length(h0$est)) / 2); pl <- pchisq(lr, df, lower.tail = FALSE)
    L(sprintf("   %-18s %-40s LR chi2 %.2f (%d df) p %.4f; converged %s", set, lab, lr, as.integer(df), pl, h$conv == 0)); for (i in seq_along(terms)) { x <- ht(h, terms[i])
      add(sec, set, lab, paste(labs[i], "relapse rate"), "HR", x$so[1], x$so[2], x$so[3], n, "", prim); add(sec, set, lab, paste(labs[i], "remission rate"), "HR", x$os[1], x$os[2], x$os[3], n, "", prim); add(sec, set, lab, paste(labs[i], "odds of time ongoing"), "OR", x$oc[1], x$oc[2], x$oc[3], n) }; h }
  mk("D1 epilepsy duration at entry", "D1", "D1", TRUE); mk("D2 active span at entry", "D2", "D2", TRUE); mk("D1t duration updated in time", "D1t", "D1t"); mk("D1 + age at entry", c("D1", "A"), c("D1", "A")); mk("log(1 + years of duration)", "lD1", "lD1", labs = "per log unit")
  tt <- tert(unique(o[, .(record_id, D1)])$D1); o$T2 <- as.integer(tt$f(o$D1) == "T2"); o$T3 <- as.integer(tt$f(o$D1) == "T3"); mk(sprintf("D1 thirds (cuts %.0f, %.0f y)", 10 * tt$br[1], 10 * tt$br[2]), c("T2", "T3"), c("T2", "T3"), labs = c("T2 vs T1", "T3 vs T1"))
  PH[[set]] <- list(o = o, base = base, h0 = h0, mk = mk)
  oo <- if (all) occ else occ[dr == 1]; no <- nrow(oo); sec <- "3 time ongoing"; fq <- function(rhs, dd = oo) glm(as.formula(paste0("frac_O ~ ", rhs, if (all) " + dr" else "", " + onset_young + PC1 + PC2 + surg_ever")), data = dd, family = quasibinomial(), weights = fu); gq <- function(m, t) summary(m)$coefficients[t, c(1, 2, 4)]
  r <- gq(fq("D1"), "D1"); add(sec, set, "D1 epilepsy duration at entry", "D1", "OR", r[1], r[2], r[3], no, "", TRUE); r <- gq(fq("D2"), "D2"); add(sec, set, "D2 active span at entry", "D2", "OR", r[1], r[2], r[3], no, "", TRUE)
  m <- fq("D1 + A"); for (t in c("D1", "A")) { r <- gq(m, t); add(sec, set, "D1 + age at entry", t, "OR", r[1], r[2], r[3], no) }; r <- gq(fq("lD1"), "lD1"); add(sec, set, "log(1 + years of duration)", "per log unit", "OR", r[1], r[2], r[3], no)
  tt <- tert(oo$D1); oo$T <- tt$f(oo$D1); m <- fq("T"); for (t in c("TT2", "TT3")) { r <- gq(m, t); add(sec, set, sprintf("D1 thirds (cuts %.0f, %.0f y)", 10 * tt$br[1], 10 * tt$br[2]), paste(sub("T", "", t), "vs T1"), "OR", r[1], r[2], r[3], no) }
  L(sprintf("   %-18s mean fraction of follow-up ongoing by D1 third: %s", set, paste(sprintf("%s %.2f (n %d)", levels(oo$T), tapply(oo$frac_O, oo$T, mean), as.integer(table(oo$T))), collapse = "; ")))
  sec <- "3b PRS time ongoing"; for (a in list(c("PRS alone", "z"), c("PRS + D1", "z + D1"), c("PRS + D1 + age", "z + D1 + A"), c("PRS + D2", "z + D2"))) { r <- gq(fq(a[2]), "z"); add(sec, set, a[1], "PRS", "OR", r[1], r[2], r[3], no) }
  r <- gq(fq("z + D1 + zD1"), "zD1"); add(sec, set, "PRS x D1 interaction", "ratio of ORs per 10 y", "OR", r[1], r[2], r[3], no); md <- median(oo$D1)
  for (hh in c("below", "above")) { dd <- if (hh == "below") oo[D1 <= md] else oo[D1 > md]; r <- gq(fq("z", dd), "z"); add(sec, set, sprintf("PRS, duration %s median (%.0f y)", hh, 10 * md), "PRS", "OR", r[1], r[2], r[3], nrow(dd)) } }
L("\n== 2b. Neutrophil-count PRS (per SD) in the Markov model, with and without duration terms (same patients)")
for (set in SETS) { P <- PH[[set]]; o <- P$o; base <- P$base; h0 <- P$h0; n <- h0$n; mk <- P$mk; environment(mk)$sec <- "2b PRS Markov"
  mk("PRS alone", "z", "z", labs = "PRS"); mk("PRS + D1", c("z", "D1"), "z", labs = "PRS"); mk("PRS + D1 + age", c("z", "D1", "A"), "z", labs = "PRS"); mk("PRS + D2", c("z", "D2"), "z", labs = "PRS"); mk("PRS x D1 interaction", c("z", "D1", "zD1"), "zD1", labs = "PRS x D1 (per 10 y)") }
# ---- 4. remission by interval and observed ongoing-run length (D3) --------------------------------------------------------------------
L("\n== 4. Remission by interval: intervals that start with ongoing seizures; seizure-free at the next determinable visit (cloglog, log interval offset, cluster-robust SE). HR per year of observed ongoing run")
iv <- ob[y != 0][order(record_id, t_years)]; iv[, `:=`(py = shift(y), pt = shift(t_years)), by = record_id]; iv[, run := cumsum(c(1, diff(y) != 0)), by = record_id]; iv[, runstart := min(t_years), by = .(record_id, run)]
iv[, prun := shift(run), by = record_id]; iv[, prunstart := shift(runstart), by = record_id]; iv <- iv[!is.na(py) & py == 2]; iv[, `:=`(dt = t_years - pt, toS = as.integer(y == 1), D3 = pt - prunstart, entry_run = as.integer(prun == 1))]; iv <- iv[dt > 0]
for (set in SETS) { all <- set != SETS[1]; d <- if (all) iv else iv[dr == 1]; n <- uniqueN(d$record_id); ex <- sprintf("intervals %d, remissions %d", nrow(d), sum(d$toS)); sec <- "4 remission by interval"
  ff <- function(rhs) { m <- glm(as.formula(paste0("toS ~ ", rhs, if (all) " + dr" else "", " + PC1 + PC2 + offset(log(dt))")), data = d, family = binomial("cloglog")); V <- vcovCL(m, cluster = d$record_id); function(t) { b <- coef(m)[t]; s <- sqrt(V[t, t]); c(b, s, 2 * pnorm(-abs(b / s))) } }
  g <- ff("D3 + entry_run"); r <- g("D3"); add(sec, set, "D3 observed ongoing-run length", "per year", "HR", r[1], r[2], r[3], n, ex); r <- g("entry_run"); add(sec, set, "D3 observed ongoing-run length", "run in progress at entry", "HR", r[1], r[2], r[3], n, ex)
  g <- ff("D3 + entry_run + D1"); r <- g("D3"); add(sec, set, "D3 + D1", "D3 per year", "HR", r[1], r[2], r[3], n, ex); r <- g("D1"); add(sec, set, "D3 + D1", "D1 per 10 y", "HR", r[1], r[2], r[3], n, ex)
  g <- ff("D1"); r <- g("D1"); add(sec, set, "D1 alone", "D1 per 10 y", "HR", r[1], r[2], r[3], n, ex); g <- ff("D2"); r <- g("D2"); add(sec, set, "D2 alone", "D2 per 10 y", "HR", r[1], r[2], r[3], n, ex)
  d[, band := cut(D3, c(-Inf, 0, 1, 3, Inf), labels = c("first ongoing visit of the run", "up to 1 y", "1 to 3 y", "over 3 y"))]; sm <- function(k) if (k < 5) "<5" else as.character(k)
  for (b in levels(d$band)) { x <- d[band == b]; L(sprintf("      %-18s run length %-30s intervals %s, seizure-free at next visit %s, per interval-year %.2f", set, b, sm(nrow(x)), sm(sum(x$toS)), sum(x$toS) / sum(x$dt))) } }
# ---- correlations and multiplicity ---------------------------------------------------------------------------------------------------
L("\n== 5. Neutrophil-count PRS and the duration variables (Spearman; time-ongoing analysis sample)")
for (set in SETS) { oo <- if (set == SETS[1]) occ[dr == 1] else occ; ct <- function(v) { k <- suppressWarnings(cor.test(oo$z, oo[[v]], method = "spearman")); sprintf("%s rho %+.2f (p %.3f)", v, k$estimate, k$p.value) }
  L(sprintf("   %-18s n %d: %s", set, nrow(oo), paste(sapply(c("D1", "D2", "A", "onsetA"), ct), collapse = "; "))) }
R <- rbindlist(res); R[, q_bh := NA_real_]; R[primary == TRUE, q_bh := p.adjust(p, "BH")]
L("\n== Primary family (D1 and D2, linear per 10 y; relapse HR, Markov relapse and remission rate HRs, time-ongoing OR; two patient sets), Benjamini-Hochberg")
for (i in which(R$primary)) L(sprintf("   %-18s %-16s %-32s %-22s %.2f (%.2f-%.2f) p %.4f q %.3f", R$set[i], R$section[i], R$model[i], R$term[i], R$est[i], R$lo[i], R$hi[i], R$p[i], R$q_bh[i]))
L(sprintf("   tests in the family: %d; with q < .05: %d", sum(R$primary), sum(R$q_bh < .05, na.rm = TRUE)))
fwrite(R, file.path(OUT, "116b_results.csv")); close(log)
