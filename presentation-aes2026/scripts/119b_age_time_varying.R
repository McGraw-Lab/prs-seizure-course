# Age at entry versus current age versus (age at entry + time since entry) in the relapse Cox model and the Markov panel model.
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
log <- file(file.path(OUT, "119b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }; res <- list()
ust <- as.data.table(us); f1 <- ust[, .(nd1 = nd[1]), by = record_id]
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]
dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Date_of_Birth")); dem[, dob := as.Date(Date_of_Birth, tryFormats = c("%m/%d/%Y", "%Y-%m-%d"))]
f1 <- merge(f1, unique(merge(link, dem[, .(EMPI, dob)], by = "EMPI")[, .(record_id, dob)], by = "record_id"), by = "record_id"); f1[, A0 := as.numeric(nd1 - dob) / 365.25 / 10]
dy <- function(d) as.numeric(format(d, "%Y")) + (as.numeric(format(d, "%j")) - 0.5) / 365.25; f1[, y1 := dy(nd1)]
add <- function(sec, set, model, term, sc, b, se, p, n, extra = "") { res[[length(res) + 1]] <<- data.table(section = sec, set = set, model = model, term = term, scale = sc, est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = p, patients = n, note = extra)
  L(sprintf("   %-18s %-34s %-34s %s %.2f (%.2f-%.2f) p %.4f | patients %d%s", set, model, term, sc, exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p, n, if (nchar(extra)) paste0(", ", extra) else "")) }
SETS <- c("drug-resistant", "all patients + DR"); L("=== 119b: age at entry, current age, and time since entry (per 10 y) ===")
cp <- merge(cp[record_id %in% rid], S[, .(record_id, z)], by = "record_id"); cp <- merge(cp, f1[, .(record_id, A0, y1)], by = "record_id")
cp$s0 <- cp$start; cp <- as.data.table(survSplit(Surv(start, stop, event) ~ ., data = as.data.frame(cp), cut = seq(0.5, 60, 0.5), episode = "ep")); cp[, cal := cal + (start - s0)]; cp[, tfu := pmax(cal - y1, 0) / 10]; cp[, Acur := A0 + tfu]
L(sprintf("relapse table: patients %d, relapses %d; time since entry at row start, years, median %.1f (IQR %.1f-%.1f, max %.1f)", uniqueN(cp$record_id), sum(cp$event), 10 * median(cp$tfu), 10 * quantile(cp$tfu, .25), 10 * quantile(cp$tfu, .75), 10 * max(cp$tfu)))
L("\n== 1. Relapse hazard (Cox, time since last seizure, cluster-robust SE; primary covariates + PRS). HR per 10 y; PRS per SD")
for (set in SETS) { all <- set != SETS[1]; d <- if (all) cp else cp[dr == 1]; n <- uniqueN(d$record_id); sec <- "1 relapse hazard"
  for (a in list(list("1 age at entry (fixed)", "A0", c(A0 = "age at entry")), list("2 current age (time-updated)", "Acur", c(Acur = "current age")), list("3 age at entry + time since entry", "A0 + tfu", c(A0 = "age at entry", tfu = "time since entry")))) {
    m <- coxph(as.formula(paste0("Surv(start, stop, event) ~ z + ", a[[2]], if (all) " + dr" else "", " + onset_young + PC1 + PC2 + surg_tv + cluster(record_id)")), data = d); co <- summary(m)$coefficients
    for (t in names(a[[3]])) add(sec, set, a[[1]], a[[3]][t], "HR", co[t, "coef"], co[t, "robust se"], co[t, "Pr(>|z|)"], n); add(sec, set, a[[1]], "PRS", "HR", co["z", "coef"], co["z", "robust se"], co["z", "Pr(>|z|)"], n)
    if (a[[2]] == "A0 + tfu") { V <- vcov(m); dlt <- coef(m)["tfu"] - coef(m)["A0"]; sd <- sqrt(V["tfu", "tfu"] + V["A0", "A0"] - 2 * V["tfu", "A0"]); L(sprintf("   %-18s    test that the two coefficients are equal: ratio of HRs (time since entry / age at entry) %.2f (%.2f-%.2f), p %.4f", set, exp(dlt), exp(dlt - 1.96 * sd), exp(dlt + 1.96 * sd), 2 * pnorm(-abs(dlt / sd)))) } } }
pat <- fread(file.path(DER, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(DER, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat$onset_young <- as.integer(pat$age_onset_binned == "0-18")
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12
ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
hf <- function(o, cols) { Dd <- hmm2_prepare(o, o$record_id, o$t_years, o$y, X = as.data.frame(o[, ..cols])); ft <- hmm2_fit(Dd, cols, fix_e = c(0, 0)); par <- ft$est; free <- !is.na(par); par[!free] <- 0
  H <- optimHess(par, hmm2_negll, D = Dd, fix_e = c(0, 0), emax = ft$emax); V <- matrix(NA, length(par), length(par), dimnames = list(names(par), names(par))); V[free, free] <- solve(H[free, free]); list(est = ft$est, V = V, ll = ft$ll, n = Dd$n, conv = ft$conv) }
ht <- function(h, t) { a <- paste0("SO:", t); b <- paste0("OS:", t); e <- h$est; V <- h$V; w <- function(x, s) c(x, s, 2 * pnorm(-abs(x / s))); list(so = w(e[a], sqrt(V[a, a])), os = w(e[b], sqrt(V[b, b])), oc = w(e[a] - e[b], sqrt(V[a, a] + V[b, b] - 2 * V[a, b]))) }
ob <- merge(ob[record_id %in% rid], S[, .(record_id, z)], by = "record_id"); ob <- merge(ob, f1[, .(record_id, A0)], by = "record_id")[order(record_id, t_years)]
ob[, t0 := min(t_years[y != 0]), by = record_id]; ob[, tfu := pmax(t_years - t0, 0) / 10]; ob[, Acur := A0 + tfu]
L("\n== 2. Two-state Markov panel model (no misclassification): terms on the relapse rate and the remission rate. HR per 10 y; PRS per SD")
for (set in SETS) { all <- set != SETS[1]; o <- if (all) ob else ob[dr == 1]; base <- c("z", if (all) "dr", "PC1", "PC2", "surg_tv"); sec <- "2 Markov"; lls <- c()
  for (a in list(list("1 age at entry (fixed)", "A0", c(A0 = "age at entry")), list("2 current age (time-updated)", "Acur", c(Acur = "current age")), list("3 age at entry + time since entry", c("A0", "tfu"), c(A0 = "age at entry", tfu = "time since entry")))) {
    h <- hf(o, c(base, a[[2]])); lls[a[[1]]] <- h$ll; for (t in c(names(a[[3]]), "z")) { x <- ht(h, t); lb <- if (t == "z") "PRS" else a[[3]][t]
      add(sec, set, a[[1]], paste(lb, "relapse rate"), "HR", x$so[1], x$so[2], x$so[3], h$n); add(sec, set, a[[1]], paste(lb, "remission rate"), "HR", x$os[1], x$os[2], x$os[3], h$n); add(sec, set, a[[1]], paste(lb, "odds of time ongoing"), "OR", x$oc[1], x$oc[2], x$oc[3], h$n) }
    if (length(a[[2]]) == 2) { V <- h$V; for (r in c("SO", "OS")) { i <- paste0(r, ":tfu"); j <- paste0(r, ":A0"); dlt <- h$est[i] - h$est[j]; sd <- sqrt(V[i, i] + V[j, j] - 2 * V[i, j]); L(sprintf("   %-18s    %s rate, coefficients equal? ratio of HRs (time since entry / age at entry) %.2f (%.2f-%.2f), p %.4f", set, if (r == "SO") "relapse" else "remission", exp(dlt), exp(dlt - 1.96 * sd), exp(dlt + 1.96 * sd), 2 * pnorm(-abs(dlt / sd)))) } } }
  L(sprintf("   %-18s    log-likelihood: %s; LR test of specification 3 against 2 (2 df): p %.4f", set, paste(sprintf("%s %.2f", names(lls), lls), collapse = "; "), pchisq(2 * (lls[3] - lls[2]), 2, lower.tail = FALSE))) }
fwrite(rbindlist(res), file.path(OUT, "119b_results.csv")); close(log)
