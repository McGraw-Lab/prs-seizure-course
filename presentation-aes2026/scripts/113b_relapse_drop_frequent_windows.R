# Relapse-model sensitivity: remove person-time (and relapses) between consecutive determinable visits that both show ongoing, frequent seizures.
suppressPackageStartupMessages({library(survival); library(data.table)})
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
        rows[[length(rows) + 1]] <- data.frame(record_id = id, start = a, stop = b, event = as.integer(ev == 1 && k == length(cuts) - 1), stage = stage, prs_z = p$prs_z, dr = p$dr, onset_young = p$onset_young, PC1 = p$PC1, PC2 = p$PC2, surg_tv = surg_tv, imputed_any = as.integer(n_imp_pat > 0)) } }
  }
  as.data.table(do.call(rbind, rows)) }
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id")); S$z <- S[["neutrophil_count.ldpred2_auto"]]
log <- file(file.path(OUT, "113b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }; res <- list()
cox <- function(d, all) { if (sum(d$event) < 10) return(NULL); m <- coxph(as.formula(paste0("Surv(start, stop, event) ~ z", if (all) " + dr" else "", " + onset_young + PC1 + PC2 + surg_tv + cluster(record_id)")), data = d); co <- summary(m)$coefficients["z", ]; c(b = unname(co["coef"]), se = unname(co["robust se"]), p = unname(co["Pr(>|z|)"]), n = uniqueN(d$record_id), ev = m$nevent, py = sum(d$stop - d$start)) }
LAB <- c(V0 = "V0 no exclusion (primary)", Va = "Va both visits ongoing, monthly or more stated at both", Vb = "Vb both ongoing, monthly or more stated at either", Vc = "Vc both ongoing, last stated frequency monthly or more at both", Vd = "Vd both visits ongoing, any frequency")
for (v in names(WIN)) { cp <- build(v); cp$record_id <- as.character(cp$record_id); cp <- merge(cp[record_id %in% S$record_id], S[, .(record_id, z)], by = "record_id")
  sp <- as.data.table(survSplit(Surv(start, stop, event) ~ ., data = as.data.frame(cp), cut = c(0.25, 0.5), episode = "win"))
  L("\n== ", LAB[v]); L(sprintf("   excluded windows %d; person-years removed %.0f; relapses removed %d (before restriction to the analysis set)", nwin, dropped_py, dropped_ev))
  for (set in c("drug-resistant", "all patients + DR")) { all <- set != "drug-resistant"; d0 <- if (all) sp else sp[dr == 1]
    for (a in list(list("all remaining person-time", d0), list("from >= 3 mo since last seizure", d0[win >= 2]), list("from >= 6 mo since last seizure", d0[win >= 3]), list("window 3 to 6 mo", d0[win == 2]))) { r <- cox(a[[2]], all)
      if (is.null(r)) { L(sprintf("   %-18s %-34s fewer than 10 relapses; not fitted", set, a[[1]])); next }
      L(sprintf("   %-18s %-34s HR %.2f (%.2f-%.2f) p %.4f | patients %d, relapses %d, person-years %.0f", set, a[[1]], exp(r["b"]), exp(r["b"] - 1.96 * r["se"]), exp(r["b"] + 1.96 * r["se"]), r["p"], r["n"], r["ev"], r["py"]))
      res[[length(res) + 1]] <- data.table(variant = LAB[v], set = set, person_time = a[[1]], est = exp(r["b"]), lo = exp(r["b"] - 1.96 * r["se"]), hi = exp(r["b"] + 1.96 * r["se"]), p = r["p"], patients = r["n"], relapses = r["ev"], person_years = round(r["py"])) } } }
fwrite(rbindlist(res), file.path(OUT, "113b_results.csv")); close(log)
