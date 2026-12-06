# Undocumented seizures between visits.
suppressPackageStartupMessages({library(data.table); library(survival); library(MASS)}); set.seed(127)
G <- "/path/to/project/genetic_data"; TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"; YR <- 365.25; M <- 50
log <- file(file.path(OUT, "127b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log); flush(log) }
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id")); SC <- c("LDpred2-auto" = "neutrophil_count.ldpred2_auto", "PRS-CS" = "neutrophil_count.prscs", "lassosum" = "neutrophil_count.lassosum"); S <- S[, c("record_id", SC), with = FALSE]
panel <- read.csv(file.path(TR, "panel_long_lsd_v2.csv"), colClasses = "character"); panel$lsd_date[is.na(panel$lsd_date)] <- ""; pat <- read.csv(file.path(TR, "patient.csv"), colClasses = c(record_id = "character"))
pat <- pat[pat$parse_fail == 0 & !is.na(pat$prs_z) & pat$ilae3_overlap == 0 & pat$n_usable >= 1, ]; pat$dr <- as.integer(pat$severity4 %in% 3:4); pat$onset_young <- as.integer(pat$age_onset_binned == "0-18"); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0
us <- as.data.table(panel[panel$state != "U" & panel$record_id %in% pat$record_id, c("record_id", "note_date", "state", "lsd_date")])[order(record_id, note_date)]
fq <- fread(file.path(TR, "noteday_frequency_107.csv"), colClasses = list(character = c("record_id", "note_date")))[, .(record_id, note_date, code = freq_code)]; nr <- fread(file.path(TR, "noteday_numeric_rate_111.csv"), colClasses = list(character = c("record_id", "note_date")))[, .(record_id, note_date, rate28)]
us <- merge(merge(us, fq, by = c("record_id", "note_date"), all.x = TRUE), nr, by = c("record_id", "note_date"), all.x = TRUE)[order(record_id, note_date)]; us[, `:=`(nd = as.numeric(as.Date(note_date)), lsd = as.numeric(as.Date(ifelse(lsd_date == "", NA, lsd_date))))]
COV <- merge(as.data.table(pat[, c("record_id", "dr", "onset_young", "PC1", "PC2")]), S, by = "record_id")
P <- lapply(split(us, by = "record_id"), function(x) { p <- pat[pat$record_id == x$record_id[1], ]; n <- nrow(x); eff <- integer(n)
  for (i in seq_len(n)) { if (!is.na(x$code[i])) eff[i] <- x$code[i] else { k <- which(!is.na(x$code[seq_len(i - 1)]) & x$nd[i] - x$nd[seq_len(i - 1)] <= YR); eff[i] <- if (length(k)) x$code[max(k)] else 0L } }
  list(id = x$record_id[1], nd = x$nd, lsd = x$lsd, state = x$state, code = x$code, rate28 = x$rate28, eff = eff, sd = if (!is.na(p$surgery_year_extractor)) as.numeric(as.Date(paste0(p$surgery_year_extractor, "-07-01"))) else NA_real_, res = p$res_flag) })
# ---- counting process of one patient (331 construction): extra = further seizure dates; excl = matrix of calendar intervals [x0, x1) to drop
bp <- function(q, extra = NULL, excl = NULL) { n <- length(q$nd); seiz <- numeric(0); last <- NA_real_
  for (i in seq_len(n)) { l <- q$lsd[i]
    if (!is.na(l)) { if (is.na(last) || l > last) { if (!is.na(last)) seiz <- c(seiz, l); last <- l } }
    else if (q$state[i] == "O" && i > 1 && q$state[i - 1] == "S") { mid <- q$nd[i - 1] + (q$nd[i] - q$nd[i - 1]) / 2; seiz <- c(seiz, mid); last <- mid } }
  seiz <- sort(unique(c(seiz, extra))); entry <- q$nd[1]; endfu <- q$nd[n]; if (endfu <= entry) return(NULL)
  w <- which(!is.na(q$lsd))[1]; st <- numeric(0); c0 <- numeric(0); if (!is.na(w) && q$lsd[w] < q$nd[w]) { st <- q$nd[w]; c0 <- (q$nd[w] - q$lsd[w]) / YR }
  s2 <- seiz[seiz >= entry & seiz < endfu]; st <- c(st, s2); c0 <- c(c0, rep(0, length(s2))); if (!length(st)) return(NULL)
  nx <- seiz[findInterval(st, seiz) + 1]; ev <- as.integer(!is.na(nx) & nx <= endfu); b <- ifelse(ev == 1, nx, endfu); k <- b > st; if (!any(k)) return(NULL)
  d <- data.table(st = st[k], c0 = c0[k], a = st[k], b = b[k], ev = ev[k]); cuts <- c(if (!is.na(q$sd)) q$sd, if (!is.null(excl)) as.vector(excl))
  for (cu in sort(unique(cuts))) { h <- d$a < cu & cu < d$b; if (any(h)) { e <- d[h]; d[h, `:=`(b = cu, ev = 0L)]; e[, a := cu]; d <- rbind(d, e) } }
  if (!is.null(excl) && nrow(excl)) { out <- rep(FALSE, nrow(d)); for (r in seq_len(nrow(excl))) out <- out | (d$a >= excl[r, 1] & d$a < excl[r, 2]); d <- d[!out] }
  if (!nrow(d)) return(NULL)
  d[, .(record_id = q$id, start = c0 + (a - st) / YR, stop = c0 + (b - st) / YR, cstart = (a - entry) / YR, cstop = (b - entry) / YR, event = ev, surg_tv = if (!is.na(q$sd)) as.integer(a >= q$sd) else q$res)] }
build <- function(extraf = NULL, exclf = NULL) { d <- rbindlist(lapply(P, function(q) bp(q, if (!is.null(extraf)) extraf(q), if (!is.null(exclf)) exclf(q)))); merge(d, COV, by = "record_id") }
RES <- list(); est <- function(d, k, all, type) { rhs <- paste0(k, if (all) " + dr" else "", " + onset_young + PC1 + PC2")
  if (type == "nb") { a <- d[, .(ev = sum(event), py = sum(stop - start), surg = max(surg_tv)), by = c("record_id", unname(k), "dr", "onset_young", "PC1", "PC2")]; m <- tryCatch(suppressWarnings(glm.nb(as.formula(paste0("ev ~ ", rhs, " + surg + offset(log(py))")), data = a)), error = function(e) NULL); if (is.null(m)) return(c(NA, NA)); co <- summary(m)$coefficients[k, ]; return(c(co[1], co[2])) }
  f <- as.formula(paste0(if (type == "gap") "Surv(start, stop, event) ~ " else "Surv(cstart, cstop, event) ~ ", rhs, " + surg_tv + cluster(record_id)")); m <- coxph(f, data = d); co <- summary(m)$coefficients[k, ]; c(unname(co["coef"]), unname(co["robust se"])) }
one <- function(label, d, methods = names(SC), type = "gap") for (set in c("all patients + DR", "drug-resistant")) { all <- set != "drug-resistant"; x <- if (all) d else d[dr == 1]
  for (mth in methods) { r <- est(x, SC[mth], all, type); RES[[length(RES) + 1]] <<- data.table(analysis = label, model = type, set = set, method = mth, est = exp(r[1]), lo = exp(r[1] - 1.96 * r[2]), hi = exp(r[1] + 1.96 * r[2]), p = 2 * pnorm(-abs(r[1] / r[2])), patients = uniqueN(x$record_id), events = sum(x$event), person_years = round(sum(x$stop - x$start)), fmi = NA_real_)
    L(sprintf("   %-18s %-12s HR %.2f (%.2f-%.2f) p %.4f | patients %d, relapses %d, person-years %.0f", set, mth, exp(r[1]), exp(r[1] - 1.96 * r[2]), exp(r[1] + 1.96 * r[2]), 2 * pnorm(-abs(r[1] / r[2])), uniqueN(x$record_id), sum(x$event), sum(x$stop - x$start))) } }
# ---- reproduction of the primary model -------------------------------------------------------------------------------------------------
L("== 0. Reproduction of the primary relapse model (expected: 181 patients, 559 relapses, HR 1.18; 106, 440, 1.19)"); d0 <- build(); one("0 primary", d0)
ref <- fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id"))[record_id %in% S$record_id]; L(sprintf("   stored counting process: %d patients, %d relapses, %.1f person-years; rebuilt: %d, %d, %.1f", uniqueN(ref$record_id), sum(ref$event), sum(ref$stop - ref$start), uniqueN(d0$record_id), sum(d0$event), sum(d0$stop - d0$start)))
stopifnot(uniqueN(d0$record_id) == uniqueN(ref$record_id), sum(d0$event) == sum(ref$event), abs(sum(d0$stop - d0$start) - sum(ref$stop - ref$start)) < 0.5)
# ---- A. time-varying censoring -------------------------------------------------------------------------------------------------------------
exf <- function(thr, either) function(q) { n <- length(q$nd); if (n < 2) return(NULL); i <- 2:n; h <- if (either) (q$eff[i] >= thr | q$eff[i - 1] >= thr) else q$eff[i - 1] >= thr; if (!any(h)) return(NULL); cbind(q$nd[i - 1][h], q$nd[i][h]) }
nint <- sum(sapply(P, function(q) length(q$nd) - 1)); for (v in list(list("A1 weekly or more at either end of the interval (primary)", 4, TRUE), list("A2 weekly or more at the start of the interval", 4, FALSE), list("A3 monthly or more at either end of the interval", 3, TRUE))) {
  f <- exf(v[[2]], v[[3]]); nx <- sum(sapply(P, function(q) { e <- f(q); if (is.null(e)) 0L else nrow(e) })); L(sprintf("\n== %s: %d of %d inter-note intervals removed (all patients with usable notes)", v[[1]], nx, nint)); one(v[[1]], build(exclf = f), methods = if (v[[2]] == 4 && v[[3]]) names(SC) else "LDpred2-auto") }
# ---- B. multiple imputation of a seizure diary -----------------------------------------------------------------------------------------------
RNG <- list("5" = c(1, 5), "4" = c(1 / 7, 1), "3" = c(12 / YR, 1 / 7), "2" = c(1 / YR, 12 / YR), "1" = c(0.2 / YR, 1 / YR))
imp <- function(scale) function(q) { n <- length(q$nd); out <- numeric(0); if (n < 2) return(NULL)
  for (i in 2:n) { if (q$state[i] != "O" || (is.na(q$code[i]) && is.na(q$rate28[i]))) next; a <- q$nd[i - 1]; b <- if (!is.na(q$lsd[i])) { if (q$lsd[i] > a) q$lsd[i] else next } else q$nd[i]; days <- floor(b - a) - 1; if (days < 1) next
    r <- if (!is.na(q$rate28[i])) q$rate28[i] / 28 * exp(rnorm(1, 0, 0.3)) else { g <- RNG[[as.character(q$code[i])]]; exp(runif(1, log(g[1]), log(g[2]))) }; N <- rpois(1, r * scale * days); if (N > 0) out <- c(out, floor(a) + unique(sample.int(days, N, replace = TRUE))) }
  out }
cov_n <- sum(sapply(P, function(q) sum(q$state == "O" & (!is.na(q$code) | !is.na(q$rate28))))); L(sprintf("\n== B. seizure-diary imputation: %d of %d ongoing-seizure note-days have a frequency (category or numeric rate); M = %d", cov_n, sum(sapply(P, function(q) sum(q$state == "O"))), M))
pool <- function(Q, U) { ok <- is.finite(Q) & is.finite(U); Q <- Q[ok]; U <- U[ok]; m <- length(Q); qb <- mean(Q); W <- mean(U^2); B <- var(Q); Tt <- W + (1 + 1 / m) * B; c(qb, sqrt(Tt), (1 + 1 / m) * B / Tt, m) }
for (sc in c(1, 0.5, 2)) { L(sprintf("\n-- rates x %.1f", sc)); CELLS <- CJ(type = c("gap", "ag", "nb"), set = c("all patients + DR", "drug-resistant"), method = names(SC))[method == "LDpred2-auto" | (sc == 1 & type == "gap")]; Q <- matrix(NA_real_, M, nrow(CELLS)); U <- Q; nev <- numeric(M); npy <- numeric(M)
  for (m in seq_len(M)) { d <- build(extraf = imp(sc)); nev[m] <- sum(d$event); npy[m] <- sum(d$stop - d$start); for (j in seq_len(nrow(CELLS))) { x <- if (CELLS$set[j] == "drug-resistant") d[dr == 1] else d; r <- tryCatch(est(x, SC[CELLS$method[j]], CELLS$set[j] != "drug-resistant", CELLS$type[j]), error = function(e) c(NA, NA)); Q[m, j] <- r[1]; U[m, j] <- r[2] } }
  L(sprintf("   seizures per imputed data set (events in the model): mean %.0f (range %.0f-%.0f) against %d reported; person-years %.0f", mean(nev), min(nev), max(nev), sum(d0$event), mean(npy)))
  for (j in seq_len(nrow(CELLS))) { r <- pool(Q[, j], U[, j]); lab <- c(gap = "B1 gap-time relapse model", ag = "B2 Andersen-Gill rate model", nb = "B2 negative-binomial count model")[CELLS$type[j]]
    RES[[length(RES) + 1]] <- data.table(analysis = sprintf("%s, rates x %.1f", lab, sc), model = CELLS$type[j], set = CELLS$set[j], method = CELLS$method[j], est = exp(r[1]), lo = exp(r[1] - 1.96 * r[2]), hi = exp(r[1] + 1.96 * r[2]), p = 2 * pnorm(-abs(r[1] / r[2])), patients = NA, events = round(mean(nev)), person_years = round(mean(npy)), fmi = r[3])
    L(sprintf("   %-33s %-18s %-12s ratio %.2f (%.2f-%.2f) p %.4f | fraction of missing information %.2f; %d of %d fits", lab, CELLS$set[j], CELLS$method[j], exp(r[1]), exp(r[1] - 1.96 * r[2]), exp(r[1] + 1.96 * r[2]), 2 * pnorm(-abs(r[1] / r[2])), r[3], r[4], M)) } }
# rate models on the reported dates alone, for comparison with B2
L("\n== reported dates only, rate models (for comparison with B2)"); for (ty in c("ag", "nb")) { L("   model: ", ty); one(paste0("0 reported dates, ", ty), d0, methods = "LDpred2-auto", type = ty) }
fwrite(rbindlist(RES), file.path(OUT, "127b_results.csv")); close(log)
