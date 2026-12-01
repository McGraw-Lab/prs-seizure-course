# Data for the Model A (visit-report two-state CTMC) visualisation of the neutrophil-count PRS lead.
options(bigstatsr.check.parallel.blas = FALSE); suppressPackageStartupMessages({library(data.table); library(MASS)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R"); set.seed(20)
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, "20_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id"))
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat <- pat[record_id %in% S$record_id]
ob0 <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob0$year <- as.numeric(substr(ob0$note_date, 1, 4)) + (as.numeric(substr(ob0$note_date, 6, 7)) - 0.5) / 12
ob0$surg_tv <- ifelse(!is.na(ob0$surg_year), as.integer(ob0$year >= ob0$surg_year + 0.5), ob0$res_flag); ob0$y <- ifelse(ob0$state == "S", 1L, ifelse(ob0$state == "O", 2L, 0L)); ob0 <- ob0[!duplicated(ob0[, .(record_id, t_years)])]
ctmc_ll_patient <- function(a_SO, a_OS, b, D, off_SO = 0, off_OS = 0) { k <- ncol(D$X); off_SO <- rep_len(off_SO, D$n); off_OS <- rep_len(off_OS, D$n); qso <- exp(a_SO + off_SO[D$pid] + drop(D$X %*% b[1:k])); qos <- exp(a_OS + off_OS[D$pid] + drop(D$X %*% b[(k + 1):(2 * k)])); s <- qso + qos; E <- exp(-s * D$dt); piO <- qso / s
  p12 <- piO * (1 - E); p11 <- 1 - p12; p21 <- (1 - piO) * (1 - E); p22 <- 1 - p21; a1 <- numeric(D$n); a2 <- numeric(D$n); lw <- numeric(D$n); f <- D$idx == 1; y1 <- D$y[f]; a1[D$pid[f]] <- as.numeric(y1 != 2); a2[D$pid[f]] <- as.numeric(y1 != 1)
  for (j in 2:D$maxidx) { r <- which(D$idx == j); if (!length(r)) break; id <- D$pid[r]; e1 <- as.numeric(D$y[r] != 2); e2 <- as.numeric(D$y[r] != 1); n1 <- (a1[id] * p11[r] + a2[id] * p21[r]) * e1; n2 <- (a1[id] * p12[r] + a2[id] * p22[r]) * e2; sc <- pmax((n1 + n2), 1e-300); a1[id] <- n1 / sc; a2[id] <- n2 / sc; lw[id] <- lw[id] + log(sc) }
  lw }
gh <- function(n) { i <- 1:(n - 1); a <- sqrt(i / 2); CM <- diag(0, n); CM[cbind(i, i + 1)] <- a; CM[cbind(i + 1, i)] <- a; e <- eigen(CM, symmetric = TRUE); list(x = sqrt(2) * e$values, w = e$vectors[1, ]^2) }; Q <- gh(9); grid <- expand.grid(i = 1:9, j = 1:9)
fit_plain <- function(ob, cols) { D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, cols, with = FALSE])); k <- length(cols)
  f <- optim(c(log(0.3), log(0.3), rep(0, 2 * k)), function(p) -sum(ctmc_ll_patient(p[1], p[2], p[3:(2 + 2 * k)], D)), method = "BFGS", hessian = TRUE, control = list(maxit = 5000, reltol = 1e-10)); list(par = f$par, V = solve(f$hessian), k = k, D = D, cols = cols) }
fit_mixed <- function(ob, cols, start) { D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, cols, with = FALSE])); k <- length(cols)
  nll <- function(par) { a <- par[1:2]; b <- par[3:(2 + 2 * k)]; sg <- exp(par[(3 + 2 * k):(4 + 2 * k)]); acc <- numeric(D$n); for (r in seq_len(nrow(grid))) acc <- acc + Q$w[grid$i[r]] * Q$w[grid$j[r]] * exp(ctmc_ll_patient(a[1], a[2], b, D, off_SO = rep(sg[1] * Q$x[grid$i[r]], D$n), off_OS = rep(sg[2] * Q$x[grid$j[r]], D$n))); -sum(log(pmax(acc, 1e-300))) }
  f <- optim(c(start, log(1.5), log(1.2)), nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-9)); V <- tryCatch(solve(optimHess(f$par, nll)), error = function(e) matrix(NA, length(f$par), length(f$par))); list(par = f$par, V = V, k = k) }
trio <- function(par, V, k, j = 1) { b1 <- par[2 + j]; b2 <- par[2 + k + j]; s1 <- sqrt(V[2 + j, 2 + j]); s2 <- sqrt(V[2 + k + j, 2 + k + j]); cv <- V[2 + j, 2 + k + j]; sd_ <- sqrt(s1^2 + s2^2 - 2 * cv)
  data.table(term = c("relapse S->O", "remission O->S", "stationary odds of ongoing"), est = c(b1, b2, b1 - b2), se = c(s1, s2, sd_)) }
fmt <- function(lab, r) sprintf("   %-58s HR %.2f (%.2f-%.2f) p %.4f", lab, exp(r$est), exp(r$est - 1.96 * r$se), exp(r$est + 1.96 * r$se), 2 * pnorm(-abs(r$est / r$se)))
# ---- (a), (b): DR-only plain CTMC, LDpred2-auto ---------------------------------------------------------------------------------------
sc <- "neutrophil_count.ldpred2_auto"; obz <- merge(ob0, S[, .(record_id, zr = get(sc))], by = "record_id"); uz <- unique(obz[, .(record_id, zr)]); zmu <- mean(uz$zr); zsd <- sd(uz$zr)
obz$z <- (obz$zr - zmu) / zsd; obD <- obz[dr == 1]
L("== 20 Model A (visit-report CTMC) for ", sc, "; analysis set ", length(unique(obz$record_id)), " patients (DR ", length(unique(obD$record_id)), "); usable notes ", nrow(obz[y > 0]), " (DR ", nrow(obD[y > 0]), ")")
fD <- fit_plain(obD, c("z", "PC1", "PC2", "surg_tv")); tD <- trio(fD$par, fD$V, fD$k)
L("DR-only plain CTMC (z, PC1, PC2, surgery): baseline rates at z = 0 per year: S->O ", sprintf("%.2f", exp(fD$par[1])), ", O->S ", sprintf("%.2f", exp(fD$par[2]))); for (i in 1:3) L(fmt(paste0("DR plain CTMC, ", tD$term[i]), tD[i]))
draws <- mvrnorm(2000, fD$par, fD$V); tt <- seq(0, 3, by = 0.02)
pt <- function(p, z, t) { q <- exp(p[1] + p[3] * z); r <- exp(p[2] + p[3 + fD$k] * z); s <- q + r; cbind(SO = q / s * (1 - exp(-s * t)), OS = r / s * (1 - exp(-s * t))) }
TP <- rbindlist(lapply(c(-1.5, 0, 1.5), function(z) { m <- pt(fD$par, z, tt); b <- lapply(seq_len(nrow(draws)), function(i) pt(draws[i, ], z, tt)); bSO <- sapply(b, function(x) x[, "SO"]); bOS <- sapply(b, function(x) x[, "OS"])
  data.table(z = z, t = tt, p_SO = m[, "SO"], p_SO_lo = apply(bSO, 1, quantile, .025), p_SO_hi = apply(bSO, 1, quantile, .975), p_OS = m[, "OS"], p_OS_lo = apply(bOS, 1, quantile, .025), p_OS_hi = apply(bOS, 1, quantile, .975)) }))
fwrite(TP, file.path(OUT, "20_transprob.csv")); for (z in c(-1.5, 0, 1.5)) { zz <- z; x <- TP[abs(TP$z - zz) < 1e-9 & abs(TP$t - 1) < 1e-9]; L(sprintf("   z %+.1f: P(ongoing at 1 y | seizure-free now) %.2f (%.2f-%.2f); P(seizure-free at 1 y | ongoing now) %.2f (%.2f-%.2f)", z, x$p_SO, x$p_SO_lo, x$p_SO_hi, x$p_OS, x$p_OS_lo, x$p_OS_hi)) }
zg <- seq(-2.5, 2.5, by = 0.05); pis <- function(p, z) { q <- exp(p[1] + p[3] * z); r <- exp(p[2] + p[3 + fD$k] * z); q / (q + r) }; bs <- sapply(seq_len(nrow(draws)), function(i) pis(draws[i, ], zg))
ST <- data.table(z = zg, pi_O = pis(fD$par, zg), lo = apply(bs, 1, quantile, .025), hi = apply(bs, 1, quantile, .975)); fwrite(ST, file.path(OUT, "20_stationary.csv"))
L(sprintf("   long-run fraction of time ongoing (stationary): z -1.5 %.2f, z 0 %.2f, z +1.5 %.2f", pis(fD$par, -1.5), pis(fD$par, 0), pis(fD$par, 1.5)))
# ---- (c) empirical transitions by tertile (DR) ------------------------------------------------------------------------------------------
pzD <- unique(obD[, .(record_id, z)]); cuts <- quantile(pzD$z, c(1/3, 2/3)); pzD[, tert := cut(z, c(-Inf, cuts, Inf), labels = c("T1 low", "T2 mid", "T3 high"))]; L("DR tertile cut points (z): ", sprintf("%.2f, %.2f", cuts[1], cuts[2]), "; patients per tertile: ", paste(pzD[, .N, by = tert][order(tert)]$N, collapse = " / "))
u <- merge(obD[y > 0, .(record_id, t_years, state)], pzD[, .(record_id, tert, z)], by = "record_id")[order(record_id, t_years)]; u[, `:=`(nxt = shift(state, -1), dt = shift(t_years, -1) - t_years), by = record_id]; u <- u[!is.na(nxt)]
E <- u[, .(SO = sum(state == "S" & nxt == "O"), SS = sum(state == "S" & nxt == "S"), OS = sum(state == "O" & nxt == "S"), OO = sum(state == "O" & nxt == "O"), py_S = sum(dt[state == "S"]), py_O = sum(dt[state == "O"]), z_mean = mean(z)), by = tert][order(tert)]
E[, `:=`(rate_SO = SO / py_S, rate_OS = OS / py_O, p_SO_next = SO / (SO + SS), p_OS_next = OS / (OS + OO))]; E[, `:=`(model_SO = exp(fD$par[1] + fD$par[3] * z_mean), model_OS = exp(fD$par[2] + fD$par[3 + fD$k] * z_mean))]
fwrite(E, file.path(OUT, "20_empirical.csv")); L("empirical transitions between consecutive usable notes (DR), by tertile:"); for (i in seq_len(nrow(E))) L(sprintf("   %-8s S->O %3d of %3d S-starting intervals (%.2f; %.2f per person-year, model %.2f) | O->S %3d of %3d O-starting intervals (%.2f; %.2f per person-year, model %.2f)", E$tert[i], E$SO[i], E$SO[i] + E$SS[i], E$p_SO_next[i], E$rate_SO[i], E$model_SO[i], E$OS[i], E$OS[i] + E$OO[i], E$p_OS_next[i], E$rate_OS[i], E$model_OS[i]))
# ---- (d) proportion of notes in O by time since first usable note (DR) -----------------------------------------------------------------
w <- merge(obD[y > 0, .(record_id, t_years, state)], pzD[, .(record_id, tert)], by = "record_id"); w[, bin := cut(t_years, c(-Inf, 1, 2, 3, 5, Inf), labels = c("0-1", "1-2", "2-3", "3-5", "5+"), right = FALSE)]
OT <- w[, .(n_notes = .N, n_pat = uniqueN(record_id), prop_O = mean(state == "O")), by = .(tert, bin)][order(tert, bin)]; OT[, `:=`(lo = pmax(0, prop_O - 1.96 * sqrt(prop_O * (1 - prop_O) / n_notes)), hi = pmin(1, prop_O + 1.96 * sqrt(prop_O * (1 - prop_O) / n_notes)))]
fwrite(OT, file.path(OUT, "20_occupancy_time.csv")); L("proportion of usable notes in O by years since first usable note (DR; notes / patients):"); for (tr in levels(OT$tert)) { x <- OT[tert == tr]; L(sprintf("   %-8s %s", tr, paste(sprintf("%s y %.2f (%d/%d)", x$bin, x$prop_O, x$n_notes, x$n_pat), collapse = "  "))) }
# ---- (e) forest across parameterisations and weight methods ---------------------------------------------------------------------------
FO <- list()
for (m in c("ldpred2_auto", "prscs", "lassosum")) { s2 <- paste0("neutrophil_count.", m); o <- merge(ob0, S[, .(record_id, zr = get(s2))], by = "record_id"); o$z <- (o$zr - mean(unique(o[, .(record_id, zr)])$zr)) / sd(unique(o[, .(record_id, zr)])$zr)
  fa <- fit_plain(o, c("z", "dr", "PC1", "PC2", "surg_tv")); FO[[length(FO) + 1]] <- cbind(method = m, model = "plain CTMC, all (+ DR)", trio(fa$par, fa$V, fa$k))
  fd <- fit_plain(o[dr == 1], c("z", "PC1", "PC2", "surg_tv")); FO[[length(FO) + 1]] <- cbind(method = m, model = "plain CTMC, DR only", trio(fd$par, fd$V, fd$k))
  fm <- fit_mixed(o, c("z", "dr", "PC1", "PC2", "surg_tv"), fa$par); FO[[length(FO) + 1]] <- cbind(method = m, model = "mixed random-intercept CTMC, all", trio(fm$par, fm$V, fm$k))
  Dh <- hmm2_prepare(o, o$record_id, o$t_years, o$y, X = as.data.frame(o[, .(z, dr, PC1, PC2, surg_tv)])); fh <- hmm2_fit(Dh, c("z", "dr", "PC1", "PC2", "surg_tv")); e <- fh$est; se <- fh$se
  FO[[length(FO) + 1]] <- data.table(method = m, model = "HMM, estimated misclassification, all", term = c("relapse S->O", "remission O->S", "stationary odds of ongoing"), est = c(e["SO:z"], e["OS:z"], e["SO:z"] - e["OS:z"]), se = c(se["SO:z"], se["OS:z"], sqrt(se["SO:z"]^2 + se["OS:z"]^2)))
  L("misclassification (", m, "): ", paste(sprintf("%s %.3f", names(hmm2_misc(fh)), hmm2_misc(fh)), collapse = ", ")) }
F <- rbindlist(FO); F[, `:=`(hr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p = 2 * pnorm(-abs(est / se)))]; fwrite(F, file.path(OUT, "20_forest.csv"))
L("forest (per SD; HMM stationary-odds SE ignores the SO/OS covariance):"); for (i in seq_len(nrow(F))) L(sprintf("   %-13s %-40s %-28s HR %.2f (%.2f-%.2f) p %.4f", F$method[i], F$model[i], F$term[i], F$hr[i], F$lo[i], F$hi[i], F$p[i]))
close(log)
