# Full coefficient tables for the longitudinal neutrophil-PRS models, and drug resistance (DR) over time.
suppressPackageStartupMessages({library(data.table); library(survival); library(splines); library(MASS)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R"); set.seed(39)
ROOT <- "/path/to/project"; G <- file.path(ROOT, "genetic_data"); DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- file.path(ROOT, "outputs/immune_prs")
log <- file(file.path(OUT, "39_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log); flush(log) }
S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); SC <- "neutrophil_count.ldpred2_auto"; S <- S[, c("record_id", SC), with = FALSE]; setnames(S, SC, "z")
# ---- covariates (as 29) ---------------------------------------------------------------------------------------------------------------
clean <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))
clean[, `:=`(age_onset_binned = factor(age_onset_binned, levels = c("0-18", "18-33", "33-51", "51-87")), imaging_category = factor(imaging_category, levels = c("normal", "nonspecific", "other_lesion", "HS")))]
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]
dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Sex_At_Birth", "Gender_Legal_Sex"))
dem[, female := as.integer(grepl("^F", toupper(ifelse(Sex_At_Birth == "" | is.na(Sex_At_Birth), Gender_Legal_Sex, Sex_At_Birth))))]; sx <- unique(merge(link, dem[, .(EMPI, female)], by = "EMPI")[, .(record_id, female)], by = "record_id")
pat0 <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); surgflag <- pat0[, .(record_id, surg_any = as.integer(!is.na(surgery_year_extractor) | (!is.na(resection_ref) & resection_ref == 1)))]
cv <- merge(merge(clean[, c("record_id", paste0("PC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal", "resection"), with = FALSE], sx, by = "record_id", all.x = TRUE), surgflag, by = "record_id", all.x = TRUE)
cv[is.na(surg_any), surg_any := as.integer(!is.na(resection) & resection == 1)]; setnames(cv, paste0("PC", 1:10), paste0("gPC", 1:10)); for (v in paste0("gPC", 1:10)) cv[[v]] <- as.numeric(scale(cv[[v]]))
BASE <- c("female", paste0("gPC", 1:10), "age_onset_binned", "imaging_category", "eeg_any_abnormal")
co <- list(); addc <- function(model, spec, pop, term, b, se, p, n, ev = NA, scale = "HR") co[[length(co) + 1]] <<- data.table(model = model, spec = spec, population = pop, term = term, scale = scale, beta = b, se = se, effect = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = p, n = n, events = ev)
pr <- function(hdr, d) { L("\n", hdr); L(sprintf("   %-34s %8s %7s %22s %9s", "term", "beta", "SE", paste0(d$scale[1], " (95% CI)"), "P")); for (i in seq_len(nrow(d))) L(sprintf("   %-34s %+8.3f %7.3f %8.2f (%.2f-%.2f) %9.4f", d$term[i], d$beta[i], d$se[i], d$effect[i], d$lo[i], d$hi[i], d$p[i])) }
lin <- function(b, V, i, j) { e <- b[i] + b[j]; s <- sqrt(V[i, i] + V[j, j] + 2 * V[i, j]); c(e, s, 2 * pnorm(-abs(e / s))) }
# ================================================================ Model B
cp <- fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id")); cp <- merge(cp, S, by = "record_id"); cpf <- merge(cp, cv, by = "record_id")
L("==== 39: Model B (gap-time relapse Cox, cluster-robust SE): ", uniqueN(cp$record_id), " patients, ", sum(cp$event), " relapses; DR ", uniqueN(cp[dr == 1]$record_id), " patients / ", sum(cp[dr == 1]$event), " relapses; non-DR ", uniqueN(cp[dr == 0]$record_id), " / ", sum(cp[dr == 0]$event))
PAPB <- "onset_young + PC1 + PC2 + surg_tv"; FULLB <- paste(c(BASE, "surg_tv"), collapse = " + ")
fitB <- function(id, spec, pop, d, rhs, covs) { d <- d[complete.cases(d[, covs, with = FALSE])]; m <- coxph(as.formula(paste("Surv(start, stop, event) ~", rhs, "+ cluster(record_id)")), data = d); s <- summary(m)$coefficients; n <- uniqueN(d$record_id)
  for (t in rownames(s)) addc(id, spec, pop, t, s[t, "coef"], s[t, "robust se"], s[t, "Pr(>|z|)"], n, m$nevent)
  if ("z:dr" %in% rownames(s)) { r <- lin(coef(m), vcov(m), "z", "z:dr"); addc(id, spec, pop, "PRS in DR (z + z:dr)", r[1], r[2], r[3], n, m$nevent) }
  pr(sprintf("-- %s: Model B, %s, %s [%d patients, %d relapses]", id, spec, pop, n, m$nevent), rbindlist(co)[model == id]); m }
B1 <- fitB("B1", "paper model", "DR only", cp[dr == 1], paste("z +", PAPB), c("z", "onset_young", "PC1", "PC2", "surg_tv"))
B2 <- fitB("B2", "paper model", "all patients, PRS x DR", cp, paste("z * dr +", PAPB), c("z", "dr", "onset_young", "PC1", "PC2", "surg_tv"))
B3 <- fitB("B3", "full covariate set", "DR only", cpf[dr == 1], paste("z +", FULLB), c("z", BASE, "surg_tv"))
B4 <- fitB("B4", "full covariate set", "all patients, PRS x DR", cpf, paste("z * dr +", FULLB), c("z", "dr", BASE, "surg_tv"))
# ================================================================ Model A (plain CTMC, as 24)
pa <- pat0[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2 & record_id %in% S$record_id]; pa$dr <- as.integer(pa$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pa[[v]] <- (pa[[v]] - mean(pa[[v]], na.rm = TRUE)) / sd(pa[[v]], na.rm = TRUE)
pa$surg_year <- pa$surgery_year_extractor; pa$res_flag <- as.integer(pa$resection_ref == 1); pa$res_flag[is.na(pa$res_flag)] <- 0; pa <- merge(pa, S, by = "record_id")
mm <- model.matrix(~ female + gPC1 + gPC2 + gPC3 + gPC4 + gPC5 + gPC6 + gPC7 + gPC8 + gPC9 + gPC10 + age_onset_binned + imaging_category + eeg_any_abnormal, data = model.frame(~ ., cv[, c("record_id", BASE), with = FALSE], na.action = na.pass))[, -1]
colnames(mm) <- gsub("[^A-Za-z0-9_]", "_", colnames(mm)); FC <- colnames(mm); cvm <- cbind(cv[, .(record_id)], as.data.table(mm))
panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
ob0 <- merge(panel[record_id %in% pa$record_id], pa[, .(record_id, z, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]
ob0$year <- as.numeric(substr(ob0$note_date, 1, 4)) + (as.numeric(substr(ob0$note_date, 6, 7)) - 0.5) / 12; ob0$surg_tv <- ifelse(!is.na(ob0$surg_year), as.integer(ob0$year >= ob0$surg_year + 0.5), ob0$res_flag); ob0$y <- ifelse(ob0$state == "S", 1L, ifelse(ob0$state == "O", 2L, 0L)); ob0 <- ob0[!duplicated(ob0[, .(record_id, t_years)])]
ob0$zx <- ob0$z * ob0$dr; ob0[, tt := t_years - min(t_years), by = record_id]; ob0 <- merge(ob0, cvm, by = "record_id", all.x = TRUE)[order(record_id, t_years)]
ctmc_ll <- function(a_SO, a_OS, b, D) { k <- ncol(D$X); qso <- exp(a_SO + drop(D$X %*% b[1:k])); qos <- exp(a_OS + drop(D$X %*% b[(k + 1):(2 * k)])); s <- qso + qos; E <- exp(-s * D$dt); piO <- qso / s
  p12 <- piO * (1 - E); p11 <- 1 - p12; p21 <- (1 - piO) * (1 - E); p22 <- 1 - p21; a1 <- numeric(D$n); a2 <- numeric(D$n); lw <- numeric(D$n); f <- D$idx == 1; y1 <- D$y[f]; a1[D$pid[f]] <- as.numeric(y1 != 2); a2[D$pid[f]] <- as.numeric(y1 != 1)
  for (j in 2:D$maxidx) { r <- which(D$idx == j); if (!length(r)) break; id <- D$pid[r]; e1 <- as.numeric(D$y[r] != 2); e2 <- as.numeric(D$y[r] != 1); n1 <- (a1[id] * p11[r] + a2[id] * p21[r]) * e1; n2 <- (a1[id] * p12[r] + a2[id] * p22[r]) * e2; sc <- pmax(n1 + n2, 1e-300); a1[id] <- n1 / sc; a2[id] <- n2 / sc; lw[id] <- lw[id] + log(sc) }
  lw }
fitA <- function(ob, cols) { ob <- ob[complete.cases(ob[, cols, with = FALSE])]; D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, cols, with = FALSE])); k <- length(cols)
  nll <- function(p) { v <- -sum(ctmc_ll(p[1], p[2], p[3:(2 + 2 * k)], D)); if (is.finite(v)) v else 1e10 }   # guard: non-finite likelihood far from the optimum (many covariates)
  f <- tryCatch(optim(c(log(0.3), log(0.3), rep(0, 2 * k)), nll, method = "BFGS", hessian = TRUE, control = list(maxit = 20000, reltol = 1e-11)), error = function(e) NULL)
  if (is.null(f)) return(list(par = NULL, V = NULL, k = k, cols = cols, n = length(unique(ob$record_id)), nobs = nrow(ob), ll = NA, ok = FALSE, conv = -1))
  V <- tryCatch(solve(f$hessian), error = function(e) NULL); ok <- !is.null(V) && all(is.finite(diag(V))) && all(diag(V) > 0) && f$convergence == 0
  list(par = f$par, V = V, k = k, cols = cols, n = length(unique(ob$record_id)), nobs = nrow(ob), ll = -f$value, ok = ok, conv = f$convergence) }
termA <- function(f, js) { i1 <- 2 + js; i2 <- 2 + f$k + js; b1 <- sum(f$par[i1]); b2 <- sum(f$par[i2]); V <- f$V; s1 <- sqrt(sum(V[i1, i1])); s2 <- sqrt(sum(V[i2, i2])); bd <- b1 - b2; sd_ <- sqrt(sum(V[i1, i1]) + sum(V[i2, i2]) - 2 * sum(V[i1, i2])); P <- function(b, s) 2 * pnorm(-abs(b / s))
  list(so = c(b1, s1, P(b1, s1)), os = c(b2, s2, P(b2, s2)), odds = c(bd, sd_, P(bd, sd_))) }
tabA <- function(id, spec, pop, f) { if (!f$ok) { L(sprintf("\n-- %s: Model A, %s, %s: NOT REPORTED (convergence code %d; Hessian %s) [%d patients, %d parameters]", id, spec, pop, f$conv, if (is.null(f$V)) "singular" else "not positive definite", f$n, 2 + 2 * f$k)); return(invisible()) }
  rows <- as.list(seq_along(f$cols)); names(rows) <- f$cols; if (all(c("z", "zx") %in% f$cols)) rows[["PRS in DR (z + zx)"]] <- match(c("z", "zx"), f$cols)
  L(sprintf("\n-- %s: Model A (CTMC), %s, %s [%d patients, %d visit rows, log-likelihood %.2f]", id, spec, pop, f$n, f$nobs, f$ll)); L(sprintf("   baseline rates per year at covariates 0: relapse (S->O) %.3f, remission (O->S) %.3f", exp(f$par[1]), exp(f$par[2])))
  L(sprintf("   %-34s | %-34s | %-34s | %-34s", "term", "relapse rate ratio (95% CI), P", "remission rate ratio (95% CI), P", "long-run odds of ongoing (95% CI), P"))
  for (t in names(rows)) { r <- termA(f, rows[[t]]); g <- function(x) sprintf("%5.2f (%.2f-%.2f) p %.4f", exp(x[1]), exp(x[1] - 1.96 * x[2]), exp(x[1] + 1.96 * x[2]), x[3]); L(sprintf("   %-34s | %-34s | %-34s | %-34s", t, g(r$so), g(r$os), g(r$odds)))
    addc(id, spec, pop, t, r$so[1], r$so[2], r$so[3], f$n, NA, "relapse rate ratio"); addc(id, spec, pop, t, r$os[1], r$os[2], r$os[3], f$n, NA, "remission rate ratio"); addc(id, spec, pop, t, r$odds[1], r$odds[2], r$odds[3], f$n, NA, "long-run odds ratio") } }
L("\n==== Model A (two-state CTMC on visit states; model-based SE): ", uniqueN(ob0$record_id), " patients (DR ", uniqueN(ob0[dr == 1]$record_id), ", non-DR ", uniqueN(ob0[dr == 0]$record_id), ")")
A1 <- fitA(ob0[dr == 1], c("z", "PC1", "PC2", "surg_tv")); tabA("A1", "paper model", "DR only", A1)
A2 <- fitA(ob0, c("z", "dr", "zx", "PC1", "PC2", "surg_tv")); tabA("A2", "paper model", "all patients, PRS x DR", A2)
A3 <- fitA(ob0[dr == 1], c("z", FC, "surg_tv")); tabA("A3", "full covariate set", "DR only", A3)
A4 <- fitA(ob0, c("z", "dr", "zx", FC, "surg_tv")); tabA("A4", "full covariate set", "all patients, PRS x DR", A4)
# ================================================================ time ongoing (occupancy from the score-free Model A fit, as 09/29)
D <- hmm2_prepare(ob0, ob0$record_id, ob0$t_years, ob0$y, X = as.data.frame(ob0[, .(dr, PC1, PC2, surg_tv)])); fo <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(fo$est, D, fo$emax, c(0, 0))
occ <- merge(merge(data.table(record_id = unique(ob0$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pa[, .(record_id, z, dr, PC1, PC2)], by = "record_id"), cv, by = "record_id", all.x = TRUE)
FULLO <- paste(c(BASE, "surg_any"), collapse = " + ")
fitO <- function(id, spec, pop, d, rhs, covs) { d <- d[complete.cases(d[, covs, with = FALSE])]; m <- glm(as.formula(paste("frac_O ~", rhs)), data = d, family = quasibinomial(), weights = fu); s <- summary(m)$coefficients
  for (t in rownames(s)) addc(id, spec, pop, t, s[t, 1], s[t, 2], s[t, 4], nrow(d), NA, "OR")
  if ("z:dr" %in% rownames(s)) { b <- coef(m); V <- vcov(m); e <- b["z"] + b["z:dr"]; se <- sqrt(V["z", "z"] + V["z:dr", "z:dr"] + 2 * V["z", "z:dr"]); addc(id, spec, pop, "PRS in DR (z + z:dr)", e, se, 2 * pt(-abs(e / se), m$df.residual), nrow(d), NA, "OR") }
  pr(sprintf("-- %s: time with ongoing seizures (quasi-binomial, follow-up weighted), %s, %s [%d patients]", id, spec, pop, nrow(d)), rbindlist(co)[model == id]); m }
L("\n==== Time with ongoing seizures: ", nrow(occ), " patients (DR ", sum(occ$dr == 1), ")")
O1 <- fitO("O1", "paper model", "DR only", occ[dr == 1], "z + PC1 + PC2", c("z", "PC1", "PC2")); O2 <- fitO("O2", "paper model", "all patients, PRS x DR", occ, "z * dr + PC1 + PC2", c("z", "dr", "PC1", "PC2"))
O3 <- fitO("O3", "full covariate set", "DR only", occ[dr == 1], paste("z +", FULLO), c("z", BASE, "surg_any")); O4 <- fitO("O4", "full covariate set", "all patients, PRS x DR", occ, paste("z * dr +", FULLO), c("z", "dr", BASE, "surg_any"))
fwrite(rbindlist(co), file.path(OUT, "39_coefficients.csv"))
# ================================================================ Part 2: curves
cu <- list(); addcu <- function(...) cu[[length(cu) + 1]] <<- data.table(...); tg <- seq(0, 8, by = 0.05); NSIM <- 4000
curveA <- function(f, xrow, fig, group) { dr_ <- mvrnorm(NSIM, f$par, f$V); k <- f$k; calc <- function(p) { qso <- exp(p[1] + sum(p[3:(2 + k)] * xrow)); qos <- exp(p[2] + sum(p[(3 + k):(2 + 2 * k)] * xrow)); lam <- qso + qos; pi <- qso / lam; rbind(pi * (1 - exp(-lam * tg)), pi + (1 - pi) * exp(-lam * tg)) }
  e <- calc(f$par); sims <- array(apply(dr_, 1, calc), c(2, length(tg), NSIM)); for (s in 1:2) addcu(figure = fig, model = "A", group = group, start = c("seizure-free at time 0", "ongoing seizures at time 0")[s], t = tg, est = e[s, ], lo = apply(sims[s, , ], 1, quantile, .025), hi = apply(sims[s, , ], 1, quantile, .975))
  qso <- exp(f$par[1] + sum(f$par[3:(2 + k)] * xrow)); qos <- exp(f$par[2] + sum(f$par[(3 + k):(2 + 2 * k)] * xrow)); L(sprintf("   %-34s relapse rate %.2f/y (mean seizure-free spell %.1f y), remission rate %.2f/y (mean spell with ongoing seizures %.1f y), long-run probability of ongoing seizures %.2f", group, qso, 1 / qso, qos, 1 / qos, qso / (qso + qos))) }
# (1) by DR status
A0 <- fitA(ob0, c("dr", "PC1", "PC2", "surg_tv")); L("\n==== Figure 1 data: curves by DR status (score-free models; other covariates at reference: mean PCs, no surgery, onset >= 18)"); tabA("A0", "score-free", "all patients", A0)
L("   Model A implied rates:"); curveA(A0, c(0, 0, 0, 0), "1 by DR status", "not drug-resistant"); curveA(A0, c(1, 0, 0, 0), "1 by DR status", "drug-resistant")
B0 <- coxph(Surv(start, stop, event) ~ dr + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cp); s0 <- summary(B0)$coefficients; for (t in rownames(s0)) addc("B0", "score-free", "all patients", t, s0[t, "coef"], s0[t, "robust se"], s0[t, "Pr(>|z|)"], uniqueN(cp$record_id), B0$nevent)
pr(sprintf("-- B0: Model B, score-free, all patients [%d patients, %d relapses]", uniqueN(cp$record_id), B0$nevent), rbindlist(co)[model == "B0"])
sfB <- function(m, nd, fig, groups) { sf <- survfit(m, newdata = nd, conf.type = "log-log"); for (j in seq_along(groups)) { k <- sf$time <= 5; addcu(figure = fig, model = "B", group = groups[j], start = "time since last seizure", t = sf$time[k], est = 1 - sf$surv[k, j], lo = 1 - sf$upper[k, j], hi = 1 - sf$lower[k, j])
    for (tt_ in c(0.5, 1, 2, 5)) { i <- max(which(sf$time <= tt_)); L(sprintf("   %-34s probability of relapse by %.1f y since last seizure: %.2f (%.2f-%.2f)", groups[j], tt_, 1 - sf$surv[i, j], 1 - sf$upper[i, j], 1 - sf$lower[i, j])) } } }
L("   Model B (Cox) predicted relapse:"); sfB(B0, data.frame(dr = c(0, 1), onset_young = 0, PC1 = 0, PC2 = 0, surg_tv = 0), "1 by DR status", c("not drug-resistant", "drug-resistant"))
km <- survfit(Surv(start, stop, event) ~ dr, data = cp); ks <- summary(km, times = seq(0.05, 5, by = 0.05), extend = TRUE); addcu(figure = "1 by DR status", model = "B-KM", group = ifelse(ks$strata == "dr=1", "drug-resistant", "not drug-resistant"), start = "left-truncated Kaplan-Meier", t = ks$time, est = 1 - ks$surv, lo = 1 - ks$upper, hi = 1 - ks$lower)
obs <- ob0[y > 0 & tt >= 0][, yr := pmin(floor(tt), 7)][, .(n_visits = .N, n_patients = uniqueN(record_id), prop_ongoing = mean(y == 2)), by = .(dr, yr)][order(dr, yr)]; obs[n_patients < 5, prop_ongoing := NA]; fwrite(obs, file.path(OUT, "39_observed.csv"))
L("\n   observed proportion of dated visits with ongoing seizures, by year since first note (7 = 7 or more):"); for (i in seq_len(nrow(obs))) L(sprintf("   %-18s year %d: %s of %d visits (%s patients)", ifelse(obs$dr[i] == 1, "drug-resistant", "not drug-resistant"), obs$yr[i], ifelse(is.na(obs$prop_ongoing[i]), "<5 patients", sprintf("%.2f", obs$prop_ongoing[i])), obs$n_visits[i], ifelse(obs$n_patients[i] < 5, "<5", as.character(obs$n_patients[i]))))
# (2) time-varying DR effect ----------------------------------------------------------------------------------------------------------
wn <- list(); addw <- function(...) wn[[length(wn) + 1]] <<- data.table(...)
cs <- survSplit(Surv(start, stop, event) ~ ., data = as.data.frame(cp), cut = c(0.5, 1), episode = "win", start = "start", end = "stop"); cs <- as.data.table(cs); WL <- c("0-6 months", "6-12 months", ">= 12 months")
L("\n==== Figure 2 data: time-varying DR effect"); L("-- Model B: HR for drug resistance by time since the last seizure (all patients; onset<18, PC1-2, surgery; cluster-robust)")
for (k in 1:3) cs[[paste0("dr_w", k)]] <- as.integer(cs$dr == 1 & cs$win == k); mw <- coxph(Surv(start, stop, event) ~ dr_w1 + dr_w2 + dr_w3 + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cs); sw <- summary(mw)$coefficients
for (k in 1:3) { t <- paste0("dr_w", k); ev1 <- sum(cs$event[cs$win == k & cs$dr == 1]); ev0 <- sum(cs$event[cs$win == k & cs$dr == 0]); addw(model = "B", effect = "DR", group = "all patients", window = WL[k], scale = "HR", beta = sw[t, "coef"], se = sw[t, "robust se"], p = sw[t, "Pr(>|z|)"], events_dr = ev1, events_nondr = ev0)
  L(sprintf("   %-14s HR %.2f (%.2f-%.2f) p %.4f   [relapses: DR %d, non-DR %s]", WL[k], exp(sw[t, "coef"]), exp(sw[t, "coef"] - 1.96 * sw[t, "robust se"]), exp(sw[t, "coef"] + 1.96 * sw[t, "robust se"]), sw[t, "Pr(>|z|)"], ev1, ifelse(ev0 < 5, "<5", as.character(ev0)))) }
Cm <- rbind(c(1, -1, 0), c(1, 0, -1)); bw <- coef(mw)[1:3]; Vw <- vcov(mw)[1:3, 1:3]; q <- as.numeric(t(Cm %*% bw) %*% solve(Cm %*% Vw %*% t(Cm)) %*% (Cm %*% bw)); L(sprintf("   equality of the three window HRs: robust Wald chi2 %.2f (2 df), p %.4f", q, pchisq(q, 2, lower.tail = FALSE)))
mt <- coxph(Surv(start, stop, event) ~ dr + tt(dr) + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cp, tt = function(x, t, ...) x * log(t)); st <- summary(mt)$coefficients
L(sprintf("   DR x log(years since last seizure): coefficient %+.3f (robust SE %.3f), p %.4f; DR log-HR at 1 year %+.3f", st["tt(dr)", "coef"], st["tt(dr)", "robust se"], st["tt(dr)", "Pr(>|z|)"], st["dr", "coef"]))
zp <- cox.zph(B0, transform = "km"); L(sprintf("   Schoenfeld test (KM transform): DR p %.4f; surgery p %.4g; global p %.4g", zp$table["dr", "p"], zp$table["surg_tv", "p"], zp$table["GLOBAL", "p"]))
zd <- data.table(time = zp$time, y = zp$y[, "dr"]); ml <- lm(y ~ ns(log(time), df = 3), data = zd); gt <- data.table(time = exp(seq(log(0.05), log(5), length.out = 120))); pp <- predict(ml, gt, se.fit = TRUE); fwrite(data.table(model = "B", effect = "DR", time = gt$time, beta = pp$fit, lo = pp$fit - 1.96 * pp$se.fit, hi = pp$fit + 1.96 * pp$se.fit), file.path(OUT, "39_beta_t.csv"))
# Model A: DR effect by follow-up window (time since first note at the start of each inter-visit interval)
ob0$w2 <- as.integer(ob0$tt >= 1 & ob0$tt < 3); ob0$w3 <- as.integer(ob0$tt >= 3); ob0$drw2 <- ob0$dr * ob0$w2; ob0$drw3 <- ob0$dr * ob0$w3; AW <- fitA(ob0, c("dr", "w2", "w3", "drw2", "drw3", "PC1", "PC2", "surg_tv")); AN <- fitA(ob0, c("dr", "w2", "w3", "PC1", "PC2", "surg_tv")); WA <- c("0-1 years", "1-3 years", ">= 3 years")
L("\n-- Model A: DR effect by follow-up window (years since first note at the start of the interval; PC1-2, surgery; window main effects included)")
if (AW$ok) { iv <- ob0[, .SD[-.N], by = record_id]; iv[, w := 1 + w2 + 2 * w3]; nint <- iv[, .N, by = .(w, dr)]
  for (k in 1:3) { js <- if (k == 1) 1 else c(1, 2 + k); r <- termA(AW, js); n1 <- nint[w == k & dr == 1]$N; n0 <- nint[w == k & dr == 0]$N
    for (sc in c("so", "os", "odds")) addw(model = "A", effect = "DR", group = "all patients", window = WA[k], scale = c(so = "relapse rate ratio", os = "remission rate ratio", odds = "long-run odds ratio")[sc], beta = r[[sc]][1], se = r[[sc]][2], p = r[[sc]][3], events_dr = n1, events_nondr = n0)
    g <- function(x) sprintf("%5.2f (%.2f-%.2f) p %.4f", exp(x[1]), exp(x[1] - 1.96 * x[2]), exp(x[1] + 1.96 * x[2]), x[3]); L(sprintf("   %-11s relapse rate ratio %s | remission rate ratio %s | long-run odds ratio %s   [intervals: DR %d, non-DR %d]", WA[k], g(r$so), g(r$os), g(r$odds), n1, n0)) }
  lr <- 2 * (AW$ll - AN$ll); L(sprintf("   likelihood-ratio test, DR effect constant across windows (4 df): chi2 %.2f, p %.4f", lr, pchisq(lr, 4, lower.tail = FALSE))) } else L("   windowed Model A did not converge with an invertible Hessian; not reported")
# (3) PRS effect within DR and non-DR ---------------------------------------------------------------------------------------------------
L("\n==== Figure 3 data: PRS effect within DR and non-DR"); L("   Model B predicted relapse at PRS -1 SD and +1 SD (B2; other covariates at reference):")
nd <- expand.grid(z = c(-1, 1), dr = c(0, 1)); nd$onset_young <- 0; nd$PC1 <- 0; nd$PC2 <- 0; nd$surg_tv <- 0; sfB(B2, nd, "3 PRS within DR", paste0(ifelse(nd$dr == 1, "drug-resistant", "not drug-resistant"), ", PRS ", ifelse(nd$z > 0, "+1 SD", "-1 SD")))
L("   Model A implied rates at PRS -1 SD and +1 SD (A2):"); for (d_ in 0:1) for (z_ in c(-1, 1)) curveA(A2, c(z_, d_, z_ * d_, 0, 0, 0), "3 PRS within DR", paste0(ifelse(d_ == 1, "drug-resistant", "not drug-resistant"), ", PRS ", ifelse(z_ > 0, "+1 SD", "-1 SD")))
L("\n-- Model B: PRS HR per SD by time since the last seizure, within DR and within non-DR (separate fits; onset<18, PC1-2, surgery)")
for (g_ in 1:0) { d <- cs[dr == g_]; for (k in 1:3) d[[paste0("z_w", k)]] <- d$z * (d$win == k); m <- coxph(Surv(start, stop, event) ~ z_w1 + z_w2 + z_w3 + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = d); s <- summary(m)$coefficients
  for (k in 1:3) { t <- paste0("z_w", k); ev <- sum(d$event[d$win == k]); addw(model = "B", effect = "PRS", group = ifelse(g_ == 1, "drug-resistant", "not drug-resistant"), window = WL[k], scale = "HR", beta = s[t, "coef"], se = s[t, "robust se"], p = s[t, "Pr(>|z|)"], events_dr = if (g_ == 1) ev else NA, events_nondr = if (g_ == 0) ev else NA)
    L(sprintf("   %-18s %-14s HR %.2f (%.2f-%.2f) p %.4f   [%s relapses]", ifelse(g_ == 1, "drug-resistant", "not drug-resistant"), WL[k], exp(s[t, "coef"]), exp(s[t, "coef"] - 1.96 * s[t, "robust se"]), exp(s[t, "coef"] + 1.96 * s[t, "robust se"]), s[t, "Pr(>|z|)"], ifelse(ev < 5, "<5", as.character(ev)))) } }
fwrite(rbindlist(cu), file.path(OUT, "39_curves.csv")); fwrite(rbindlist(wn), file.path(OUT, "39_windows.csv")); fwrite(rbindlist(co), file.path(OUT, "39_coefficients.csv")); close(log)
