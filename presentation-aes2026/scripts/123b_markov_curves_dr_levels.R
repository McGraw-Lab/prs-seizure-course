# Data for the reworked slide 18 of AES deck v33.
suppressPackageStartupMessages({library(data.table); library(survival); library(splines); library(MASS)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R"); set.seed(39)
ROOT <- "/path/to/project"; G <- file.path(ROOT, "genetic_data"); DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- file.path(ROOT, "outputs/immune_prs")
log <- file(file.path(OUT, "123b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log); flush(log) }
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
cp <- fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id")); cp <- merge(cp, S, by = "record_id"); cpf <- merge(cp, cv, by = "record_id")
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
nllA <- function(p, D, k) { v <- -sum(ctmc_ll(p[1], p[2], p[3:(2 + 2 * k)], D)); if (is.finite(v)) v else 1e10 }
fitA <- function(ob, cols, warm = NULL) { ob <- ob[complete.cases(ob[, cols, with = FALSE])]; D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, cols, with = FALSE])); k <- length(cols)
  st <- list(zero = c(log(0.3), log(0.3), rep(0, 2 * k))); if (!is.null(warm)) { s <- st$zero; s[1:2] <- warm$par[1:2]; m <- match(cols, warm$cols); ok <- !is.na(m); s[2 + which(ok)] <- warm$par[2 + m[ok]]; s[2 + k + which(ok)] <- warm$par[2 + warm$k + m[ok]]; st$warm <- s }
  fs <- lapply(st, function(s) tryCatch(optim(s, nllA, D = D, k = k, method = "BFGS", hessian = TRUE, control = list(maxit = 20000, reltol = 1e-12)), error = function(e) NULL)); vals <- sapply(fs, function(f) if (is.null(f)) NA else f$value); f <- fs[[which.min(vals)]]
  ev <- tryCatch(eigen(f$hessian, symmetric = TRUE, only.values = TRUE)$values, error = function(e) NA); V <- tryCatch(solve(f$hessian), error = function(e) NULL); ok <- !is.null(V) && all(is.finite(diag(V))) && all(diag(V) > 0) && f$convergence == 0 && min(ev) > 1e-6
  list(par = f$par, V = V, k = k, cols = cols, n = length(unique(ob$record_id)), nobs = nrow(ob), ll = -f$value, ok = ok, conv = f$convergence, ll_starts = -vals, eig_min = min(ev), eig_max = max(ev), maxabs = max(abs(f$par[-(1:2)]))) }
G_ <- function(b, s) sprintf("%5.2f (%.2f-%.2f) p %.4f", exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s), 2 * pnorm(-abs(b / s)))
con <- function(f, js) { i1 <- 2 + js; i2 <- 2 + f$k + js; V <- f$V; b1 <- sum(f$par[i1]); b2 <- sum(f$par[i2]); s1 <- sqrt(sum(V[i1, i1])); s2 <- sqrt(sum(V[i2, i2])); c12 <- sum(V[i1, i2]); list(so = c(b1, s1), os = c(b2, s2), odds = c(b1 - b2, sqrt(s1^2 + s2^2 - 2 * c12)), turn = c(b1 + b2, sqrt(s1^2 + s2^2 + 2 * c12)),
  joint = { b <- c(b1, b2); Vj <- matrix(c(s1^2, c12, c12, s2^2), 2); q <- as.numeric(t(b) %*% solve(Vj) %*% b); pchisq(q, 2, lower.tail = FALSE) }) }
f <- fitA(ob0, c("z", "dr", "PC1", "PC2", "surg_tv")); k <- f$k; jz <- match("z", f$cols); jd <- match("dr", f$cols); L(sprintf("== all patients, PRS + DR + PC1-2 + surgery: %d patients, %d visits, log-likelihood %.2f, identified %s", f$n, f$nobs, f$ll, f$ok))
fi <- fitA(ob0, c("z", "dr", "zx", "PC1", "PC2", "surg_tv"), warm = f); L(sprintf("PRS x DR interaction: likelihood-ratio chi2 %.2f on 2 df, P = %.3f", 2 * (fi$ll - f$ll), pchisq(2 * (fi$ll - f$ll), 2, lower.tail = FALSE)))
ef <- list(); for (t in c("z", "dr")) { c_ <- con(f, match(t, f$cols)); for (q in c("so", "os", "odds")) { b <- c_[[q]][1]; s <- c_[[q]][2]
  ef[[length(ef) + 1]] <- data.table(term = t, quantity = c(so = "relapse rate ratio", os = "remission rate ratio", odds = "long-run odds ratio")[q], beta = b, se = s, est = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s), p = 2 * pnorm(-abs(b / s))) } }
# ratios of mean spell lengths: seizure-free spell = 1 / relapse rate; spell with ongoing seizures = 1 / remission rate
for (t in c("z", "dr")) { c_ <- con(f, match(t, f$cols)); m <- ifelse(t == "z", 2, 1); for (q in c("so", "os")) { b <- -m * c_[[q]][1]; s <- m * c_[[q]][2]
  ef[[length(ef) + 1]] <- data.table(term = t, quantity = paste0(c(so = "seizure-free spell ratio", os = "ongoing-seizure spell ratio")[q], ifelse(t == "z", " (+1 vs -1 SD)", " (DR vs not)")), beta = b, se = s, est = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s), p = 2 * pnorm(-abs(b / s))) } }
ef <- rbindlist(ef); for (i in seq_len(nrow(ef))) L(sprintf("   %-4s %-42s %5.2f (%.2f-%.2f)  P = %.4f", ef$term[i], ef$quantity[i], ef$est[i], ef$lo[i], ef$hi[i], ef$p[i])); fwrite(ef, file.path(OUT, "123b_effects.csv"))
dr_ <- MASS::mvrnorm(4000, f$par, f$V); tg <- seq(0, 3, by = 0.025); cu <- list()
for (d_ in 0:1) for (z_ in c(-1.5, 0, 1.5)) { q <- function(p) { so <- exp(p[1] + p[2 + jz] * z_ + p[2 + jd] * d_); os <- exp(p[2] + p[2 + k + jz] * z_ + p[2 + k + jd] * d_); s <- so + os; c(so / s * (1 - exp(-s * tg)), os / s * (1 - exp(-s * tg))) }
  e <- q(f$par); s <- apply(dr_, 1, q); lo <- apply(s, 1, quantile, .025); hi <- apply(s, 1, quantile, .975); n <- length(tg)
  cu[[length(cu) + 1]] <- data.table(dr = d_, z = z_, curve = rep(c("ongoing | seizure-free at visit", "seizure-free | ongoing at visit"), each = n), t = rep(tg, 2), est = e, lo = lo, hi = hi); i <- which(abs(tg - 1) < 1e-9)
  L(sprintf("   %-18s PRS %+.1f SD, 1 y: P(ongoing | seizure-free at visit) %.2f (%.2f-%.2f); P(seizure-free | ongoing at visit) %.2f (%.2f-%.2f)", ifelse(d_ == 1, "drug-resistant", "not drug-resistant"), z_, e[i], lo[i], hi[i], e[n + i], lo[n + i], hi[n + i])) }
fwrite(rbindlist(cu), file.path(OUT, "123b_curves.csv"))
zg <- seq(-2.5, 2.5, by = 0.05); lr <- list(); for (d_ in 0:1) { q <- function(p) { so <- exp(p[1] + p[2 + jz] * zg + p[2 + jd] * d_); os <- exp(p[2] + p[2 + k + jz] * zg + p[2 + k + jd] * d_); so / (so + os) }; e <- q(f$par); s <- apply(dr_, 1, q)
  lr[[length(lr) + 1]] <- data.table(dr = d_, z = zg, est = e, lo = apply(s, 1, quantile, .025), hi = apply(s, 1, quantile, .975)); for (z_ in c(-1.5, 0, 1.5)) { i <- which(abs(zg - z_) < 1e-9); L(sprintf("   %-18s PRS %+.1f SD: long-run probability of ongoing seizures %.2f (%.2f-%.2f)", ifelse(d_ == 1, "drug-resistant", "not drug-resistant"), z_, e[i], lr[[length(lr)]]$lo[i], lr[[length(lr)]]$hi[i])) } }
fwrite(rbindlist(lr), file.path(OUT, "123b_longrun.csv"))
# ---- observed state changes between consecutive visits, drug-resistant patients, thirds of the PRS; exploratory clustered trend tests
suppressPackageStartupMessages(library(sandwich)); u <- ob0[dr == 1 & y > 0, .(record_id, t_years, y, z)][order(record_id, t_years)]; u[, nxt := shift(y, -1), by = record_id]; u <- u[!is.na(nxt)]; u[, chg := as.integer(nxt != y)]
pz <- unique(u[, .(record_id, z)]); cuts <- quantile(unique(ob0[dr == 1, .(record_id, z)])$z, c(1/3, 2/3)); u[, third := cut(z, c(-Inf, cuts, Inf), labels = c("bottom", "middle", "top"))]
E <- u[, .(changed = sum(chg), intervals = .N, patients = uniqueN(record_id)), by = .(from = ifelse(y == 1, "seizure-free", "ongoing seizures"), third)][order(from, third)]; E[, prop := changed / intervals]
for (i in seq_len(nrow(E))) L(sprintf("   observed, from %-17s %-6s third: %3d of %3d intervals changed state (%.2f); %s patients", E$from[i], E$third[i], E$changed[i], E$intervals[i], E$prop[i], ifelse(E$patients[i] < 5, "<5", as.character(E$patients[i]))))
tr <- list(); for (st in 1:2) { d <- u[y == st]; m <- glm(chg ~ z, binomial, data = d); V <- vcovCL(m, cluster = d$record_id); b <- coef(m)["z"]; s <- sqrt(V["z", "z"])
  tr[[st]] <- data.table(from = c("seizure-free", "ongoing seizures")[st], or = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s), p = 2 * pnorm(-abs(b / s)), intervals = nrow(d), patients = uniqueN(d$record_id))
  L(sprintf("   exploratory trend, intervals starting %-17s: OR of a change of state per SD of PRS %.2f (%.2f-%.2f), P = %.4f; %d intervals, %d patients (logistic, patient-clustered variance)", tr[[st]]$from, exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s), tr[[st]]$p, nrow(d), uniqueN(d$record_id))) }
fwrite(merge(E, rbindlist(tr), by = "from", suffixes = c("", "_trend")), file.path(OUT, "123b_observed.csv")); close(log)
