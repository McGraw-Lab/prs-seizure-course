# Calibration within thirds of the neutrophil-count score and decision curves.
a <- commandArgs(trailingOnly = TRUE); NB <- if (length(a)) as.integer(a[1]) else 500L; NREP <- 20L; K <- 10L; PT <- seq(0.05, 0.95, 0.05)
txt <- readLines("/path/to/project/analyses/immune_prs/39c_modelA_identification_prs_by_process.R"); i <- grep("^# =+ \\(1\\) diagnostics", txt)[1]; eval(parse(text = sub("39c_log.txt", "60_log.txt", txt[1:(i - 1)], fixed = TRUE))); set.seed(60)
SM <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); X <- SM[, .(record_id, nz = neutrophil_count.ldpred2_auto)]
D <- hmm2_prepare(ob0, ob0$record_id, ob0$t_years, ob0$y, X = as.data.frame(ob0[, .(dr, PC1, PC2, surg_tv)])); fo <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(fo$est, D, fo$emax, c(0, 0)); occ0 <- merge(data.table(record_id = unique(ob0$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pa[, .(record_id, dr, PC1, PC2)], by = "record_id"); occ0[, hi := as.integer(frac_O > 0.5)]
cpz <- copy(cp)[, setdiff(names(cp), "z"), with = FALSE]; cpz[, ord := .I]; cpz[, new := as.integer(seq_len(.N) == 1 | shift(event, fill = 1) == 1 | abs(start - shift(stop, fill = -1)) > 1e-9), by = record_id]; cpz[, spell := paste(record_id, cumsum(new)), by = record_id]
cpz <- merge(cpz, X, by = "record_id"); setorder(cpz, ord); sp0 <- cpz[, .(s0 = start[1], ev = sum(event)), by = spell]
L(sprintf("=== 60 data: relapse rows %d, spells %d (events per spell max %d), observed from start %d, left-truncated %d; occupancy patients %d (proportion > 0.5: %d)", nrow(cpz), nrow(sp0), max(sp0$ev), sum(sp0$s0 == 0), sum(sp0$s0 > 0), nrow(merge(occ0, X, by = "record_id")), sum(merge(occ0, X, by = "record_id")$hi)))
CELL <- list("relapse within 1 y, drug-resistant" = list(d = cpz[dr == 1], clin = c("onset_young", "PC1", "PC2", "surg_tv"), type = "cox"), "relapse within 1 y, all patients" = list(d = cpz, clin = c("dr", "onset_young", "PC1", "PC2", "surg_tv"), type = "cox"),
             "time with ongoing seizures, drug-resistant" = list(d = merge(occ0[dr == 1], X, by = "record_id"), clin = c("PC1", "PC2"), type = "occ"), "time with ongoing seizures, all patients" = list(d = merge(occ0, X, by = "record_id"), clin = c("dr", "PC1", "PC2"), type = "occ"))
km1 <- function(t, e) if (!length(t)) NA_real_ else 1 - summary(survfit(Surv(t, e) ~ 1), times = 1, extend = TRUE)$surv
## out-of-fold predictions for one data set; 'orig' = original patient id used for folds. Returns one row per evaluation unit.
oof <- function(d, clin, type, fold) { fb <- c(clin, "nz"); out <- list()
  for (k in seq_len(K)) { te_i <- fold[d$orig] == k; tr <- d[!te_i]; te <- d[te_i]; if (!nrow(te)) next
    if (type == "cox") { u <- te[, c(.(time = max(stop), event = max(event), s0 = start[1]), lapply(.SD, function(v) v[1])), by = .(unit = spell), .SDcols = c("orig", fb)][s0 == 0]; if (!nrow(u)) next
      for (mn in c("A", "B")) { f <- if (mn == "A") clin else fb; m <- coxph(as.formula(paste("Surv(start, stop, event) ~", paste(f, collapse = " + "))), data = tr); bh <- basehaz(m, centered = FALSE); h1 <- max(c(0, bh$hazard[bh$time <= 1])); b <- coef(m); b[is.na(b)] <- 0; set(u, j = paste0("p", mn), value = 1 - exp(-h1 * exp(as.numeric(as.matrix(u[, ..f]) %*% b)))) } }
    else { u <- te[, c(.(unit = unit, orig = orig, frac_O = frac_O, fu = fu, hi = hi), .SD), .SDcols = fb]
      for (mn in c("A", "B")) { f <- if (mn == "A") clin else fb; m <- suppressWarnings(glm(as.formula(paste("frac_O ~", paste(f, collapse = " + "))), data = tr, family = quasibinomial(), weights = fu)); set(u, j = paste0("p", mn), value = predict(m, newdata = te, type = "response"))
        m2 <- suppressWarnings(glm(as.formula(paste("hi ~", paste(f, collapse = " + "))), data = tr, family = binomial())); set(u, j = paste0("b", mn), value = predict(m2, newdata = te, type = "response")) } }
    out[[k]] <- u }
  rbindlist(out) }
## metrics from evaluation units: calibration by third of the score and net benefit
metrics <- function(u, type) { u <- copy(u); u[, third := cut(nz, quantile(nz, c(0, 1/3, 2/3, 1)), labels = c("bottom", "middle", "top"), include.lowest = TRUE)]; r <- c()
  for (g in c("bottom", "middle", "top", "all")) { s <- if (g == "all") u else u[third == g]
    if (type == "cox") { o <- km1(s$time, s$event); eA <- mean(s$pA); eB <- mean(s$pB) } else { w <- s$fu / sum(s$fu); o <- sum(w * s$frac_O); eA <- sum(w * s$pA); eB <- sum(w * s$pB) }
    r[paste0("obs_", g)] <- o; r[paste0("expA_", g)] <- eA; r[paste0("expB_", g)] <- eB; r[paste0("oeA_", g)] <- o / eA; r[paste0("oeB_", g)] <- o / eB }
  r["oeA_top_over_bottom"] <- r["oeA_top"] / r["oeA_bottom"]; r["oeB_top_over_bottom"] <- r["oeB_top"] / r["oeB_bottom"]; r["obs_top_minus_bottom"] <- r["obs_top"] - r["obs_bottom"]
  nb <- function(p, pt) { sel <- p >= pt; if (!any(sel)) return(0); pr <- mean(sel); rk <- if (type == "cox") km1(u$time[sel], u$event[sel]) else mean(u$hi[sel]); pr * rk - pr * (1 - rk) * pt / (1 - pt) }
  pa_ <- if (type == "cox") u$pA else u$bA; pb_ <- if (type == "cox") u$pB else u$bB
  for (pt in PT) { k <- sprintf("%.2f", pt); r[paste0("nbA_", k)] <- nb(pa_, pt); r[paste0("nbB_", k)] <- nb(pb_, pt); r[paste0("nbAll_", k)] <- nb(rep(1, nrow(u)), pt); r[paste0("nbD_", k)] <- r[paste0("nbB_", k)] - r[paste0("nbA_", k)] }
  r }
CAL <- list(); NBO <- list()
for (cn in names(CELL)) { ce <- CELL[[cn]]; d <- copy(ce$d); d[, orig := record_id]; if (ce$type == "occ") d[, unit := record_id]; ids <- unique(d$orig)
  acc <- NULL; for (r in seq_len(NREP)) { fold <- setNames(sample(rep(seq_len(K), length.out = length(ids))), ids); u <- oof(d, ce$clin, ce$type, fold); setkey(u, unit); pc <- intersect(c("pA", "pB", "bA", "bB"), names(u)); if (is.null(acc)) acc <- u else for (v in pc) set(acc, j = v, value = acc[[v]] + u[acc$unit][[v]]) }
  pc <- intersect(c("pA", "pB", "bA", "bB"), names(acc)); for (v in pc) set(acc, j = v, value = acc[[v]] / NREP); est <- metrics(acc, ce$type)
  BS <- matrix(NA_real_, NB, length(est), dimnames = list(NULL, names(est)))
  for (b in seq_len(NB)) { draw <- sample(ids, replace = TRUE); db <- rbindlist(lapply(seq_along(draw), function(j) { x <- d[orig == draw[j]]; if (ce$type == "cox") x[, spell := paste(j, spell)] else x[, unit := paste(j, unit)]; x })); fold <- setNames(sample(rep(seq_len(K), length.out = length(ids))), ids)
    BS[b, ] <- tryCatch(metrics(oof(db, ce$clin, ce$type, fold), ce$type)[names(est)], error = function(e) rep(NA_real_, length(est))) }
  lo <- apply(BS, 2, quantile, .025, na.rm = TRUE); hi <- apply(BS, 2, quantile, .975, na.rm = TRUE); f <- function(k, dg = 2) sprintf(paste0("%.", dg, "f (%.", dg, "f to %.", dg, "f)"), est[k], lo[k], hi[k])
  L(sprintf("\n=== %s: %d patients, %d evaluation units%s; bootstrap %d (failed %d)", cn, length(ids), nrow(acc), if (ce$type == "cox") sprintf(" (spells observed from their start; %d relapses within follow-up)", sum(acc$event)) else sprintf(" (%d with proportion > 0.5)", sum(acc$hi)), NB, sum(is.na(BS[, 1]))))
  L(sprintf("   %s by third of the neutrophil-count score (95%% bootstrap interval)", if (ce$type == "cox") "risk of relapse within 1 year (Kaplan-Meier)" else "proportion of follow-up with ongoing seizures (weighted mean)")); L(sprintf("   %-8s %-22s %-22s %-22s %-22s %-22s", "third", "observed", "predicted, clinical", "predicted, + score", "O/E clinical", "O/E + score"))
  for (g in c("bottom", "middle", "top", "all")) L(sprintf("   %-8s %-22s %-22s %-22s %-22s %-22s", g, f(paste0("obs_", g)), f(paste0("expA_", g)), f(paste0("expB_", g)), f(paste0("oeA_", g)), f(paste0("oeB_", g))))
  L(sprintf("   observed, top minus bottom third: %s", f("obs_top_minus_bottom"))); L(sprintf("   O/E top third / O/E bottom third: clinical %s; + score %s", f("oeA_top_over_bottom"), f("oeB_top_over_bottom")))
  L(sprintf("   net benefit (%s); difference = + score minus clinical", if (ce$type == "cox") "event: relapse within 1 year" else "event: ongoing seizures for more than half of follow-up")); L(sprintf("   %-9s %-10s %-10s %-10s %s", "threshold", "treat all", "clinical", "+ score", "difference (95% interval)"))
  for (pt in PT) { k <- sprintf("%.2f", pt); L(sprintf("   %-9s %-10.3f %-10.3f %-10.3f %+.3f (%+.3f to %+.3f)%s", k, est[paste0("nbAll_", k)], est[paste0("nbA_", k)], est[paste0("nbB_", k)], est[paste0("nbD_", k)], lo[paste0("nbD_", k)], hi[paste0("nbD_", k)], if (lo[paste0("nbD_", k)] > 0 | hi[paste0("nbD_", k)] < 0) " *" else "")) }
  CAL[[cn]] <- data.table(cell = cn, metric = names(est), est = est, lo = lo, hi = hi)[!grepl("^nb", metric)]; NBO[[cn]] <- rbindlist(lapply(PT, function(pt) { k <- sprintf("%.2f", pt); data.table(cell = cn, threshold = pt, treat_all = est[paste0("nbAll_", k)], clinical = est[paste0("nbA_", k)], with_score = est[paste0("nbB_", k)], diff = est[paste0("nbD_", k)], diff_lo = lo[paste0("nbD_", k)], diff_hi = hi[paste0("nbD_", k)]) })) }
fwrite(rbindlist(CAL), file.path(OUT, "60_calibration.csv")); fwrite(rbindlist(NBO), file.path(OUT, "60_netbenefit.csv")); close(log)
