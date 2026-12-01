# Effect modification of the neutrophil-count PRS lead.
suppressPackageStartupMessages({library(data.table); library(survival)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R")
ROOT <- "/path/to/project"; G <- file.path(ROOT, "genetic_data"); DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- file.path(ROOT, "outputs/immune_prs")
log <- file(file.path(OUT, "24_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); SC <- "neutrophil_count.ldpred2_auto"
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id"))
link <- fread(file.path(ROOT, "outputs/rpdr_linkage/cohort_to_rpdr.csv"), colClasses = "character")[, .(record_id, EMPI)]; dem <- fread(file.path(ROOT, "prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"), sep = "|", colClasses = "character", select = c("EMPI", "Sex_At_Birth", "Gender_Legal_Sex"))
dem[, female := as.integer(grepl("^F", toupper(ifelse(Sex_At_Birth == "" | is.na(Sex_At_Birth), Gender_Legal_Sex, Sex_At_Birth))))]; sx <- unique(merge(link, dem[, .(EMPI, female)], by = "EMPI")[, .(record_id, female)], by = "record_id")
MOD <- pat[, .(record_id, lesional = fifelse(imaging_category %in% c("HS", "other_lesion"), 1L, fifelse(imaging_category %in% c("normal", "nonspecific"), 0L, NA_integer_)),
               lesional_strict = fifelse(imaging_category %in% c("HS", "other_lesion"), 1L, fifelse(imaging_category == "normal", 0L, NA_integer_)), resected = as.integer(!is.na(resection_ref) & resection_ref == 1))]
MOD <- merge(MOD, sx, by = "record_id", all.x = TRUE)
res <- list(); add <- function(...) res[[length(res) + 1]] <<- data.table(...)
rw <- function(m, v) { co <- summary(m)$coefficients; c(b = co[v, "coef"], se = co[v, "robust se"], p = co[v, "Pr(>|z|)"]) }
fmtr <- function(lab, b, se, p, n = NA, ev = NA, eff = "HR") sprintf("   %-58s %s %.2f (%.2f-%.2f) p %.4f%s", lab, eff, exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p, if (!is.na(n)) sprintf("   [%d patients, %d events]", n, ev) else "")
# ================================================================ (1) Model B relapse hazard, v2 build
cp <- fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id")); cp <- merge(cp, S[, c("record_id", SC), with = FALSE], by = "record_id"); setnames(cp, SC, "z"); cp <- merge(cp, MOD, by = "record_id", all.x = TRUE)
L("==== (1) Model B relapse hazard (corrected dates, v2): ", uniqueN(cp$record_id), " patients, ", sum(cp$event), " relapses; base covariates onset<18 + PC1-2 + surgery (time-varying)")
coxfit <- function(d, extra = "", int = NULL) { f <- paste("Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv", extra, if (!is.null(int)) paste0("+ ", int, " + z:", int) else "", "+ cluster(record_id)"); coxph(as.formula(f), data = d) }
strat <- function(lab, d, extra = "") { m <- coxfit(d, extra); r <- rw(m, "z"); L(fmtr(lab, r["b"], r["se"], r["p"], uniqueN(d$record_id), m$nevent)); add(outcome = "Model B relapse HR", modifier = lab, b = r["b"], se = r["se"], p = r["p"], n = uniqueN(d$record_id), events = m$nevent) }
inter <- function(lab, d, mod, extra = "") { d <- d[!is.na(get(mod))]; m <- coxfit(d, extra, mod); r <- rw(m, paste0("z:", mod)); L(sprintf("   %-58s ratio of HRs %.2f (%.2f-%.2f), interaction p %.4f", paste0("interaction: ", lab), exp(r["b"]), exp(r["b"] - 1.96 * r["se"]), exp(r["b"] + 1.96 * r["se"]), r["p"]))
  add(outcome = "Model B relapse HR", modifier = paste0("INTERACTION ", lab), b = r["b"], se = r["se"], p = r["p"], n = uniqueN(d$record_id), events = m$nevent) }
L("\n-- drug resistance"); strat("all patients (+ DR)", cp, "+ dr"); strat("drug-resistant", cp[dr == 1]); strat("not drug-resistant", cp[dr == 0]); inter("score x DR", cp, "dr")
for (alt in c("neutrophil_count.prscs", "neutrophil_count.lassosum")) { d <- merge(cp[, !"z"], S[, c("record_id", alt), with = FALSE], by = "record_id"); setnames(d, alt, "z"); L("   method check ", alt, ":"); strat(paste0("  DR (", sub("neutrophil_count.", "", alt), ")"), d[dr == 1]); strat(paste0("  non-DR (", sub("neutrophil_count.", "", alt), ")"), d[dr == 0]) }
for (pop in c("DR", "all")) { d0 <- if (pop == "DR") cp[dr == 1] else cp; ex <- if (pop == "all") "+ dr" else ""; L("\n-- within ", if (pop == "DR") "drug-resistant patients" else "all patients (+ DR)")
  strat(paste0(pop, ": lesional (HS or other lesion)"), d0[lesional == 1], ex); strat(paste0(pop, ": non-lesional (normal or nonspecific MRI)"), d0[lesional == 0], ex); inter(paste0(pop, ": score x lesional"), d0, "lesional", ex)
  strat(paste0(pop, ": non-lesional, normal MRI only"), d0[lesional_strict == 0], ex); inter(paste0(pop, ": score x lesional (normal MRI as reference)"), d0, "lesional_strict", ex)
  strat(paste0(pop, ": ever resected"), d0[resected == 1], ex); strat(paste0(pop, ": never resected"), d0[resected == 0], ex); inter(paste0(pop, ": score x ever resected"), d0, "resected", ex)
  strat(paste0(pop, ": person-time after surgery"), d0[surg_tv == 1], ex); strat(paste0(pop, ": person-time without/before surgery"), d0[surg_tv == 0], ex); inter(paste0(pop, ": score x post-surgery (time-varying)"), d0, "surg_tv", ex)
  strat(paste0(pop, ": female"), d0[female == 1], ex); strat(paste0(pop, ": male"), d0[female == 0], ex); inter(paste0(pop, ": score x female"), d0, "female", ex)
  strat(paste0(pop, ": onset < 18"), d0[onset_young == 1], ex); strat(paste0(pop, ": onset >= 18"), d0[onset_young == 0], ex); inter(paste0(pop, ": score x onset<18"), d0, "onset_young", ex) }
# ================================================================ (2) Model A plain CTMC, stationary odds of ongoing
pa <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2 & record_id %in% S$record_id]; pa$dr <- as.integer(pa$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pa[[v]] <- (pa[[v]] - mean(pa[[v]], na.rm = TRUE)) / sd(pa[[v]], na.rm = TRUE)
pa$surg_year <- pa$surgery_year_extractor; pa$res_flag <- as.integer(pa$resection_ref == 1); pa$res_flag[is.na(pa$res_flag)] <- 0; pa$onset_young <- as.integer(pa$age_onset_binned == "0-18"); pa$onset_young[is.na(pa$onset_young)] <- 0
pa <- merge(merge(pa, S[, c("record_id", SC), with = FALSE], by = "record_id"), MOD, by = "record_id", all.x = TRUE); setnames(pa, SC, "z")
panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
ob0 <- merge(panel[record_id %in% pa$record_id], pa[, .(record_id, z, dr, PC1, PC2, surg_year, res_flag, lesional, lesional_strict, resected, female, onset_young)], by = "record_id")[order(record_id, t_years)]
ob0$year <- as.numeric(substr(ob0$note_date, 1, 4)) + (as.numeric(substr(ob0$note_date, 6, 7)) - 0.5) / 12; ob0$surg_tv <- ifelse(!is.na(ob0$surg_year), as.integer(ob0$year >= ob0$surg_year + 0.5), ob0$res_flag); ob0$y <- ifelse(ob0$state == "S", 1L, ifelse(ob0$state == "O", 2L, 0L)); ob0 <- ob0[!duplicated(ob0[, .(record_id, t_years)])]
ctmc_ll <- function(a_SO, a_OS, b, D) { k <- ncol(D$X); qso <- exp(a_SO + drop(D$X %*% b[1:k])); qos <- exp(a_OS + drop(D$X %*% b[(k + 1):(2 * k)])); s <- qso + qos; E <- exp(-s * D$dt); piO <- qso / s
  p12 <- piO * (1 - E); p11 <- 1 - p12; p21 <- (1 - piO) * (1 - E); p22 <- 1 - p21; a1 <- numeric(D$n); a2 <- numeric(D$n); lw <- numeric(D$n); f <- D$idx == 1; y1 <- D$y[f]; a1[D$pid[f]] <- as.numeric(y1 != 2); a2[D$pid[f]] <- as.numeric(y1 != 1)
  for (j in 2:D$maxidx) { r <- which(D$idx == j); if (!length(r)) break; id <- D$pid[r]; e1 <- as.numeric(D$y[r] != 2); e2 <- as.numeric(D$y[r] != 1); n1 <- (a1[id] * p11[r] + a2[id] * p21[r]) * e1; n2 <- (a1[id] * p12[r] + a2[id] * p22[r]) * e2; sc <- pmax(n1 + n2, 1e-300); a1[id] <- n1 / sc; a2[id] <- n2 / sc; lw[id] <- lw[id] + log(sc) }
  lw }
fitA <- function(ob, cols) { D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = as.data.frame(ob[, cols, with = FALSE])); k <- length(cols)
  f <- optim(c(log(0.3), log(0.3), rep(0, 2 * k)), function(p) -sum(ctmc_ll(p[1], p[2], p[3:(2 + 2 * k)], D)), method = "BFGS", hessian = TRUE, control = list(maxit = 5000, reltol = 1e-10)); list(par = f$par, V = tryCatch(solve(f$hessian), error = function(e) NULL), k = k, cols = cols, n = length(unique(ob$record_id))) }
stat_of <- function(f, term) { j <- which(f$cols == term); i1 <- 2 + j; i2 <- 2 + f$k + j; b <- f$par[i1] - f$par[i2]; se <- sqrt(f$V[i1, i1] + f$V[i2, i2] - 2 * f$V[i1, i2]); c(b = b, se = se, p = 2 * pnorm(-abs(b / se))) }
L("\n==== (2) Model A plain CTMC (visit states): stationary odds of ongoing per SD; covariates PC1-2 + surgery (time-varying) [+ DR when pooled]")
stratA <- function(lab, ob, extra = character(0)) { ob <- ob[!is.na(z)]; f <- fitA(ob, c("z", "PC1", "PC2", "surg_tv", extra)); r <- stat_of(f, "z"); L(fmtr(lab, r["b"], r["se"], r["p"], f$n, NA, "odds")); add(outcome = "Model A stationary odds", modifier = lab, b = r["b"], se = r["se"], p = r["p"], n = f$n, events = NA) }
interA <- function(lab, ob, mod, extra = character(0)) { ob <- ob[!is.na(get(mod))]; ob$zx <- ob$z * ob[[mod]]; f <- fitA(ob, unique(c("z", "PC1", "PC2", "surg_tv", extra, mod, "zx"))); r <- stat_of(f, "zx")
  L(sprintf("   %-58s ratio of odds %.2f (%.2f-%.2f), interaction p %.4f", paste0("interaction: ", lab), exp(r["b"]), exp(r["b"] - 1.96 * r["se"]), exp(r["b"] + 1.96 * r["se"]), r["p"])); add(outcome = "Model A stationary odds", modifier = paste0("INTERACTION ", lab), b = r["b"], se = r["se"], p = r["p"], n = f$n, events = NA) }
L("\n-- drug resistance"); stratA("all patients (+ DR)", ob0, "dr"); stratA("drug-resistant", ob0[dr == 1]); stratA("not drug-resistant", ob0[dr == 0]); interA("score x DR", ob0, "dr")
obD <- ob0[dr == 1]; L("\n-- within drug-resistant patients")
stratA("DR: lesional", obD[lesional == 1]); stratA("DR: non-lesional", obD[lesional == 0]); interA("DR: score x lesional", obD, "lesional")
stratA("DR: ever resected", obD[resected == 1]); stratA("DR: never resected", obD[resected == 0]); interA("DR: score x ever resected", obD, "resected")
stratA("DR: female", obD[female == 1]); stratA("DR: male", obD[female == 0]); interA("DR: score x female", obD, "female")
L("\n-- within all patients (+ DR)"); interA("all: score x lesional", ob0, "lesional", "dr"); interA("all: score x ever resected", ob0, "resected", "dr")
# ================================================================ (3) fraction of follow-up ongoing (posterior occupancy)
D <- hmm2_prepare(ob0, ob0$record_id, ob0$t_years, ob0$y, X = as.data.frame(ob0[, .(dr, PC1, PC2, surg_tv)])); fo <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(fo$est, D, fo$emax, c(0, 0))
occ <- merge(data.table(record_id = unique(ob0$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pa[, .(record_id, z, dr, PC1, PC2, lesional, resected, female, onset_young)], by = "record_id")
L("\n==== (3) fraction of follow-up ongoing (posterior occupancy; quasi-binomial, follow-up weighted; PC1-2 [+ DR]): ", nrow(occ), " patients")
qb <- function(lab, d, f) { m <- glm(as.formula(f), data = d, family = quasibinomial(), weights = fu); co <- summary(m)$coefficients; v <- if (grepl("^INTERACTION", lab)) grep("^z:", rownames(co), value = TRUE) else "z"; r <- co[v, ]
  L(if (grepl("^INTERACTION", lab)) sprintf("   %-58s ratio of odds %.2f (%.2f-%.2f), interaction p %.4f", sub("INTERACTION ", "interaction: ", lab), exp(r[1]), exp(r[1] - 1.96 * r[2]), exp(r[1] + 1.96 * r[2]), r[4]) else fmtr(lab, r[1], r[2], r[4], nrow(d), NA, "OR"))
  add(outcome = "fraction of follow-up ongoing", modifier = lab, b = r[1], se = r[2], p = r[4], n = nrow(d), events = NA) }
qb("drug-resistant", occ[dr == 1], "frac_O ~ z + PC1 + PC2"); qb("not drug-resistant", occ[dr == 0], "frac_O ~ z + PC1 + PC2"); qb("INTERACTION score x DR", occ, "frac_O ~ z * dr + PC1 + PC2")
for (mod in c("lesional", "resected", "female", "onset_young")) { d <- occ[dr == 1 & !is.na(get(mod))]; qb(paste0("DR: ", mod, " = 1"), d[get(mod) == 1], "frac_O ~ z + PC1 + PC2"); qb(paste0("DR: ", mod, " = 0"), d[get(mod) == 0], "frac_O ~ z + PC1 + PC2"); qb(paste0("INTERACTION DR: score x ", mod), d, paste0("frac_O ~ z * ", mod, " + PC1 + PC2")) }
# ================================================================ cross-sectional context: is the score associated with the modifiers themselves?
L("\n==== is the score associated with the modifiers themselves? (EUR scored patients in the trajectory set; mean score difference, SD units)")
for (mod in c("dr", "lesional", "resected", "female", "onset_young")) { d <- pa[!is.na(get(mod))]; t <- t.test(d$z[d[[mod]] == 1], d$z[d[[mod]] == 0]); L(sprintf("   %-12s %3d vs %3d patients: difference %+.2f SD, p %.3f", mod, sum(d[[mod]] == 1), sum(d[[mod]] == 0), diff(rev(t$estimate)), t$p.value)) }
R <- rbindlist(res); R[, `:=`(est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))]; fwrite(R, file.path(OUT, "24_effect_modification.csv")); close(log)
