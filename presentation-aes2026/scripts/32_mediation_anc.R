# Exploratory mediation analysis.
suppressPackageStartupMessages({library(data.table); library(survival)}); source("/path/to/project/analyses/corrected_prs/313_hmm2_lib.R"); set.seed(20261124)
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"; NB <- 2000
log <- file(file.path(OUT, "32_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S <- fread(file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); S <- S[, .(record_id, z = as.numeric(scale(neutrophil_count.ldpred2_auto)))]
V <- fread(file.path(DER, "note_cbc_values.csv"), colClasses = list(character = "record_id"))[ed == 0 & is.finite(anc) & anc > 0][order(record_id, note_year)]
Mmed <- V[, .(m = median(log(anc)), age = median(age, na.rm = TRUE), female = as.integer(sex[1] == "F"), n_anc = .N), by = record_id]
Mfst <- V[, .(m = log(anc[1]), age = age[1], female = as.integer(sex[1] == "F"), y0 = note_year[1] + 1), by = record_id]
asm <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict")))[, .(myelo = as.integer(any(grepl("carbamazepine|oxcarbazepine|phenytoin|valproate", asm_set_strict)))), by = record_id]
## ---- Model B rows with reconstructed calendar time (spell end = relapse date, or last note for the censored spell) ------------------
cp <- fread(file.path(TR, "modelB_counting_process_v2.csv"), colClasses = list(character = "record_id")); cp[, ord := seq_len(.N), by = record_id]
sz <- fread(file.path(TR, "modelB_seizures_v2.csv"), colClasses = list(character = "record_id")); sz[, d := as.numeric(as.Date(date))]; pl <- fread(file.path(TR, "panel_long_lsd_v2.csv"), colClasses = list(character = "record_id"))[, .(last = max(as.numeric(as.Date(note_date)))), by = record_id]
cp[, spell := cumsum(c(1L, as.integer(start[-1] < stop[-.N] - 1e-9 | event[-.N] == 1))), by = record_id]
ev <- cp[event == 1, .(record_id, spell)]; ev[, k := seq_len(.N), by = record_id]; ev[, nev := .N, by = record_id]
szo <- sz[order(record_id, d)]; szo[, j := seq_len(.N), by = record_id]; szo[, ns := .N, by = record_id]
ev <- merge(ev, szo[, .(record_id, j, ns, d)], by = "record_id", allow.cartesian = TRUE)[j == ns - nev + k, .(record_id, spell, dend = d)]
L("calendar reconstruction: patients with fewer dated seizures than relapse events: ", cp[event == 1, .N, by = record_id][merge(szo[, .(ns = .N), by = record_id], cp[event == 1, .(nev = .N), by = record_id], by = "record_id")[ns < nev], on = "record_id", nomatch = 0][, .N])
se <- cp[, .(smax = max(stop)), by = .(record_id, spell)]; se <- merge(merge(se, ev, by = c("record_id", "spell"), all.x = TRUE), pl, by = "record_id", all.x = TRUE); se[is.na(dend), dend := last]
cp <- merge(cp, se[, .(record_id, spell, smax, dend)], by = c("record_id", "spell")); cp[, `:=`(cal0 = 1970 + (dend - (smax - start) * 365.25) / 365.25, cal1 = 1970 + (dend - (smax - stop) * 365.25) / 365.25)]
## ---- occupancy (as 09, outcome 3) ---------------------------------------------------------------------------------------------------
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long.csv"), colClasses = list(character = "record_id"))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE); pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag)], by = "record_id")[order(record_id, t_years)]; ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12; ob$surg_tv <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$y <- ifelse(ob$state == "S", 1L, ifelse(ob$state == "O", 2L, 0L)); ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
D <- hmm2_prepare(ob, ob$record_id, ob$t_years, ob$y, X = ob[, .(dr, PC1, PC2, surg_tv)]); f <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(f$est, D, f$emax, c(0, 0))
occ <- merge(data.table(record_id = unique(ob$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pat[, .(record_id, dr, PC1, PC2)], by = "record_id")
## ---- estimators ---------------------------------------------------------------------------------------------------------------------
est_cox <- function(d, CY, CM) { p <- unique(d, by = "record_id"); a <- coef(lm(as.formula(paste("m ~ z +", CM)), data = p))["z"]
  c0 <- coef(coxph(as.formula(paste("Surv(start, stop, event) ~ z +", CY)), data = d))["z"]; m1 <- coef(coxph(as.formula(paste("Surv(start, stop, event) ~ z + m +", CY)), data = d))
  mo <- coef(coxph(as.formula(paste("Surv(start, stop, event) ~ m +", CY)), data = d))["m"]; c(a = a, c = c0, cp = m1["z"], b = m1["m"], m_only = mo) }
est_occ <- function(d, CY, CM) { a <- coef(lm(as.formula(paste("m ~ z +", CM)), data = d))["z"]; g <- function(r) coef(suppressWarnings(glm(as.formula(paste("frac_O ~", r, "+", CY)), data = d, family = quasibinomial(), weights = fu)))
  m1 <- g("z + m"); c(a = a, c = g("z")["z"], cp = m1["z"], b = m1["m"], m_only = g("m")["m"]) }
derive <- function(e) { names(e) <- c("a", "c", "cp", "b", "m_only"); c(e, ind = unname(e["a"] * e["b"]), pm = unname(e["a"] * e["b"] / (e["a"] * e["b"] + e["cp"]))) }
boot <- function(d, fn, CY, CM) { ids <- unique(d$record_id); sp <- split(seq_len(nrow(d)), d$record_id); pt <- derive(fn(d, CY, CM))
  B <- t(replicate(NB, { s <- sample(ids, replace = TRUE); x <- d[unlist(sp[s])]; x$record_id <- rep(seq_along(s), lengths(sp[s])); tryCatch(derive(fn(x, CY, CM)), error = function(e) rep(NA_real_, 7)) }))
  list(pt = pt, lo = apply(B, 2, quantile, .025, na.rm = TRUE), hi = apply(B, 2, quantile, .975, na.rm = TRUE), p_ind = 2 * min(mean(B[, 6] <= 0, na.rm = TRUE), mean(B[, 6] >= 0, na.rm = TRUE)), nfail = sum(is.na(B[, 1]))) }
res <- list(); run <- function(lab, pop, outc, d, fn, CY, CM, nev = NA) { d <- copy(d); p <- unique(d, by = "record_id"); d[, m := (m - mean(p$m)) / sd(p$m)]; r <- boot(d, fn, CY, CM); ex <- outc != "a"
  f <- function(k, e = TRUE) if (e) sprintf("%.2f (%.2f-%.2f)", exp(r$pt[k]), exp(r$lo[k]), exp(r$hi[k])) else sprintf("%.3f (%.3f to %.3f)", r$pt[k], r$lo[k], r$hi[k])
  L(sprintf("\n-- %s | %s | %s: patients %d%s; SD of log ANC %.2f", lab, pop, outc, nrow(p), if (!is.na(nev)) paste0(", relapses ", nev) else "", sd(p$m)))
  L("   a   PRS -> log ANC, SD per SD of PRS            ", f("a", FALSE)); L("   c   total effect of PRS (no mediator)            ", f("c")); L("   c'  direct effect of PRS (adjusted for ANC)      ", f("cp"))
  L("   b   ANC per SD of log ANC (adjusted for PRS)     ", f("b")); L("       ANC per SD of log ANC (PRS not in model)     ", f("m_only")); L("   a*b indirect effect via ANC                      ", f("ind"), sprintf("  bootstrap P %.3f", r$p_ind))
  L("   proportion mediated a*b/(a*b+c')                 ", f("pm", FALSE), if (r$nfail) paste0("  [", r$nfail, " failed resamples]") else "")
  res[[length(res) + 1]] <<- data.table(mediator = lab, population = pop, outcome = outc, n = nrow(p), relapses = nev, term = names(r$pt), est = r$pt, lo = r$lo, hi = r$hi, p_indirect = r$p_ind) }
CYc <- "onset_young + PC1 + PC2 + surg_tv + female + age + cluster(record_id)"; CM <- "onset_young + PC1 + PC2 + female + age"
L("32 mediation (exploratory): neutrophil-count PRS -> measured ANC -> seizure outcomes. HR / OR scale for c, c', b, a*b; percentile bootstrap 95% CI, B = ", NB)
for (pop in c("DR", "all")) { base <- if (pop == "DR") cp[dr == 1] else cp; xd <- if (pop == "all") " + dr" else ""
  d <- merge(merge(base, S, by = "record_id"), Mmed, by = "record_id"); d <- merge(d, asm, by = "record_id", all.x = TRUE); d[is.na(myelo), myelo := 0L]; d <- d[!is.na(age)]
  run("median outpatient ANC", pop, "relapse hazard (HR)", d, est_cox, paste0(CYc, xd), paste0(CM, xd), sum(d$event))
  run("median outpatient ANC, + ASM exposure", pop, "relapse hazard (HR)", d, est_cox, paste0(CYc, xd, " + myelo"), paste0(CM, xd, " + myelo"), sum(d$event))
  d <- merge(merge(base, S, by = "record_id"), Mfst, by = "record_id")[!is.na(age) & cal1 > y0]; d[cal0 < y0, start := start + (y0 - cal0)]; d <- d[stop > start + 1e-6]
  run("earliest ANC, later follow-up only", pop, "relapse hazard (HR)", d, est_cox, paste0(CYc, xd), paste0(CM, xd), sum(d$event))
  o <- merge(merge(if (pop == "DR") occ[dr == 1] else occ, S, by = "record_id"), Mmed, by = "record_id")[!is.na(age)]
  run("median outpatient ANC", pop, "time with ongoing seizures (OR)", o, est_occ, paste0("PC1 + PC2 + female + age", xd), paste0("PC1 + PC2 + female + age", xd)) }
R <- rbindlist(res); fwrite(R, file.path(OUT, "32_mediation.csv")); close(log)
