# Recurrent-event emulation and plasmode trial simulation.
suppressPackageStartupMessages({library(data.table); library(survival)})
G <- "/path/to/project/genetic_data"; TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"; set.seed(109)
S <- fread(file = file.path(G, "derived/immune_prs/scores_matrix.csv"), colClasses = list(character = "record_id")); rid <- S$record_id
SC <- c("LDpred2-auto" = "neutrophil_count.ldpred2_auto", "PRS-CS" = "neutrophil_count.prscs", "lassosum" = "neutrophil_count.lassosum")
pat <- fread(file.path(TR, "patient.csv"), colClasses = list(character = "record_id")); panel <- fread(file.path(TR, "panel_long_lsd_v2.csv"), colClasses = list(character = c("record_id", "note_date", "lsd_date")))
pat <- pat[parse_fail == 0 & !is.na(prs_z) & ilae3_overlap == 0 & n_usable >= 2 & record_id %in% rid]; pat$dr <- as.integer(pat$severity4 %in% 3:4); for (v in c("PC1", "PC2")) pat[[v]] <- (pat[[v]] - mean(pat[[v]], na.rm = TRUE)) / sd(pat[[v]], na.rm = TRUE)
pat$surg_year <- pat$surgery_year_extractor; pat$res_flag <- as.integer(pat$resection_ref == 1); pat$res_flag[is.na(pat$res_flag)] <- 0; pat$onset_young <- as.integer(pat$age_onset_binned == "0-18")
ob <- merge(panel[record_id %in% pat$record_id], pat[, .(record_id, dr, PC1, PC2, surg_year, res_flag, onset_young)], by = "record_id")[order(record_id, t_years)]; ob <- ob[!duplicated(ob[, .(record_id, t_years)])]
ob$year <- as.numeric(substr(ob$note_date, 1, 4)) + (as.numeric(substr(ob$note_date, 6, 7)) - 0.5) / 12; ob$surg <- ifelse(!is.na(ob$surg_year), as.integer(ob$year >= ob$surg_year + 0.5), ob$res_flag); ob$d <- as.Date(substr(ob$note_date, 1, 10))
pd <- function(x) { x <- ifelse(is.na(x), "", x); as.Date(ifelse(nchar(x) >= 10, substr(x, 1, 10), ifelse(nchar(x) == 7, paste0(x, "-15"), ifelse(nchar(x) == 4, paste0(x, "-07-01"), NA)))) }; ob$lsd <- pd(ob$lsd_date)
sz <- fread(file.path(TR, "modelB_seizures_v2.csv"), colClasses = list(character = "record_id")); sz$sd <- as.Date(substr(as.character(sz$date), 1, 10))
ob[, last_d := max(d), by = record_id]
prev_state <- function(st) { out <- character(length(st)); last <- "none"; for (j in seq_along(st)) { out[j] <- last; if (st[j] %in% c("S", "O")) last <- st[j] }; out }
ob <- ob[order(record_id, d)]; ob[, prev := prev_state(state), by = record_id]
suppressPackageStartupMessages(library(MASS))
fq <- fread(file.path(TR, "noteday_frequency_107.csv"), colClasses = list(character = c("record_id", "note_date"))); fq$d <- as.Date(substr(fq$note_date, 1, 10)); ob <- merge(ob, fq[, .(record_id, d, freq_cat)], by = c("record_id", "d"), all.x = TRUE)[order(record_id, d)]; ob[is.na(freq_cat), freq_cat := "not_stated"]
one <- function(r, H) { id <- r$record_id; d0 <- r$d; end <- min(r$last_d, d0 + H); s <- sz[record_id == id & sd > d0 & sd <= end]$sd
  pr <- c(sz[record_id == id & sd <= d0]$sd, ob[record_id == id & d <= d0 & !is.na(lsd) & lsd <= d0]$lsd); sf <- if (length(pr)) as.numeric(d0 - max(pr)) / 365.25 else NA_real_
  data.table(n = length(s), fu = as.numeric(end - d0) / 365.25, nnotes = nrow(ob[record_id == id & d > d0 & d <= end]), sf_years = sf) }
build <- function(st, H) { cand <- ob[state == st & d < last_d]; cand <- cand[!duplicated(record_id)]
  E <- cbind(cand[, .(record_id, d, dr, PC1, PC2, onset_young, surg, prev, freq_cat)], rbindlist(lapply(seq_len(nrow(cand)), function(k) one(cand[k], H))))
  E <- merge(E, S[, c("record_id", SC), with = FALSE], by = "record_id")[!is.na(onset_young)]
  E$sfdur <- factor(ifelse(is.na(E$sf_years), "unknown", ifelse(E$sf_years < 1, "lt12mo", "ge12mo")), levels = c("lt12mo", "ge12mo", "unknown")); E$prev <- factor(E$prev, levels = c("O", "S", "none")); E$freq_cat <- factor(E$freq_cat, levels = c("lt_monthly", "monthly_plus", "not_stated")); E }
log <- file(file.path(OUT, "109b_log.txt"), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }; res <- list()
rhs <- function(set, all, d, st, extra = NULL) { v <- c("onset_young", "PC1", "PC2", "surg", if (all) "dr"); if (set == "trial") v <- c(v, if (st == "S") "sfdur" else "freq_cat", "prev"); v <- c(v, extra); v <- v[sapply(v, function(x) uniqueN(as.character(d[[x]])) > 1)]; paste(v, collapse = " + ") }
nb <- function(d, k, set, all, st, extra = NULL) { m <- tryCatch(suppressWarnings(glm.nb(as.formula(paste0("n ~ ", k, " + ", rhs(set, all, d, st, extra), " + offset(log(fu))")), data = d)), error = function(e) NULL); if (is.null(m)) return(NULL); co <- summary(m)$coefficients[k, ]; c(b = unname(co[1]), se = unname(co[2]), p = unname(co[4]), theta = m$theta) }
agfit <- function(d0, k, set, all, st, H) { rows <- rbindlist(lapply(seq_len(nrow(d0)), function(i) { r <- d0[i]; t <- sort(as.numeric(sz[record_id == r$record_id & sd > r$d & sd <= r$d + H & sd <= r$d + round(r$fu * 365.25)]$sd - r$d) / 365.25); cut <- c(0, t, if (!length(t) || max(t) < r$fu - 1e-9) r$fu); if (length(cut) < 2) return(NULL); data.table(i = i, start = head(cut, -1), stop = cut[-1], event = as.integer(seq_len(length(cut) - 1) <= length(t))) }))
  dd <- cbind(rows, d0[rows$i]); dd <- dd[stop > start]; m <- coxph(as.formula(paste0("Surv(start, stop, event) ~ ", k, " + ", rhs(set, all, d0, st), " + cluster(record_id)")), data = dd); co <- summary(m)$coefficients[k, ]; c(b = unname(co["coef"]), se = unname(co["robust se"]), p = unname(co["Pr(>|z|)"])) }
POPS <- list(S = list(list("drug-resistant", function(d) d[dr == 1], FALSE), list("all patients + DR", function(d) d, TRUE), list("all, seizure-free < 12 mo at index", function(d) d[sfdur == "lt12mo"], TRUE), list("all, seizure-free >= 12 mo at index", function(d) d[sfdur == "ge12mo"], TRUE)),
             O = list(list("drug-resistant", function(d) d[dr == 1], FALSE), list("all patients + DR", function(d) d, TRUE)))
run <- function(st, H, label, full = TRUE) { E <- build(st, H); L("\n== ", label); L(sprintf("   patients %d; documented seizures in window %d; person-years %.0f; rate %.2f per person-year; patients with 0 / 1 / 2 or more events: %d / %d / %d; median note-days in window %d", nrow(E), sum(E$n), sum(E$fu), sum(E$n) / sum(E$fu), sum(E$n == 0), sum(E$n == 1), sum(E$n >= 2), as.integer(median(E$nnotes))))
  for (P in POPS[[st]]) { pop <- P[[1]]; dd <- P[[2]](E); all <- P[[3]]; if (nrow(dd) < 30 || sum(dd$n) < 10) { L(sprintf("   %-36s too few; not fitted", pop)); next }
    for (set in c("standard", "trial")) for (mth in names(SC)) { k <- SC[mth]; if (!full && (mth != "LDpred2-auto" || set != "trial")) next
      out <- function(r, what) { if (is.null(r)) { L(sprintf("   %-36s %-8s %-12s %-34s not estimable", pop, set, mth, what)); return() }
        L(sprintf("   %-36s %-8s %-12s %-34s RR %.2f (%.2f-%.2f) p %.3f | patients %d, events %d", pop, set, mth, what, exp(r["b"]), exp(r["b"] - 1.96 * r["se"]), exp(r["b"] + 1.96 * r["se"]), r["p"], nrow(dd), sum(dd$n)))
        res[[length(res) + 1]] <<- data.table(analysis = label, population = pop, baseline = set, method = mth, model = what, est = exp(r["b"]), lo = exp(r["b"] - 1.96 * r["se"]), hi = exp(r["b"] + 1.96 * r["se"]), p = r["p"], patients = nrow(dd), events = sum(dd$n)) }
      out(nb(dd, k, set, all, st), "negative binomial")
      if (mth == "LDpred2-auto") { out(nb(dd, k, set, all, st, "nnotes"), "neg. binomial + note-days in window"); if (full) out(tryCatch(agfit(dd, k, set, all, st, H), error = function(e) NULL), "Andersen-Gill, cluster-robust") } } }
  invisible(E) }
ES <- run("S", 730, "seizure-free index, 24-month window (primary)"); run("S", 1095, "seizure-free index, 36-month window", full = FALSE)
EO <- run("O", 730, "ongoing-seizure index, 24-month window (symmetry)"); k <- SC[1]
L("\n== descriptive, seizure-free index, 24 months, all patients: by half of the score"); z <- ES[[k]]; for (g in c("top half", "bottom half")) { x <- if (g == "top half") ES[z >= median(z)] else ES[z < median(z)]; L(sprintf("   %-12s patients %d, events %d, rate %.2f per person-year, median note-days in window %d, mean note-days %.1f", g, nrow(x), sum(x$n), sum(x$n) / sum(x$fu), as.integer(median(x$nnotes)), mean(x$nnotes))) }
L(sprintf("   correlation of the score with note-days in window (Spearman): %.2f; of events with note-days: %.2f", cor(z, ES$nnotes, method = "spearman"), cor(ES$n, ES$nnotes, method = "spearman")))
## plasmode simulation
L("\n== plasmode simulation: trials of 400 resampled from the seizure-free-index cohort (all patients, 24 months); treatment thins events (rate ratio 0.7 or 1.0); negative binomial, trial baseline set; 2000 trials per design")
sim1 <- function(pool, adj, rr, N = 400) { d <- pool[sample(nrow(pool), N, replace = TRUE)]; d$arm <- rbinom(N, 1, .5); d$n <- ifelse(d$arm == 1, rbinom(N, d$n, rr), d$n)
  f <- paste0("n ~ arm + ", rhs("trial", TRUE, d, "S"), if (adj) paste0(" + ", k), " + offset(log(fu))"); m <- tryCatch(suppressWarnings(glm.nb(as.formula(f), data = d)), error = function(e) NULL); if (is.null(m)) return(c(NA, NA)); co <- summary(m)$coefficients["arm", ]; c(co[1], co[4]) }
DES <- list(list("1 baseline covariates only, all patients", ES, FALSE, 1), list("2 plus the score, all patients", ES, TRUE, 1), list("3 enrol top half of the score", ES[z >= median(z)], FALSE, 2), list("4 enrol top fifth of the score", ES[z >= quantile(z, .8)], FALSE, 5)); ref <- NULL
for (D in DES) { a <- replicate(2000, sim1(D[[2]], D[[3]], 0.7)); n0 <- replicate(2000, sim1(D[[2]], D[[3]], 1)); v <- var(a[1, ], na.rm = TRUE); if (is.null(ref)) ref <- v
  L(sprintf("   %-42s pool %3d patients, rate %.2f/y | power %.2f | type I error %.3f | mean log RR %.3f | variance %.4f | randomised-n ratio vs design 1 %.2f | screened per enrolled %d | failed fits %d", D[[1]], nrow(D[[2]]), sum(D[[2]]$n) / sum(D[[2]]$fu), mean(a[2, ] < .05, na.rm = TRUE), mean(n0[2, ] < .05, na.rm = TRUE), mean(a[1, ], na.rm = TRUE), v, v / ref, D[[4]], sum(is.na(a[1, ]))))
  res[[length(res) + 1]] <- data.table(analysis = "plasmode simulation", population = D[[1]], baseline = "trial", method = "LDpred2-auto", model = "randomised-n ratio vs design 1", est = v / ref, lo = NA, hi = NA, p = NA, patients = nrow(D[[2]]), events = sum(D[[2]]$n)) }
fwrite(rbindlist(res, fill = TRUE), file.path(OUT, "109b_results.csv")); close(log)
