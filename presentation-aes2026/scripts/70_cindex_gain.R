# C index of the clinical model with and without the neutrophil-count PRS, relapse and time with ongoing seizures.
a <- commandArgs(trailingOnly = TRUE); NB <- if (length(a)) as.integer(a[1]) else 500L; NREP <- 20L; K <- 10L
txt <- readLines("/path/to/project/analyses/immune_prs/39c_modelA_identification_prs_by_process.R"); i <- grep("^# =+ \\(1\\) diagnostics", txt)[1]; eval(parse(text = sub("39c_log.txt", "70_log.txt", txt[1:(i - 1)], fixed = TRUE))); set.seed(70)
SM <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); X <- SM[, .(record_id, nz = neutrophil_count.ldpred2_auto)]
D <- hmm2_prepare(ob0, ob0$record_id, ob0$t_years, ob0$y, X = as.data.frame(ob0[, .(dr, PC1, PC2, surg_tv)])); fo <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(fo$est, D, fo$emax, c(0, 0)); occ0 <- merge(data.table(record_id = unique(ob0$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pa[, .(record_id, dr, PC1, PC2)], by = "record_id")
cpz <- merge(cp[, setdiff(names(cp), "z"), with = FALSE], X, by = "record_id")
CELL <- list("relapse hazard, drug-resistant" = list(d = cpz[dr == 1], clin = c("onset_young", "PC1", "PC2", "surg_tv"), type = "cox"), "relapse hazard, all patients" = list(d = cpz, clin = c("dr", "onset_young", "PC1", "PC2", "surg_tv"), type = "cox"),
             "time with ongoing seizures, drug-resistant" = list(d = merge(occ0[dr == 1], X, by = "record_id"), clin = c("PC1", "PC2"), type = "occ"), "time with ongoing seizures, all patients" = list(d = merge(occ0, X, by = "record_id"), clin = c("dr", "PC1", "PC2"), type = "occ"))
cidx <- function(d, lp, type) if (type == "cox") concordance(Surv(start, stop, event) ~ lp, data = cbind(d, lp = lp), reverse = TRUE)$concordance else concordance(frac_O ~ lp, data = cbind(d, lp = lp), weights = d$fu)$concordance
oofC <- function(d, clin, type, fold) { pA <- pB <- rep(NA_real_, nrow(d))
  for (k in seq_len(K)) { te <- fold[d$orig] == k; if (!any(te)) next; tr <- d[!te]
    for (mn in c("A", "B")) { f <- if (mn == "A") clin else c(clin, "nz")
      p <- if (type == "cox") { m <- coxph(as.formula(paste("Surv(start, stop, event) ~", paste(f, collapse = " + "))), data = tr); b <- coef(m); b[is.na(b)] <- 0; as.numeric(as.matrix(d[te, ..f]) %*% b) } else { m <- suppressWarnings(glm(as.formula(paste("frac_O ~", paste(f, collapse = " + "))), data = tr, family = quasibinomial(), weights = fu)); predict(m, newdata = d[te], type = "link") }
      if (mn == "A") pA[te] <- p else pB[te] <- p } }
  cA <- cidx(d, pA, type); cB <- cidx(d, pB, type); c(A = cA, B = cB, P = cidx(d, d$nz, type), gain = cB - cA) }
RES <- list()
for (cn in names(CELL)) { ce <- CELL[[cn]]; d <- copy(ce$d); d[, orig := record_id]; ids <- unique(d$orig)
  R <- t(sapply(seq_len(NREP), function(r) oofC(d, ce$clin, ce$type, setNames(sample(rep(seq_len(K), length.out = length(ids))), ids)))); est <- colMeans(R)
  BS <- t(sapply(seq_len(NB), function(b) { draw <- sample(ids, replace = TRUE); db <- rbindlist(lapply(draw, function(i_) d[orig == i_])); tryCatch(oofC(db, ce$clin, ce$type, setNames(sample(rep(seq_len(K), length.out = length(ids))), ids)), error = function(e) rep(NA_real_, 4)) }))
  lo <- apply(BS, 2, quantile, .025, na.rm = TRUE); hi <- apply(BS, 2, quantile, .975, na.rm = TRUE)
  L(sprintf("\n=== %s: %d patients%s; %d repeats x %d folds; bootstrap %d (failed %d)", cn, length(ids), if (ce$type == "cox") sprintf(", %d relapses", sum(d$event)) else "", NREP, K, NB, sum(is.na(BS[, 1]))))
  for (k in c("A", "B", "P", "gain")) L(sprintf("   %-44s %s%.3f (%.3f to %.3f)", c(A = "C index, clinical covariates", B = "C index, clinical + neutrophil-count PRS", P = "C index, neutrophil-count PRS alone", gain = "gain from adding the PRS, C(B) - C(A)")[k], if (k == "gain" && est[k] > 0) "+" else "", est[k], lo[k], hi[k]))
  RES[[cn]] <- data.table(cell = cn, quantity = c("clinical", "clinical_plus_prs", "prs_alone", "gain"), est = est, lo = lo, hi = hi) }
fwrite(rbindlist(RES), file.path(OUT, "70_cindex.csv")); close(log)
