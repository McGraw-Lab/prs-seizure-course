# C index with the strict ASM count added to the clinical model, with and without the neutrophil-count PRS.
a <- commandArgs(trailingOnly = TRUE); NB <- if (length(a)) as.integer(a[1]) else 500L; NREP <- 20L; K <- 10L; suppressPackageStartupMessages(library(parallel))
t92 <- readLines("/path/to/project/analyses/immune_prs/92_asm_timevarying_both_models.R"); i <- grep("^old <- merge", t92)[1]; eval(parse(text = sub("92_log.txt", "96_log.txt", t92[1:(i - 1)], fixed = TRUE))); close(log); cpn <- copy(cp); asml0 <- copy(asml)
txt <- readLines("/path/to/project/analyses/immune_prs/39c_modelA_identification_prs_by_process.R"); i <- grep("^# =+ \\(1\\) diagnostics", txt)[1]; eval(parse(text = sub("39c_log.txt", "96_log.txt", txt[1:(i - 1)], fixed = TRUE))); set.seed(96)
SM <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); X <- SM[, .(record_id, nz = neutrophil_count.ldpred2_auto)]
D <- hmm2_prepare(ob0, ob0$record_id, ob0$t_years, ob0$y, X = as.data.frame(ob0[, .(dr, PC1, PC2, surg_tv)])); fo <- hmm2_fit(D, c("dr", "PC1", "PC2", "surg_tv"), fix_e = c(0, 0)); oc <- hmm2_occupancy(fo$est, D, fo$emax, c(0, 0)); occ0 <- merge(data.table(record_id = unique(ob0$record_id)[oc$pid], frac_O = oc$frac_O, fu = oc$fu), pa[, .(record_id, dr, PC1, PC2)], by = "record_id")
first <- asml0[, .(asm = n[1]), by = record_id]; occ <- merge(merge(occ0, X, by = "record_id"), first, by = "record_id", all.x = TRUE); nmo <- sum(is.na(occ$asm)); occ[is.na(asm), asm := median(occ$asm, na.rm = TRUE)]
cpz <- merge(cpn[!is.na(nasm), setdiff(names(cpn), "z"), with = FALSE], X, by = "record_id"); setnames(cpz, "nasm", "asm")
asmv <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict", "plan_actions")))
ob <- merge(ob0, asmv[, .(record_id, note_date, n_asm_strict, has_med_list)], by = c("record_id", "note_date"), all.x = TRUE)[order(record_id, t_years)]; ob[, asm := n_asm_strict]; ob[has_med_list != 1 | is.na(has_med_list), asm := NA]; ob[, asm := nafill(asm, "locf"), by = record_id]; ob[, asm := nafill(asm, "nocb"), by = record_id]; ob[is.na(asm), asm := median(ob$asm, na.rm = TRUE)]
dv <- ob[y > 0][order(record_id, t_years)]; dv[, `:=`(to = shift(y, type = "lead"), gap = shift(t_years, type = "lead") - t_years), by = record_id]; pr <- merge(dv[!is.na(to) & gap > 0], X, by = "record_id"); pr[, lgap := log(gap)]
rel <- pr[y == 1]; rel[, Y := as.integer(to == 2)]; rem <- pr[y == 2]; rem[, Y := as.integer(to == 1)]
L("==== 96: C index with the ASM count added. Patients without a medication list in the occupancy set (median count used): ", ifelse(nmo > 0 & nmo < 5, "<5", nmo))
CELL <- list("relapse hazard (Cox), drug-resistant" = list(d = cpz[dr == 1], clin = c("onset_young", "PC1", "PC2", "surg_tv"), type = "cox"), "relapse hazard (Cox), all patients" = list(d = cpz, clin = c("dr", "onset_young", "PC1", "PC2", "surg_tv"), type = "cox"),
             "time with ongoing seizures, drug-resistant" = list(d = occ[dr == 1], clin = c("PC1", "PC2"), type = "occ"), "time with ongoing seizures, all patients" = list(d = occ, clin = c("dr", "PC1", "PC2"), type = "occ"),
             "next-visit relapse, drug-resistant" = list(d = rel[dr == 1], clin = c("PC1", "PC2", "surg_tv"), type = "tr"), "next-visit relapse, all patients" = list(d = rel, clin = c("dr", "PC1", "PC2", "surg_tv"), type = "tr"),
             "next-visit remission, drug-resistant" = list(d = rem[dr == 1], clin = c("PC1", "PC2", "surg_tv"), type = "tr"), "next-visit remission, all patients" = list(d = rem, clin = c("dr", "PC1", "PC2", "surg_tv"), type = "tr"))
cidx <- function(d, lp, type) if (type == "cox") concordance(Surv(start, stop, event) ~ lp, data = cbind(d, lp = lp), reverse = TRUE)$concordance else if (type == "occ") concordance(frac_O ~ lp, data = cbind(d, lp = lp), weights = d$fu)$concordance else concordance(Y ~ lp, data = cbind(d, lp = lp))$concordance
MOD <- list(A = character(0), AM = "asm", B = "nz", BM = c("nz", "asm"))
oofC <- function(d, clin, type, fold) { P <- matrix(NA_real_, nrow(d), 4, dimnames = list(NULL, names(MOD)))
  for (k in seq_len(K)) { te <- fold[d$orig] == k; if (!any(te)) next; tr <- d[!te]
    for (mn in names(MOD)) { f <- c(clin, MOD[[mn]])
      P[te, mn] <- if (type == "cox") { m <- coxph(as.formula(paste("Surv(start, stop, event) ~", paste(f, collapse = " + "))), data = tr); b <- coef(m); b[is.na(b)] <- 0; as.numeric(as.matrix(d[te, ..f]) %*% b) }
        else if (type == "occ") { m <- suppressWarnings(glm(as.formula(paste("frac_O ~", paste(f, collapse = " + "))), data = tr, family = quasibinomial(), weights = fu)); predict(m, newdata = d[te], type = "link") }
        else { m <- suppressWarnings(glm(as.formula(paste("Y ~", paste(f, collapse = " + "), "+ offset(lgap)")), data = tr, family = binomial(link = "cloglog"))); b <- coef(m)[f]; b[is.na(b)] <- 0; as.numeric(as.matrix(d[te, ..f]) %*% b) } } }
  cc <- sapply(names(MOD), function(mn) cidx(d, P[, mn], type)); c(cc, asm_noprs = unname(cc["AM"] - cc["A"]), asm_prs = unname(cc["BM"] - cc["B"]), prs_given_asm = unname(cc["BM"] - cc["AM"]), prs = unname(cc["B"] - cc["A"])) }
LAB <- c(A = "C, clinical covariates", AM = "C, clinical + ASM count", B = "C, clinical + PRS", BM = "C, clinical + PRS + ASM count", asm_noprs = "gain from ASM count, no PRS in the model", asm_prs = "gain from ASM count, PRS in the model", prs_given_asm = "gain from PRS, ASM count in the model", prs = "gain from PRS, no ASM count (as 70)")
RES <- list()
for (cn in names(CELL)) { ce <- CELL[[cn]]; d <- copy(ce$d); d[, orig := record_id]; ids <- unique(d$orig); ix <- split(seq_len(nrow(d)), d$orig)
  R <- t(sapply(seq_len(NREP), function(r) oofC(d, ce$clin, ce$type, setNames(sample(rep(seq_len(K), length.out = length(ids))), ids)))); est <- colMeans(R)
  BS <- do.call(rbind, mclapply(seq_len(NB), function(b) { set.seed(9600 + b); draw <- sample(ids, replace = TRUE); db <- d[unlist(ix[draw])]; tryCatch(oofC(db, ce$clin, ce$type, setNames(sample(rep(seq_len(K), length.out = length(ids))), ids)), error = function(e) rep(NA_real_, 8)) }, mc.cores = 12))
  lo <- apply(BS, 2, quantile, .025, na.rm = TRUE); hi <- apply(BS, 2, quantile, .975, na.rm = TRUE)
  ev <- if (ce$type == "cox") sprintf(", %d relapses", sum(d$event)) else if (ce$type == "tr") sprintf(", %d visit pairs, %d transitions", nrow(d), sum(d$Y)) else ""
  L(sprintf("\n=== %s: %d patients%s; %d repeats x %d folds; bootstrap %d (failed %d)", cn, length(ids), ev, NREP, K, NB, sum(is.na(BS[, 1]))))
  for (k in names(LAB)) L(sprintf("   %-44s %s%.3f (%.3f to %.3f)", LAB[k], if (nchar(k) > 2 && est[k] > 0) "+" else "", est[k], lo[k], hi[k]))
  RES[[cn]] <- data.table(cell = cn, quantity = names(LAB), label = LAB, est = est, lo = lo, hi = hi) }
fwrite(rbindlist(RES), file.path(OUT, "96_cindex_asm.csv")); close(log)
