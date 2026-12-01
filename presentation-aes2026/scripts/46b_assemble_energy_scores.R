# Assemble the energy / metabolic panel scores for the 307-patient European analysis set.
suppressPackageStartupMessages(library(data.table))
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); OUT <- "/path/to/project/outputs/immune_prs"
P <- fread("/path/to/project/analyses/immune_prs/panel_energy.csv"); SM <- fread(file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); key <- fread(file.path(G, "derived/stage2_corrected/g3/cohort_key.tsv"), colClasses = "character")
E <- data.table(record_id = SM$record_id)
for (tr in P$trait) { f <- file.path(DER, "scores", paste0(tr, ".ldpred2_auto.sscore")); if (!file.exists(f)) { cat("missing score:", tr, "\n"); next }
  s <- fread(f); id <- if ("IID" %in% names(s)) s$IID else s[[2]]; col <- setdiff(grep("_SUM$", names(s), value = TRUE), c("NAMED_ALLELE_DOSAGE_SUM", "ALLELE_CT"))[1]
  x <- merge(data.table(iid = as.character(id), v = s[[col]]), key[, .(iid, record_id)], by = "iid"); E[[tr]] <- as.numeric(scale(x$v[match(E$record_id, x$record_id)])); cat(sprintf("%-18s scored patients %d of %d\n", tr, sum(!is.na(E[[tr]])), nrow(E))) }
fwrite(E, file.path(DER, "energy_scores_matrix.csv"))
ref <- c("neutrophil_count", "lymphocyte_count", "monocyte_count", "eosinophil_count"); A <- cbind(as.matrix(E[, -"record_id"]), as.matrix(SM[, paste0(ref, ".ldpred2_auto"), with = FALSE])); colnames(A)[(ncol(E)):ncol(A)] <- ref
C <- cor(A, use = "pairwise.complete.obs"); fwrite(data.table(score = rownames(C), round(C, 3)), file.path(OUT, "46b_score_correlations.csv")); print(round(C[, ref], 2))
