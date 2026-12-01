# Assemble all plink2 scores into one patient x score table for the EUR analysis set, standardised within that set.
suppressPackageStartupMessages(library(data.table))
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); OUT <- "/path/to/project/outputs/immune_prs"
clean <- fread(file.path(G, "derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv"), colClasses = list(character = "record_id"))
fam <- fread(file.path(DER, "target/target_hm3plus.fam"), header = FALSE);
# link genotype IID to record_id: the clean data record_id is the IID in the fam (as in the manuscript pipeline); check overlap
files <- list.files(file.path(DER, "scores"), pattern = "\\.sscore$", full.names = TRUE); sc <- NULL
for (f in files) { s <- fread(f); nm <- sub("\\.sscore$", "", basename(f)); id <- if ("IID" %in% names(s)) s$IID else s[[2]]; col <- setdiff(grep("_SUM$|SCORE1_SUM|SCORE1_AVG", names(s), value = TRUE), c("NAMED_ALLELE_DOSAGE_SUM", "ALLELE_CT"))[1]; x <- data.table(iid = as.character(id), v = s[[col]]); setnames(x, "v", nm); sc <- if (is.null(sc)) x else merge(sc, x, by = "iid") }
cat("scores:", ncol(sc) - 1, "; genotyped individuals:", nrow(sc), "\n")
# genotype IID -> record_id via the manuscript crosswalk (derived/stage2_corrected/g3/cohort_key.tsv: record_id, iid, subject_id), as in 234
key <- fread(file.path(G, "derived/stage2_corrected/g3/cohort_key.tsv"), colClasses = "character"); sc <- merge(sc, key[, .(iid, record_id)], by = "iid"); cat("matched to record_id via cohort_key:", nrow(sc), "\n")
m <- merge(clean[, .(record_id, PRS_GGE_ldpred2_auto, severity4)], sc, by = "record_id"); eur <- m; cat("in the EUR analysis set (clean data):", nrow(eur), "\n")
zcols <- setdiff(names(sc), c("iid", "record_id")); for (k in zcols) eur[[k]] <- as.numeric(scale(eur[[k]]))
fwrite(eur[, c("record_id", zcols), with = FALSE], file.path(DER, "scores_matrix.csv"))
# gate
sink(file.path(OUT, "08_gate.txt")); cat("08 validation gate (", nrow(eur), " EUR analysis patients)\n")
for (k in grep("^GGE\\.", zcols, value = TRUE)) cat(sprintf("  r(%s, manuscript corrected GGE LDpred2-auto) = %.4f\n", k, cor(eur[[k]], eur$PRS_GGE_ldpred2_auto, use = "complete.obs")))
if ("height.ldpred2_auto" %in% zcols) cat(sprintf("  r(height, GGE manuscript) = %.3f (expect ~0)\n", cor(eur$height.ldpred2_auto, eur$PRS_GGE_ldpred2_auto, use = "complete.obs")))
d <- eur[severity4 %in% 3:4]; d$y <- as.integer(d$severity4 == 4); for (k in grep("^GGE\\.", zcols, value = TRUE)) { f <- glm(as.formula(paste("y ~", k)), data = d, family = binomial()); co <- summary(f)$coefficients[2, ]; cat(sprintf("  L4 vs L3 (DR, n %d) OR per SD: %s %.2f (%.2f-%.2f) p %.3f\n", nrow(d), k, exp(co[1]), exp(co[1] - 1.96 * co[2]), exp(co[1] + 1.96 * co[2]), co[4])) }
f <- glm(y ~ PRS_GGE_ldpred2_auto, data = d, family = binomial()); co <- summary(f)$coefficients[2, ]; cat(sprintf("  L4 vs L3 manuscript score (same patients): OR %.2f (%.2f-%.2f) p %.3f\n", exp(co[1] * sd(d$PRS_GGE_ldpred2_auto)), exp((co[1] - 1.96 * co[2]) * sd(d$PRS_GGE_ldpred2_auto)), exp((co[1] + 1.96 * co[2]) * sd(d$PRS_GGE_ldpred2_auto)), co[4])); sink()
cat(readLines(file.path(OUT, "08_gate.txt")), sep = "\n"); C <- cor(as.matrix(eur[, zcols, with = FALSE]), use = "pairwise.complete.obs"); fwrite(data.table(score = rownames(C), round(C, 3)), file.path(OUT, "08_score_correlations.csv"))
