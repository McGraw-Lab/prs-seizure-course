# Is the neutrophil-count PRS lead mediated or confounded by ASM exposure? Uses the per-visit strict ASM table (320) to build per-patient mean ASM count, ever-exposure to each common ASM, and a note-level time-varying ASM.
# Usage: Rscript 15_lead_vs_asm.R [trait] [method]. Output: outputs/immune_prs/15_<trait>_<method>_asm.txt
suppressPackageStartupMessages({library(data.table); library(survival)})
args <- commandArgs(trailingOnly = TRUE); trait <- if (length(args) >= 1) args[1] else "neutrophil_count"; meth <- if (length(args) >= 2) args[2] else "ldpred2_auto"; sc <- paste0(trait, ".", meth)
G <- "/path/to/project/genetic_data"; DER <- file.path(G, "derived/immune_prs"); TR <- file.path(G, "derived/prs_corrected/trajectory"); OUT <- "/path/to/project/outputs/immune_prs"
log <- file(file.path(OUT, sprintf("15_%s_%s_asm.txt", trait, meth)), "w"); L <- function(...) { s <- paste0(...); cat(s, "\n"); writeLines(s, log) }
S <- fread(file = file.path(DER, "scores_matrix.csv"), colClasses = list(character = "record_id")); S$z <- S[[sc]]
asm <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "note_date", "asm_set_strict")))[has_med_list == 1]
pp <- asm[, .(n_notes = .N, mean_asm = mean(n_asm_strict), max_asm = max(n_asm_strict), gaba_any = as.integer(any(n_gabapentinoid > 0))), by = record_id]
drugs <- sort(table(unlist(strsplit(asm$asm_set_strict, "|", fixed = TRUE)))); drugs <- names(drugs[drugs >= 100])
for (dg in drugs) pp[[paste0("ever_", dg)]] <- as.integer(pp$record_id %in% asm[grepl(dg, asm_set_strict, fixed = TRUE), record_id])
d <- merge(pp, S[, .(record_id, z)], by = "record_id"); L("== 15 ", sc, " vs ASM exposure (EUR patients with med lists: n ", nrow(d), ")")
L(sprintf("   score ~ mean ASM count: r %.3f (p %.3f); ~ max ASM count: r %.3f", cor(d$z, d$mean_asm), cor.test(d$z, d$mean_asm)$p.value, cor(d$z, d$max_asm)))
for (v in c("gaba_any", grep("^ever_", names(d), value = TRUE))) { t <- t.test(z ~ d[[v]], data = d); L(sprintf("   %-28s exposed n %3d  mean score diff %+.2f SD  p %.3f", v, sum(d[[v]]), -diff(t$estimate), t$p.value)) }
# Model B with ASM covariates (patient-level mean; and note-level time-varying count carried forward within the counting-process rows)
cp <- fread(file.path(TR, "modelB_counting_process.csv"), colClasses = list(character = "record_id"))[dr == 1]; cb <- merge(cp[, .(record_id, start, stop, event, surg_tv, onset_young, PC1, PC2)], d[, .(record_id, z, mean_asm, gaba_any)], by = "record_id")
hr <- function(lab, m, v = "z") { co <- summary(m)$coefficients; L(sprintf("   %-62s HR %.2f (%.2f-%.2f)  p %.4f", lab, exp(co[v, "coef"]), exp(co[v, "coef"] - 1.96 * co[v, "robust se"]), exp(co[v, "coef"] + 1.96 * co[v, "robust se"]), co[v, "Pr(>|z|)"])) }
m0 <- coxph(Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cb); hr(sprintf("Model B base, patients with med lists (n %d)", length(unique(cb$record_id))), m0)
m1 <- coxph(Surv(start, stop, event) ~ z + mean_asm + gaba_any + onset_young + PC1 + PC2 + surg_tv + cluster(record_id), data = cb); hr("Model B + patient mean ASM count + gabapentinoid ever", m1); hr("   (mean ASM count itself, per drug)", m1, "mean_asm")
for (dg in grep("^ever_", names(d), value = TRUE)) { cb[[dg]] <- d[[dg]][match(cb$record_id, d$record_id)] }
fm <- as.formula(paste("Surv(start, stop, event) ~ z + onset_young + PC1 + PC2 + surg_tv +", paste(grep("^ever_", names(d), value = TRUE), collapse = "+"), "+ cluster(record_id)")); m2 <- coxph(fm, data = cb); hr("Model B + ever-exposure to each common ASM", m2)
close(log)
