# Harmonise one GWAS Catalog summary-statistics file to the bigsnpr HapMap3+ map (1,444,196 variants) for LDpred2 / PRS-CS / lassosum.
# Usage: Rscript 02_harmonise_sumstats.R <trait> <accession> <type: binary|quantitative> <n_cases> <n_controls> <n_total> Input: /path/to/reference/gwas_sumstats/<accession>/<CHOSEN file> (Catalog harmonised hm_* columns preferred; raw columns otherwise). Steps: read; pick rsid / alleles / beta (log OR) / SE / p / EAF / N columns under either naming; if beta is a Z-score (no SE, |beta| ~ N(0,1) scale), convert via beta = z / sqrt(2 p (1-p) (n_eff + z^2)), se = 1/sqrt(2 p (1-p) (n_eff + z^2)); if SE missing but beta is a real effect, se = |beta| / qnorm(p/2); n_eff = 4 / (1/n_cases + 1/n_controls) for binary traits; join to the HM3+ map by rsID, allele-match with bigsnpr::snp_match (strand flips allowed, ambiguous A/T C/G removed), then the LDpred2 sd_y consistency filter (sd_ss vs sd_af; keep 0.5 < ratio < 2 and sd_ss > 0.1, as the LDpred2 tutorial). Output: /path/to/project/05
suppressPackageStartupMessages({library(data.table); library(bigsnpr)})
args <- commandArgs(trailingOnly = TRUE); trait <- args[1]; acc <- args[2]; type <- args[3]; n_cases <- as.numeric(args[4]); n_controls <- as.numeric(args[5]); n_total <- as.numeric(args[6])
SS <- file.path("/path/to/reference/gwas_sumstats", acc); f <- file.path(SS, readLines(file.path(SS, "CHOSEN"))[1]); OUTD <- "/path/to/project/genetic_data/derived/immune_prs/sumstats"; dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
map <- readRDS("/path/to/reference/prs_ld/map_hm3_plus.rds"); setDT(map)
ss <- fread(f, showProgress = FALSE); nm <- tolower(names(ss)); setnames(ss, nm)
pick <- function(cands) { h <- cands[cands %in% nm]; if (length(h)) h[1] else NA }
c_rs <- pick(c("hm_rsid", "rsid", "rs_id", "variant_id", "snp", "markername", "id")); c_a1 <- pick(c("hm_effect_allele", "effect_allele", "a1", "allele1", "ea")); c_a0 <- pick(c("hm_other_allele", "other_allele", "a2", "allele2", "nea", "non_effect_allele", "oa", "ref", "reference_allele"))
c_beta <- pick(c("hm_beta", "beta", "effect", "b")); c_or <- pick(c("hm_odds_ratio", "odds_ratio", "or")); c_se <- pick(c("standard_error", "se", "stderr")); c_p <- pick(c("p_value", "p", "pval", "pvalue", "p.value")); c_af <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "eaf", "freq1", "af", "maf")); c_n <- pick(c("all_inv_var_meta_effective", "n_eff", "neff", "effective_n", "effective_sample_size", "n", "n_total", "sample_size", "totalsamplesize", "all_meta_n")); c_z <- pick(c("z", "zscore", "z_score", "z.score"))
c_chr <- pick(c("hm_chrom", "chromosome", "chr")); c_pos <- pick(c("hm_pos", "base_pair_location", "pos", "bp", "position"))
stopifnot(!is.na(c_a1), !is.na(c_a0), !is.na(c_p))
d <- data.table(rsid = if (!is.na(c_rs)) as.character(ss[[c_rs]]) else NA_character_, chr = if (!is.na(c_chr)) ss[[c_chr]] else NA, pos = if (!is.na(c_pos)) ss[[c_pos]] else NA, a1 = toupper(ss[[c_a1]]), a0 = toupper(ss[[c_a0]]), p = as.numeric(ss[[c_p]]), af = if (!is.na(c_af)) as.numeric(ss[[c_af]]) else NA_real_, n = if (!is.na(c_n)) as.numeric(ss[[c_n]]) else NA_real_)
d$beta <- if (!is.na(c_beta)) as.numeric(ss[[c_beta]]) else if (!is.na(c_or)) log(as.numeric(ss[[c_or]])) else NA_real_; d$se <- if (!is.na(c_se)) as.numeric(ss[[c_se]]) else NA_real_; d$z <- if (!is.na(c_z)) as.numeric(ss[[c_z]]) else NA_real_
n_eff_trait <- if (type == "binary" && is.finite(n_cases) && is.finite(n_controls)) 4 / (1 / n_cases + 1 / n_controls) else n_total
d$n_eff <- if (all(is.na(d$n))) n_eff_trait else ifelse(is.na(d$n), n_eff_trait, if (type == "binary") pmin(d$n, n_eff_trait) else d$n)
# detect Z-in-beta: no SE, and |beta| matches the p-value as a Z (median |beta| / |qnorm(p/2)| ~ 1)
zlike <- FALSE; if (all(is.na(d$se)) && !all(is.na(d$beta))) { ok <- is.finite(d$beta) & is.finite(d$p) & d$p > 1e-10 & d$p < 0.9; r <- median(abs(d$beta[ok]) / abs(qnorm(d$p[ok] / 2)), na.rm = TRUE); zlike <- isTRUE(abs(r - 1) < 0.05) }
if (all(is.na(d$beta)) && !all(is.na(d$z))) { d$beta <- d$z; zlike <- TRUE }
if (zlike) { d$z <- d$beta; d$beta <- NA_real_ }
# rsID fallback via map positions when rsid missing (GRCh38 if harmonised, else GRCh37)
if (all(is.na(d$rsid)) || mean(grepl("^rs", d$rsid)) < 0.5) { use38 <- grepl("harmonised|\\.h\\.tsv", f); key <- if (use38) map[, .(chr, pos38 = pos_hg38, rsid)] else map[, .(chr, pos38 = pos, rsid)]; d[, chr := as.integer(sub("^chr", "", as.character(chr)))]; d <- merge(d[, -"rsid"], key, by.x = c("chr", "pos"), by.y = c("chr", "pos38"), all.x = FALSE) }
d <- d[grepl("^rs", rsid)]; d <- d[!duplicated(rsid)]
# join to map and allele-match
sm <- merge(d[, .(rsid, a1, a0, p, af, n, beta, se, z, n_eff)], map[, .(chr, pos, a0_map = a0, a1_map = a1, rsid, af_UKBB, ld, block_id, pos_hg38)], by = "rsid"); n_in_map <- nrow(sm)   # coordinates come from the map (GRCh37 pos, GRCh38 pos_hg38)
info <- data.frame(chr = sm$chr, pos = sm$pos, a0 = sm$a0_map, a1 = sm$a1_map, rsid = sm$rsid, af_UKBB = sm$af_UKBB, ld = sm$ld, block_id = sm$block_id, pos_hg38 = sm$pos_hg38)
sums <- data.frame(chr = sm$chr, pos = sm$pos, a0 = sm$a0, a1 = sm$a1, beta = ifelse(is.na(sm$beta), sm$z, sm$beta), beta_se = sm$se, p = sm$p, af = sm$af, n_eff = sm$n_eff, z = sm$z, rsid = sm$rsid)
m <- snp_match(sums, info, strand_flip = TRUE, join_by_pos = FALSE, remove_dups = TRUE, match.min.prop = 0.05); setDT(m)
# if Z: beta/se from the z carried in `beta` through snp_match (so that allele reversals flipped its sign; m$z is the unflipped original), allele frequency (GWAS af, else UKBB) and n_eff
if (zlike || all(is.na(m$beta_se))) { af <- ifelse(is.na(m$af), m$af_UKBB, m$af); zz <- m$beta; den <- sqrt(2 * af * (1 - af) * (m$n_eff + zz^2)); m$beta <- zz / den; m$beta_se <- 1 / den; m$beta_src <- "from_z" } else m$beta_src <- "reported"
m <- m[is.finite(beta) & is.finite(beta_se) & beta_se > 0]
# LDpred2 sd consistency filter
sd_af <- with(m, sqrt(2 * ifelse(is.na(af), af_UKBB, af) * (1 - ifelse(is.na(af), af_UKBB, af)))); sd_ss <- if (m$beta_src[1] == "from_z") with(m, 1 / sqrt(n_eff * beta_se^2 + beta^2)) else if (type == "binary") with(m, 2 / sqrt(n_eff * beta_se^2 + beta^2)) else { sdy <- with(m, median(sd_af * beta_se * sqrt(n_eff))); with(m, sdy / sqrt(n_eff * beta_se^2 + beta^2)) }   # Z-derived betas are on the standardised scale (sd_y = 1)
bad <- sd_ss < 0.5 * sd_af | sd_ss > sd_af + 0.1 | sd_ss < 0.1 | sd_af < 0.05; bad[is.na(bad)] <- TRUE
if (mean(bad) > 0.5 && m$beta_src[1] != "from_z") {   # reported betas are not on the log-OR / per-allele scale that n_eff implies (e.g. ImmunoChip linear-model betas): rebuild from the Z
  zz <- m$beta / m$beta_se; af <- ifelse(is.na(m$af), m$af_UKBB, m$af); den <- sqrt(2 * af * (1 - af) * (m$n_eff + zz^2)); m$beta <- zz / den; m$beta_se <- 1 / den; m$beta_src <- "from_z_fallback"
  sd_ss <- with(m, 1 / sqrt(n_eff * beta_se^2 + beta^2)); bad <- sd_ss < 0.5 * sd_af | sd_ss > sd_af + 0.1 | sd_ss < 0.1 | sd_af < 0.05; bad[is.na(bad)] <- TRUE }
n_bad <- sum(bad); m <- m[!bad]
out <- m[, .(rsid, chr, pos, pos_hg38, a0, a1, beta, beta_se, p, n_eff, af_UKBB, ld, block_id, beta_src)]; saveRDS(out, file.path(OUTD, paste0(trait, ".rds")))
qc <- data.frame(trait = trait, accession = acc, file = basename(f), n_rows = nrow(ss), n_rs_in_map = n_in_map, n_matched = nrow(m) + n_bad, n_sd_filtered = n_bad, n_final = nrow(out), beta_source = out$beta_src[1], n_eff_trait = round(n_eff_trait), median_n_eff = round(median(out$n_eff)), frac_sig_5e8 = round(mean(out$p < 5e-8), 5))
qf <- "/path/to/project/outputs/immune_prs/02_harmonise_qc.tsv"; fwrite(qc, qf, sep = "\t", append = file.exists(qf)); print(qc)
