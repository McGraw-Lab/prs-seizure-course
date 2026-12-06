# Seizure-rate models.
src <- readLines("/path/to/project/analyses/immune_prs/127b_undocumented_seizures.R"); i <- grep("^# ---- reproduction", src); eval(parse(text = sub("127b_log.txt", "129b_log.txt", src[1:(i - 1)], fixed = TRUE)))
exf <- function(thr, either) function(q) { n <- length(q$nd); if (n < 2) return(NULL); i <- 2:n; h <- if (either) (q$eff[i] >= thr | q$eff[i - 1] >= thr) else q$eff[i - 1] >= thr; if (!any(h)) return(NULL); cbind(q$nd[i - 1][h], q$nd[i][h]) }
d0 <- build(); z <- SC["LDpred2-auto"]; py0 <- d0[, .(py = sum(stop - start), ev = sum(event)), by = .(hi = get(z) > median(unique(d0[, c("record_id", z), with = FALSE])[[z]]))]
for (v in list(list("0 no removal", NULL), list("A1 weekly or more at either end", exf(4, TRUE)), list("A2 weekly or more at the start", exf(4, FALSE)), list("A3 monthly or more at either end", exf(3, TRUE)))) { d <- if (is.null(v[[2]])) d0 else build(exclf = v[[2]])
  a <- d[, .(py = sum(stop - start), ev = sum(event)), by = .(hi = get(z) > median(unique(d0[, c("record_id", z), with = FALSE])[[z]]))]; a <- merge(a, py0, by = "hi", suffixes = c("", "0"))[order(hi)]
  L(sprintf("\n== %s: person-years kept %.0f of %.0f; share of person-time removed, PRS below / above median: %.0f%% / %.0f%%; dated seizures per person-year kept, below / above: %.2f / %.2f", v[[1]], sum(a$py), sum(a$py0), 100 * (1 - a$py[1] / a$py0[1]), 100 * (1 - a$py[2] / a$py0[2]), a$ev[1] / a$py[1], a$ev[2] / a$py[2]))
  for (ty in c("ag", "nb")) { L("   model: ", c(ag = "Andersen-Gill rate", nb = "negative-binomial count")[ty]); one(paste0(v[[1]], ", ", ty), d, methods = "LDpred2-auto", type = ty) } }
fwrite(rbindlist(RES), file.path(OUT, "129b_results.csv")); close(log)
