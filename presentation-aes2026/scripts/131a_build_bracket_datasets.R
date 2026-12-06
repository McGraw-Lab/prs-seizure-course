# Shared patient-level inputs for the bracket analyses.
src <- readLines("/path/to/project/analyses/immune_prs/127b_undocumented_seizures.R"); i <- grep("^# ---- reproduction", src); j <- grep("^exf <- function", src); k <- grep("^RNG <- list", src); eval(parse(text = sub("127b_log.txt", "131a_log.txt", src[c(1:(i - 1), j, k, k + 1, k + 2, k + 3, k + 4)], fixed = TRUE))); set.seed(131)
BR <- file.path(G, "derived/immune_prs/bracket"); dir.create(BR, showWarnings = FALSE); CV <- unique(COV[, .(record_id, dr, onset_young, PC1, PC2)])
asml <- fread(file.path(TR, "asm_per_visit.csv"), colClasses = list(character = c("record_id", "asm_set_strict", "plan_actions")))[has_med_list == 1, .(record_id, vd = as.numeric(as.Date(note_date)), n = n_asm_strict)][order(record_id, vd)]; AV <- split(asml, by = "record_id")
bp2 <- function(q, excl = NULL) { av <- AV[[q$id]]; n <- length(q$nd); seiz <- numeric(0); last <- NA_real_
  for (i in seq_len(n)) { l <- q$lsd[i]
    if (!is.na(l)) { if (is.na(last) || l > last) { if (!is.na(last)) seiz <- c(seiz, l); last <- l } }
    else if (q$state[i] == "O" && i > 1 && q$state[i - 1] == "S") { mid <- q$nd[i - 1] + (q$nd[i] - q$nd[i - 1]) / 2; seiz <- c(seiz, mid); last <- mid } }
  seiz <- sort(unique(seiz)); entry <- q$nd[1]; endfu <- q$nd[n]; if (endfu <= entry) return(NULL)
  w <- which(!is.na(q$lsd))[1]; st <- numeric(0); c0 <- numeric(0); if (!is.na(w) && q$lsd[w] < q$nd[w]) { st <- q$nd[w]; c0 <- (q$nd[w] - q$lsd[w]) / YR }
  s2 <- seiz[seiz >= entry & seiz < endfu]; st <- c(st, s2); c0 <- c(c0, rep(0, length(s2))); if (!length(st)) return(NULL)
  nx <- seiz[findInterval(st, seiz) + 1]; ev <- as.integer(!is.na(nx) & nx <= endfu); b <- ifelse(ev == 1, nx, endfu); kk <- b > st; if (!any(kk)) return(NULL)
  d <- data.table(sp = seq_len(sum(kk)), st = st[kk], c0 = c0[kk], a = st[kk], b = b[kk], ev = ev[kk]); cuts <- c(if (!is.na(q$sd)) q$sd, if (!is.null(excl)) as.vector(excl), if (!is.null(av)) av$vd)
  for (cu in sort(unique(cuts))) { h <- d$a < cu & cu < d$b; if (any(h)) { e <- d[h]; d[h, `:=`(b = cu, ev = 0L)]; e[, a := cu]; d <- rbind(d, e) } }
  for (thr in c(0.5, 1)) { cu <- d$st + (thr - d$c0) * YR; h <- d$a < cu & cu < d$b; if (any(h)) { e <- d[h]; cc <- cu[h]; d[h, `:=`(b = cc, ev = 0L)]; e[, a := cc]; d <- rbind(d, e) } }
  if (!is.null(excl) && nrow(excl)) { out <- rep(FALSE, nrow(d)); for (r in seq_len(nrow(excl))) out <- out | (d$a >= excl[r, 1] & d$a < excl[r, 2]); d <- d[!out] }
  if (!nrow(d)) return(NULL)
  d[, `:=`(start = c0 + (a - st) / YR, stop = c0 + (b - st) / YR)]; d[, stage := ifelse(start < 0.5 - 1e-9, "S1_0to6mo", ifelse(start < 1 - 1e-9, "S2_6to12mo", "S3_12mo_plus"))]
  if (is.null(av)) { d[, `:=`(nasm = NA_integer_, pre = NA_integer_)] } else { ix <- findInterval(d$a + 0.01, av$vd); d[, `:=`(nasm = av$n[pmax(ix, 1L)], pre = as.integer(ix == 0))] }
  d[, .(record_id = q$id, spell = paste(q$id, sp), start, stop, event = ev, stage, surg_tv = if (!is.na(q$sd)) as.integer(a >= q$sd) else q$res, nasm, pre)] }
exA3 <- exf(3, TRUE); ids <- COV$record_id
L("== L counting process (monthly-or-more intervals removed)"); cpL <- merge(rbindlist(lapply(P, function(q) bp(q, NULL, exA3(q)))), CV, by = "record_id"); fwrite(cpL[, .(record_id, start, stop, event, surg_tv, dr, onset_young, PC1, PC2)], file.path(BR, "cp_L.csv"))
for (g in list(c("all", "dr %in% 0:1"), c("drug-resistant", "dr == 1"), c("not drug-resistant", "dr == 0"))) { x <- cpL[eval(parse(text = g[2]))]; L(sprintf("   %-20s patients %d, relapses %d, person-years %.0f", g[1], uniqueN(x$record_id), sum(x$event), sum(x$stop - x$start))) }
cpLa <- merge(rbindlist(lapply(P, function(q) bp2(q, exA3(q)))), CV, by = "record_id"); fwrite(cpLa, file.path(BR, "cp_L_asm.csv")); L(sprintf("   with ASM and stage splits: rows %d, relapses %d, person-years %.0f; person-time with a count in force %.1f%% (before the first list, carried back: %.1f%%)", nrow(cpLa), sum(cpLa$event), sum(cpLa$stop - cpLa$start), 100 * sum((cpLa$stop - cpLa$start)[!is.na(cpLa$nasm)]) / sum(cpLa$stop - cpLa$start), 100 * sum((cpLa$stop - cpLa$start)[!is.na(cpLa$nasm) & cpLa$pre == 1]) / sum(cpLa$stop - cpLa$start)))
stopifnot(sum(cpLa$event) == sum(cpL$event), abs(sum(cpLa$stop - cpLa$start) - sum(cpL$stop - cpL$start)) < 0.5)
r0 <- merge(rbindlist(lapply(P, function(q) bp2(q, NULL))), CV, by = "record_id"); am <- r0[!is.na(nasm), .(masm = sum(nasm * (stop - start)) / sum(stop - start)), by = record_id]; fwrite(am, file.path(BR, "asm_mean.csv")); L(sprintf("== mean ASM count in force: %d patients; mean %.2f (drug-resistant %.2f, not %.2f)", nrow(am), mean(am$masm), mean(merge(am, CV, by = "record_id")[dr == 1]$masm), mean(merge(am, CV, by = "record_id")[dr == 0]$masm)))
L("== H: 50 imputed diaries, patient-level counts"); DC <- rbindlist(lapply(seq_len(M), function(m) { d <- rbindlist(lapply(P, function(q) bp(q, imp(1)(q), NULL))); d[record_id %in% ids, .(m = m, ev = sum(event), py = sum(stop - start), surg = max(surg_tv)), by = record_id] })); DC <- merge(DC, CV, by = "record_id"); fwrite(DC, file.path(BR, "diary_counts.csv"))
tt <- DC[, .(ev = sum(ev), py = sum(py), n = .N), by = m]; L(sprintf("   patients %d; seizures per diary mean %.0f (range %.0f-%.0f); person-years %.0f", tt$n[1], mean(tt$ev), min(tt$ev), max(tt$ev), mean(tt$py)))
q5 <- DC[, .(ev = mean(ev)), by = record_id]; L(sprintf("   mean count per patient: median %.0f, IQR %.0f-%.0f; share of all seizures in the 10%% of patients with the most: %.0f%%", median(q5$ev), quantile(q5$ev, .25), quantile(q5$ev, .75), 100 * sum(sort(q5$ev, decreasing = TRUE)[seq_len(ceiling(0.1 * nrow(q5)))]) / sum(q5$ev))); close(log)
