# Summary of the Stage P2 original-slope rerun (notes/CSDA_PHASE1_SPEC.md, Amendment P2-3). Primary: fits finished
# within the 3-hour limit out of 147, against the criterion of the plan (Section 5: at least 95%, i.e. 140). Also the
# time per fit, the fits not finished with their reasons, ridge fallback use, the data sets whose three fits finish
# with a total under 3 hours, and, for the data sets whose V3 at log nu finished in Part V, the chosen groups and times
# against Part V's (series evaluation, mz2_fit_fixed ridge).
# Usage, from the repository root: Rscript code/scripts/summarize_p2_original.R
f <- list.files("results/raw/csda_p2_original", "\\.rds$", full.names = TRUE)
g <- function(v, k, d) if (is.null(v[[k]])) d else v[[k]]
D <- do.call(rbind, lapply(f, function(x) { v <- readRDS(x)
  data.frame(id = v$id, s = v$s, r = v$r, method = v$method, ok = isTRUE(v$ok), why = if (isTRUE(v$ok)) NA_character_ else as.character(v$why),
             secs = g(v, "secs", NA_real_), secs_ridge = g(v, "secs_ridge", NA_real_), key = as.character(g(v, "key", NA_character_)),
             fallback = as.logical(g(v, "fallback", NA)), edge = as.logical(g(v, "edge", NA)), hash = as.character(g(v, "region_hash", NA_character_)),
             stringsAsFactors = FALSE) }))
D$dir <- sprintf("s%d_r%04d_original", D$s, D$r)
# Part V's V3 at log nu, where it finished
PV <- "results/raw/mzicmp2_validate"
D$pv_key <- NA_character_; D$pv_secs <- NA_real_
for (i in seq_len(nrow(D))) { fv <- file.path(PV, D$dir[i], "V3_true.rds")
  if (file.exists(fv)) { m <- readRDS(fv)$methods[[D$method[i]]]
    if (isTRUE(m$ok)) { D$pv_key[i] <- as.character(m$key); D$pv_secs[i] <- m$secs } } }
D$secs_method <- D$secs - D$secs_ridge
write.csv(D[order(D$method, D$s, D$r), ], "results/csda_p2_original.csv", row.names = FALSE)
q <- function(v) { v <- v[is.finite(v)]; if (length(v)) sprintf("%.0f [%.0f, %.0f]", median(v), quantile(v, 0.25), quantile(v, 0.75)) else "-" }
N <- 147; fin <- sum(D$ok); crit <- fin >= 140
tot <- tapply(seq_len(nrow(D)), D$dir, function(i) if (length(i) == 3 && all(D$ok[i])) sum(D$secs[i]) else NA_real_)
pv <- !is.na(D$pv_key) & D$ok
md <- c("# Stage P2 original-slope rerun with the hybrid (notes/CSDA_PHASE1_SPEC.md, Amendment P2-3)", "",
  sprintf("Fits recorded: %d of %d; region table hash: %s.", nrow(D), N, paste(unique(na.omit(D$hash)), collapse = ", ")), "",
  sprintf("Finished within the 3-hour limit: %d of %d (%.1f%%). Criterion (at least 140, 95%%): %s.", fin, N, 100 * fin / N, if (crit) "MET" else "NOT MET"), "",
  sprintf("Time per finished fit, seconds, median [quartiles]: %s; largest %.0f. Of which the ridge start: %s.", q(D$secs[D$ok]),
          if (any(D$ok)) max(D$secs[D$ok]) else NA, q(D$secs_ridge[D$ok])), "",
  sprintf("Ridge grid fallback used: %d of %d fits with a ridge start.", sum(D$fallback %in% TRUE), sum(!is.na(D$fallback))), "",
  sprintf("Data sets whose three fits all finish: %d of 49; of these, with a total under 3 hours: %d.", sum(is.finite(tot)), sum(tot < 3 * 3600, na.rm = TRUE)), "",
  sprintf("Against Part V (data sets whose V3 at log nu finished there, %d fits finished in both): chosen groups identical %d; time per fit, Part V method time %s s against now %s s (method only, without the ridge start).",
          sum(pv), sum(D$key[pv] == D$pv_key[pv]), q(D$pv_secs[pv]), q(D$secs_method[pv])), "",
  "| method | fits | finished | time limit | other failures | time per finished fit, s, median [quartiles] | largest, s |", "|---|---|---|---|---|---|---|",
  vapply(c("grBAR_R", "gALasso_R", "gLasso"), function(m) { x <- D[D$method == m, ]
    sprintf("| %s | %d | %d | %d | %d | %s | %.0f |", m, nrow(x), sum(x$ok), sum(x$why %in% "time limit"), sum(!x$ok & !(x$why %in% "time limit")),
            q(x$secs[x$ok]), if (any(x$ok)) max(x$secs[x$ok]) else NA) }, ""), "",
  "| setting | data sets | fits finished | time limit | time per finished fit, s, median | largest, s |", "|---|---|---|---|---|---|",
  vapply(sort(unique(D$s)), function(s) { x <- D[D$s == s, ]
    sprintf("| %d | %d | %d of %d | %d | %s | %.0f |", s, length(unique(x$dir)), sum(x$ok), nrow(x), sum(x$why %in% "time limit"),
            if (any(x$ok)) sprintf("%.0f", median(x$secs[x$ok])) else "-", if (any(x$ok)) max(x$secs[x$ok]) else NA) }, ""), "",
  if (any(!D$ok)) c("Not finished:", paste0("- ", D$id[!D$ok], ": ", D$why[!D$ok])) else "Every fit finished.",
  if (any(pv & D$key != D$pv_key)) c("", "Chosen groups differing from Part V:", paste0("- ", D$id[pv & D$key != D$pv_key], ": now {", D$key[pv & D$key != D$pv_key], "}, Part V {", D$pv_key[pv & D$key != D$pv_key], "}")) else character(0))
writeLines(md, "results/csda_p2_original.md"); cat("Wrote results/csda_p2_original.md and .csv\n")
