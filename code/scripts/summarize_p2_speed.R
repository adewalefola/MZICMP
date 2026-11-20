# Summary of the Stage P2 rerun for speed (notes/CSDA_PHASE1_SPEC.md, Amendment P2-2 and its addendum). Per fit: series
# time over hybrid time; the clear-gain criterion of the plan (Section 5): the profiled typical fits at least 3 times
# faster at the median. Chosen groups: hybrid against series, and the series rerun against the Stage P1 fit.
# Usage, from the repository root: Rscript code/scripts/summarize_p2_speed.R
f <- list.files("results/raw/csda_p2_speed", "\\.rds$", full.names = TRUE)
D <- do.call(rbind, lapply(f, function(x) { v <- readRDS(x)
  data.frame(id = v$id, mode = v$mode, ok = isTRUE(v$ok), why = if (isTRUE(v$ok)) NA_character_ else as.character(v$why),
             secs = if (is.null(v$secs)) NA_real_ else v$secs, key = if (is.null(v$key)) NA_character_ else as.character(v$key),
             hash = if (is.null(v$region_hash)) NA_character_ else v$region_hash, stringsAsFactors = FALSE) }))
W <- merge(D[D$mode == "series", ], D[D$mode == "hybrid", ], by = "id", suffixes = c("_S", "_H"))
W$p1_key <- vapply(W$id, function(i) { x <- file.path("results/raw/csda_p1_profile", paste0(i, ".rds")); if (file.exists(x)) as.character(readRDS(x)$key) else NA_character_ }, "")
W$p1_secs <- vapply(W$id, function(i) { x <- file.path("results/raw/csda_p1_profile", paste0(i, ".rds")); if (file.exists(x)) readRDS(x)$secs else NA_real_ }, 0)
W$job <- sub("^a_s[0-9]+_r[0-9]+_", "", W$id); W$s <- as.integer(sub("^a_s([0-9]+)_.*$", "\\1", W$id))
W$speedup <- W$secs_S / W$secs_H
both <- W$ok_S & W$ok_H
W$same_key <- both & W$key_S == W$key_H; W$same_p1 <- W$ok_S & W$key_S == W$p1_key
write.csv(W[order(W$s, W$job), ], "results/csda_p2_speed.csv", row.names = FALSE)
q <- function(v) { v <- v[is.finite(v)]; if (length(v)) sprintf("%.2f [%.2f, %.2f]", median(v), quantile(v, 0.25), quantile(v, 0.75)) else "-" }
med <- median(W$speedup[both]); crit <- is.finite(med) && med >= 3
md <- c("# Stage P2 rerun for speed: series against hybrid (notes/CSDA_PHASE1_SPEC.md, Amendment P2-2)", "",
  sprintf("Fits: %d; finished on both: %d; region table hash: %s.", nrow(W), sum(both), paste(unique(na.omit(W$hash_H)), collapse = ", ")), "",
  sprintf("Speed-up (series time / hybrid time), median [quartiles] over the fits finished on both: %s; range %.2f to %.2f.", q(W$speedup[both]),
          min(W$speedup[both]), max(W$speedup[both])), "",
  sprintf("Clear-gain criterion (median at least 3 times faster on the profiled typical fits): %s.", if (crit) "MET" else "NOT MET"), "",
  sprintf("Chosen groups identical, hybrid against series: %d of %d. Series rerun against the Stage P1 fit: %d of %d.", sum(W$same_key), sum(both), sum(W$same_p1, na.rm = TRUE), sum(W$ok_S)), "",
  sprintf("Total time: series %.0f s, hybrid %.0f s.", sum(W$secs_S[both]), sum(W$secs_H[both])), "",
  "| fit type | fits | series s (median) | hybrid s (median) | speed-up median [quartiles] | groups identical |", "|---|---|---|---|---|---|",
  vapply(sort(unique(W$job)), function(j) { x <- W[W$job == j & both, ]
    sprintf("| %s | %d | %.0f | %.0f | %s | %d |", j, nrow(x), median(x$secs_S), median(x$secs_H), q(x$speedup), sum(x$same_key)) }, ""), "",
  "| setting | series s (sum of 4 fits) | hybrid s | speed-up of the sum |", "|---|---|---|---|",
  vapply(sort(unique(W$s)), function(s) { x <- W[W$s == s & both, ]; sprintf("| %d | %.0f | %.0f | %.2f |", s, sum(x$secs_S), sum(x$secs_H), sum(x$secs_S) / sum(x$secs_H)) }, ""), "",
  if (any(!W$same_key[both])) c("Fits whose chosen groups differ:", paste0("- ", W$id[both & !W$same_key], ": series {", W$key_S[both & !W$same_key], "}, hybrid {", W$key_H[both & !W$same_key], "}")) else "No fit's chosen groups differ.",
  if (any(!both)) c("", "Not finished:", paste0("- ", W$id[!both], ": series ", ifelse(W$ok_S[!both], "ok", W$why_S[!both]), "; hybrid ", ifelse(W$ok_H[!both], "ok", W$why_H[!both]))) else character(0))
writeLines(md, "results/csda_p2_speed.md"); cat("Wrote results/csda_p2_speed.md and .csv\n")
