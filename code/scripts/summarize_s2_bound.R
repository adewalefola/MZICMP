# Summary of Stage S2 (notes/CSDA_PHASE1_SPEC.md), written before the run: the count of Stage G3 data sets with
# grBAR_free's phi-hat at a bound (from results/raw/mzicmp2_g3fresh), and for each the profiles of
# code/scripts/run_s2_bound.R: for each support, the grid phi of the largest log-likelihood and the BIC there, and the
# reading guide (true support's best BIC below the chosen support's or not).
# Usage, from the repository root: Rscript code/scripts/summarize_s2_bound.R [in=<dir>] [out=<prefix>]
# Output: results/csda_s2_bound.md, results/csda_s2_bound.csv (one row per data set and support)
IN <- "results/raw/csda_s2_bound"; OUTP <- "results/csda_s2_bound"
for (a in commandArgs(trailingOnly = TRUE)) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "in") IN <- kv[2]; if (kv[1] == "out") OUTP <- kv[2] }
G3 <- "results/raw/mzicmp2_g3fresh"
f <- list.files(G3, "^s\\d+_r\\d+_grBAR_free\\.rds$")
info <- do.call(rbind, lapply(f, function(x) { v <- readRDS(file.path(G3, x))
  data.frame(s = v$s, r = v$r, ok = isTRUE(v$ok), phi = if (is.null(v$phi)) NA_real_ else v$phi, key = if (is.null(v$key)) NA_character_ else as.character(v$key),
             grid_used = isTRUE(v$grid_used), index = if (is.null(v$index)) NA_integer_ else v$index, stringsAsFactors = FALSE) }))
fin <- info[info$ok & is.finite(info$phi), ]
fin$at <- ifelse(fin$phi <= -6 + 1e-6, "lower", ifelse(fin$phi >= 3 - 1e-6, "upper", "inside"))
B <- fin[fin$at != "inside", ]
V <- lapply(list.files(IN, "^s\\d+_r\\d+\\.rds$", full.names = TRUE), readRDS)
rows <- do.call(rbind, lapply(V, function(v) { if (!isTRUE(v$ok)) return(data.frame(s = v$s, r = v$r, ok = FALSE, why = v$why, stringsAsFactors = FALSE))
  P <- v$profile; do.call(rbind, lapply(unique(P$model), function(m) { x <- P[P$model == m & P$converged, ]
    i <- if (nrow(x)) which.max(x$ll) else NA
    data.frame(s = v$s, r = v$r, ok = TRUE, why = NA_character_, n = v$n, zeros = v$zeros, true_nu = v$true_nu, g3_phi = v$g3$phi, g3_key = as.character(v$g3$key),
               g3_bic = v$g3$bic, chosen_is = v$chosen_is, model = m, k = P$k[P$model == m][1], converged = nrow(x), grid = sum(P$model == m),
               phi_best = if (nrow(x)) x$phi[i] else NA_real_, ll_best = if (nrow(x)) x$ll[i] else NA_real_, bic_best = if (nrow(x)) x$bic[i] else NA_real_,
               peak = if (!nrow(x)) NA_character_ else if (x$phi[i] <= -6 + 1e-9) "lower bound" else if (x$phi[i] >= 3 - 1e-9) "upper bound" else "inside",
               stringsAsFactors = FALSE) })) }))
write.csv(rows, paste0(OUTP, ".csv"), row.names = FALSE)
ok <- rows[rows$ok, ]
# per data set: the chosen support's best BIC (the empty or true support's when the chosen one is that) against the true support's
ds <- unique(ok[, c("s", "r", "chosen_is", "g3_phi", "g3_key", "g3_bic", "n", "zeros", "true_nu")])
ds$bic_chosen <- vapply(seq_len(nrow(ds)), function(i) { m <- if (ds$chosen_is[i] == "other") "chosen" else ds$chosen_is[i]; x <- ok[ok$s == ds$s[i] & ok$r == ds$r[i] & ok$model == m, ]; if (nrow(x)) x$bic_best else NA_real_ }, 0)
ds$bic_true <- vapply(seq_len(nrow(ds)), function(i) { x <- ok[ok$s == ds$s[i] & ok$r == ds$r[i] & ok$model == "true", ]; if (nrow(x)) x$bic_best else NA_real_ }, 0)
ds$phi_true <- vapply(seq_len(nrow(ds)), function(i) { x <- ok[ok$s == ds$s[i] & ok$r == ds$r[i] & ok$model == "true", ]; if (nrow(x)) x$phi_best else NA_real_ }, 0)
ds$peak_true <- vapply(seq_len(nrow(ds)), function(i) { x <- ok[ok$s == ds$s[i] & ok$r == ds$r[i] & ok$model == "true", ]; if (nrow(x)) x$peak else NA_character_ }, "")
ds$kind <- ifelse(ds$chosen_is == "true", "chosen is the true support",
           ifelse(is.finite(ds$bic_true) & is.finite(ds$bic_chosen) & ds$bic_true < ds$bic_chosen, "true support has the lower BIC", "chosen support has the lower or equal BIC"))
ds <- ds[order(ds$s, ds$r), ]
tabset <- function(x) paste(sprintf("%s %d", names(table(x)), as.integer(table(x))), collapse = "; ")
md <- c("# Stage S2: data sets with phi-hat at a bound (notes/CSDA_PHASE1_SPEC.md; descriptive, oracle description)", "",
  sprintf("Stage G3 grBAR_free: %d data sets, %d finished. phi-hat at a bound: %d (lower bound -6: %d; upper bound 3: %d), %.1f%% of those finished.",
          nrow(info), nrow(fin), nrow(B), sum(B$at == "lower"), sum(B$at == "upper"), 100 * nrow(B) / nrow(fin)), "",
  sprintf("By setting (at a bound / finished): %s.", paste(vapply(sort(unique(fin$s)), function(s) sprintf("%d: %d / %d", s, sum(B$s == s), sum(fin$s == s)), ""), collapse = "; ")), "",
  sprintf("Of these, chosen groups empty: %d; grid start used: %d.", sum(is.na(B$key) | B$key == ""), sum(B$grid_used)), "",
  sprintf("Profiles: %d data sets read, %d finished%s.", length(V), sum(vapply(V, function(v) isTRUE(v$ok), TRUE)),
          if (any(!vapply(V, function(v) isTRUE(v$ok), TRUE))) paste0(" (not: ", paste(vapply(V[!vapply(V, function(v) isTRUE(v$ok), TRUE)], function(v) sprintf("s%d r%d %s", v$s, v$r, v$why), ""), collapse = "; "), ")") else ""), "",
  sprintf("Reading guide: %s.", tabset(ds$kind)), "",
  "| setting | r | true nu | phi-hat | chosen groups | chosen BIC (path) | best BIC, chosen support | best BIC, true support | true support's profile peak (phi) | kind |",
  "|---|---|---|---|---|---|---|---|---|---|",
  sprintf("| %d | %d | %.1f | %.2f | {%s} | %.2f | %.2f | %.2f | %s (%.2f) | %s |", ds$s, ds$r, ds$true_nu, ds$g3_phi, ds$g3_key, ds$g3_bic, ds$bic_chosen, ds$bic_true,
          ds$peak_true, ds$phi_true, ds$kind), "",
  "Profile peaks by support (grid phi of the largest log-likelihood):", "",
  "| support | data sets | peak at the lower bound | inside | at the upper bound | grid points converged (median of 37) |", "|---|---|---|---|---|---|",
  vapply(c("empty", "true", "chosen"), function(m) { x <- ok[ok$model == m, ]; if (!nrow(x)) return(sprintf("| %s | 0 | - | - | - | - |", m))
    sprintf("| %s | %d | %d | %d | %d | %.0f |", m, nrow(x), sum(x$peak %in% "lower bound"), sum(x$peak %in% "inside"), sum(x$peak %in% "upper bound"), median(x$converged)) }, ""), "")
writeLines(md, paste0(OUTP, ".md")); cat(md, sep = "\n")
