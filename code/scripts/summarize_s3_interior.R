# Summary of Stage S3 (notes/CSDA_PHASE1_SPEC.md), written before the run: for each flagged data set and fixed phi, the
# rerun's chosen support and its best BIC over the phi grid (code/scripts/run_s3_interior.R), against the best BIC of
# the flagged fit's support (Stage S2, results/csda_s2_bound.csv); the advice read as "keep the support with the lower
# best BIC"; and the reading guide (the three S2 data sets where the true support had the lower BIC; the other nine).
# Usage, from the repository root: Rscript code/scripts/summarize_s3_interior.R [in=<dir>] [out=<prefix>]
# Output: results/csda_s3_interior.md, results/csda_s3_interior.csv
IN <- "results/raw/csda_s3_interior"; OUTP <- "results/csda_s3_interior"
for (a in commandArgs(trailingOnly = TRUE)) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "in") IN <- kv[2]; if (kv[1] == "out") OUTP <- kv[2] }
S2 <- read.csv("results/csda_s2_bound.csv", stringsAsFactors = FALSE); S2 <- S2[S2$ok, ]
flagged <- unique(S2[, c("s", "r", "chosen_is", "g3_key", "g3_phi")])
fl_bic <- function(s, r) { x <- S2[S2$s == s & S2$r == r, ]; m <- x$chosen_is[1]; m <- if (m == "other") "chosen" else m; x$bic_best[x$model == m] }
tr_bic <- function(s, r) { x <- S2[S2$s == s & S2$r == r & S2$model == "true", ]; x$bic_best }
three <- vapply(seq_len(nrow(flagged)), function(i) tr_bic(flagged$s[i], flagged$r[i]) < fl_bic(flagged$s[i], flagged$r[i]), TRUE)
flagged$true_better <- three
V <- lapply(list.files(IN, "^s\\d+_r\\d+_phi[-+]\\d+\\.rds$", full.names = TRUE), readRDS)
D <- do.call(rbind, lapply(V, function(v) {
  b <- if (isTRUE(v$ok) && !is.null(v$profile) && any(v$profile$converged)) { P <- v$profile[v$profile$converged, ]; i <- which.max(P$ll); c(P$phi[i], P$bic[i]) } else c(NA, NA)
  data.frame(s = v$s, r = v$r, phi_fixed = v$phi_fixed, ok = isTRUE(v$ok), why = if (isTRUE(v$ok)) NA_character_ else as.character(v$why),
             key = if (isTRUE(v$ok)) as.character(v$key) else NA_character_, phi_best = b[1], bic_best = b[2], stringsAsFactors = FALSE) }))
D$flag_key <- flagged$g3_key[match(paste(D$s, D$r), paste(flagged$s, flagged$r))]
D$flag_bic <- mapply(fl_bic, D$s, D$r); D$true_bic <- mapply(tr_bic, D$s, D$r)
D$three <- flagged$true_better[match(paste(D$s, D$r), paste(flagged$s, flagged$r))]
D$is_true <- D$key %in% "1,2,6,7"
D$helps <- is.finite(D$bic_best) & D$bic_best < D$flag_bic
D$kept_key <- ifelse(D$helps, D$key, D$flag_key); D$kept_true <- D$kept_key %in% "1,2,6,7"
D <- D[order(-D$three, D$s, D$r, D$phi_fixed != 0, D$phi_fixed), ]
write.csv(D, paste0(OUTP, ".csv"), row.names = FALSE)
P0 <- D[D$phi_fixed == 0, ]
cnt <- function(x) sprintf("%d of %d", sum(x), length(x))
md <- c("# Stage S3: rerunning the path at a fixed interior nu (notes/CSDA_PHASE1_SPEC.md; descriptive, oracle description)", "",
  sprintf("Runs read: %d; finished: %d%s.", nrow(D), sum(D$ok), if (any(!D$ok)) paste0(" (not: ", paste(sprintf("s%d r%d phi %+g %s", D$s[!D$ok], D$r[!D$ok], D$phi_fixed[!D$ok], D$why[!D$ok]), collapse = "; "), ")") else ""), "",
  sprintf("Primary, phi = 0. On the three data sets where the true support had the lower BIC: the rerun helps (lower best BIC than the flagged support) on %s, and gives the true support on %s. On the other nine: helps on %s; higher best BIC on %s (then the flagged support is kept); not finished %d.",
          cnt(P0$helps[P0$three]), cnt(P0$is_true[P0$three]), cnt(P0$helps[!P0$three]), cnt(!P0$helps[!P0$three] & P0$ok[!P0$three]), sum(!P0$ok[!P0$three])), "",
  sprintf("Kept support (the lower best BIC of the two) is the true support: before the rerun %s; after, with phi = 0, %s.", cnt(flagged$g3_key %in% "1,2,6,7"), cnt(P0$kept_true)), "",
  "By fixed phi (helps / gives the true support / finished):", "",
  "| fixed phi | the three: helps | the three: true support | the nine: helps | the nine: higher BIC | finished |", "|---|---|---|---|---|---|",
  vapply(c(-2, -1, 0, 1), function(ph) { x <- D[D$phi_fixed == ph, ]; sprintf("| %g | %s | %s | %s | %s | %s |", ph, cnt(x$helps[x$three]), cnt(x$is_true[x$three]),
         cnt(x$helps[!x$three]), cnt((!x$helps & x$ok)[!x$three]), cnt(x$ok)) }, ""), "",
  "| setting | r | true support had the lower BIC (S2) | flagged groups | flagged best BIC | true support best BIC | fixed phi | rerun groups | rerun best BIC (phi) | helps |",
  "|---|---|---|---|---|---|---|---|---|---|",
  sprintf("| %d | %d | %s | {%s} | %.2f | %.2f | %g | {%s} | %s | %s |", D$s, D$r, ifelse(D$three, "yes", "no"), D$flag_key, D$flag_bic, D$true_bic, D$phi_fixed,
          ifelse(is.na(D$key), "-", D$key), ifelse(is.finite(D$bic_best), sprintf("%.2f (%.2f)", D$bic_best, D$phi_best), "-"), ifelse(D$helps, "yes", "no")), "")
writeLines(md, paste0(OUTP, ".md")); cat(md, sep = "\n")
