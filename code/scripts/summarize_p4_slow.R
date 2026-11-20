# Addendum to Amendment P4-1 (notes/CSDA_PHASE1_SPEC.md), written before the run: the 19 slow fits rerun with H'
# (results/raw/csda_p4_slow) against the P3-5 series runs (results/raw/csda_p3_fits, slow_*_series) by the P3-3 rules
# (same chosen lambda and groups; coefficients and tau at the chosen lambda within 1e-5; BIC within 1e-3), and the time
# of each H' run against the P3-5 series and hybrid runs of the same fit (descriptive).
# Usage, from the repository root: Rscript code/scripts/summarize_p4_slow.R [in=<dir>] [out=<prefix>]
# Output: results/csda_p4_slow.md, results/csda_p4_slow.csv
IN <- "results/raw/csda_p4_slow"; OUTP <- "results/csda_p4_slow"
for (a in commandArgs(trailingOnly = TRUE)) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "in") IN <- kv[2]; if (kv[1] == "out") OUTP <- kv[2] }
f <- list.files(IN, "^slow_.*_hybrid\\.rds$")
rd <- function(d, x) { p <- file.path(d, x); if (file.exists(p)) readRDS(p) else NULL }
row_of <- function(x) {
  H <- rd(IN, x); S <- rd("results/raw/csda_p3_fits", sub("_hybrid\\.rds$", "_series.rds", x)); H3 <- rd("results/raw/csda_p3_fits", x)
  okH <- isTRUE(H$ok); okS <- isTRUE(S$ok)
  r <- data.frame(id = H$id, ok_H = okH, ok_S = okS, why_H = if (okH) NA_character_ else as.character(H$why), secs_H = H$secs,
                  secs_S = if (is.null(S)) NA_real_ else S$secs, secs_H3 = if (is.null(H3)) NA_real_ else H3$secs,
                  index_H = if (okH) H$index else NA, index_S = if (okS) S$index else NA, key_H = if (okH) as.character(H$key) else NA_character_,
                  key_S = if (okS) as.character(S$key) else NA_character_, d_coef = NA_real_, d_bic = NA_real_, stringsAsFactors = FALSE)
  if (okH && okS) { if (length(H$chosen) == length(S$chosen)) r$d_coef <- max(abs(H$chosen - S$chosen))
    if (length(H$path$bic) == length(S$path$bic)) r$d_bic <- abs(H$path$bic[H$index] - S$path$bic[S$index]) }
  r }
D <- do.call(rbind, lapply(f, row_of))
both <- D$ok_H & D$ok_S
D$pass <- ifelse(both, D$index_H == D$index_S & D$key_H == D$key_S & is.finite(D$d_coef) & D$d_coef <= 1e-5 & is.finite(D$d_bic) & D$d_bic <= 1e-3, NA)
D$ratio_S_H <- ifelse(both, D$secs_S / D$secs_H, NA); D$ratio_H_H3 <- D$secs_H / D$secs_H3
write.csv(D, paste0(OUTP, ".csv"), row.names = FALSE)
e1 <- function(v) { v <- v[is.finite(v)]; if (length(v)) formatC(max(v), format = "e", digits = 1) else "-" }
q <- function(v) { v <- v[is.finite(v)]; if (length(v)) sprintf("%.1f [%.1f, %.1f], range %.1f to %.1f", median(v), quantile(v, 0.25), quantile(v, 0.75), min(v), max(v)) else "-" }
md <- c("# Addendum to Amendment P4-1: the 19 slow fits with H' (notes/CSDA_PHASE1_SPEC.md)", "",
  sprintf("H' runs: %d; finished: %d. Pairs with the P3-5 series runs both finished: %d; within the P3-3 rules: %d (same lambda and groups in all: %s); largest coefficient or tau difference %s; largest BIC difference %s.",
          nrow(D), sum(D$ok_H), sum(both), sum(D$pass, na.rm = TRUE), if (all(D$pass[both])) "yes" else "no", e1(D$d_coef), e1(D$d_bic)), "",
  sprintf("Time of the H' runs: %s s (range). Ratio P3-5 series / H', median [quartiles], range: %s. Ratio H' / P3-5 hybrid: %s.",
          paste(range(round(D$secs_H)), collapse = " to "), q(D$ratio_S_H), q(D$ratio_H_H3)), "",
  sprintf("Totals: series (P3-5) %.0f s, H' %.0f s, P3-5 hybrid %.0f s.", sum(D$secs_S, na.rm = TRUE), sum(D$secs_H), sum(D$secs_H3, na.rm = TRUE)),
  if (any(!D$pass %in% TRUE)) c("", "Not within or not both finished:", sprintf("- %s: H' %s, series %s, index %s / %s, groups {%s} / {%s}, coef diff %s", D$id[!D$pass %in% TRUE],
     ifelse(D$ok_H[!D$pass %in% TRUE], "ok", D$why_H[!D$pass %in% TRUE]), ifelse(D$ok_S[!D$pass %in% TRUE], "ok", "not ok"), D$index_H[!D$pass %in% TRUE], D$index_S[!D$pass %in% TRUE],
     D$key_H[!D$pass %in% TRUE], D$key_S[!D$pass %in% TRUE], formatC(D$d_coef[!D$pass %in% TRUE], format = "e", digits = 1))) else character(0), "")
writeLines(md, paste0(OUTP, ".md")); cat(md, sep = "\n")
