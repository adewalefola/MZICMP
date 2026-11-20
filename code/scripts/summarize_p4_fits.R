# Amendment P4-1 (notes/CSDA_PHASE1_SPEC.md): the P3-3 rules for the reruns with the amended code. This file is
# code/scripts/summarize_p3_fits.R with only these changes: where the two modes are read from, the sets and the outputs;
# the rules, the reading of pairs not both finished and the reported quantities are those of Stage P3.
#   set=main: the Stage P3 series runs (results/raw/csda_p3_fits, main_*_series) against the reruns with H'
#     (results/raw/csda_p4_fits, main_*_hybrid).
#   set=fresh: both modes from results/raw/csda_p4_fits (fresh_*), new data (gen N).
# Usage, from the repository root: Rscript code/scripts/summarize_p4_fits.R set=main|fresh
# Output: results/csda_p4_fits_<set>.md|.csv
args <- commandArgs(trailingOnly = TRUE); set <- NA_character_; IN <- "results/raw/csda_p4_fits"; RES <- "results"
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "set") set <- kv[2]
  if (kv[1] == "test") { IN <- kv[2]; RES <- kv[2] } }   # test=<dir>: read and write <dir> (test outputs)
stopifnot(set %in% c("main", "fresh"))
f <- if (set == "main") c(list.files("results/raw/csda_p3_fits", "^main_.*_series\\.rds$", full.names = TRUE), list.files(IN, "^main_.*_hybrid\\.rds$", full.names = TRUE)) else
  list.files(IN, "^fresh_.*_(series|hybrid)\\.rds$", full.names = TRUE)
V <- lapply(f, readRDS); names(V) <- basename(f)
ids <- unique(vapply(V, `[[`, "", "id"))
get <- function(id, mode) { k <- which(vapply(V, function(v) identical(v$id, id) && identical(v$mode, mode), TRUE)); if (length(k)) V[[k[1]]] else NULL }
nz <- function(x, d = NA) if (is.null(x)) d else x
row_of <- function(id) {
  S <- get(id, "series"); H <- get(id, "hybrid"); okS <- isTRUE(S$ok); okH <- isTRUE(H$ok)
  r <- data.frame(id = id, gen = nz(S$gen, nz(H$gen)), s = nz(S$s, nz(H$s)), r = nz(S$r, nz(H$r)), job = nz(S$job, nz(H$job)),
                  ok_S = okS, ok_H = okH, why_S = if (okS) NA_character_ else as.character(nz(S$why, "missing")),
                  why_H = if (okH) NA_character_ else as.character(nz(H$why, "missing")), secs_S = nz(S$secs), secs_H = nz(H$secs),
                  key_S = as.character(nz(S$key)), key_H = as.character(nz(H$key)), index_S = nz(S$index), index_H = nz(H$index),
                  phi_S = nz(S$phi), phi_H = nz(H$phi), d_coef = NA_real_, d_bic = NA_real_, bic_gap = NA_real_, d_path = NA_real_,
                  stringsAsFactors = FALSE)
  if (okS && okH) {
    if (is.numeric(S$chosen) && is.numeric(H$chosen) && length(S$chosen) == length(H$chosen)) r$d_coef <- max(abs(S$chosen - H$chosen))
    bS <- S$path$bic; bH <- H$path$bic
    if (length(bS) == length(bH)) { r$d_bic <- abs(bS[S$index] - bH[H$index])
      o <- bS[-S$index]; o <- o[is.finite(o)]; if (length(o)) r$bic_gap <- min(o) - bS[S$index] }
    if (!is.null(S$pars) && !is.null(H$pars) && all(dim(S$pars) == dim(H$pars))) { d <- abs(S$pars - H$pars); if (any(is.finite(d))) r$d_path <- max(d, na.rm = TRUE) }
  }
  r
}
D <- do.call(rbind, lapply(ids, row_of))
both <- D$ok_S & D$ok_H
D$same_index <- ifelse(both, D$index_S == D$index_H, NA); D$same_key <- ifelse(both, D$key_S == D$key_H, NA)
D$pass <- ifelse(both, D$same_index & D$same_key & is.finite(D$d_coef) & D$d_coef <= 1e-5 & is.finite(D$d_bic) & D$d_bic <= 1e-3, NA)
D$class <- ifelse(both, ifelse(D$pass, "both finished, within", "both finished, OUTSIDE"),
           ifelse(!D$ok_S & !D$ok_H & D$why_S == D$why_H, "both failed, same reason",
           ifelse((D$why_S %in% "time limit" & D$ok_H) | (D$why_H %in% "time limit" & D$ok_S), "one at the time limit only", "status differs")))
# main study's saved groups (gen M)
D$main_key <- NA_character_
if (set == "main") for (i in which(D$gen == "M")) { g <- file.path("results/raw/mzicmp2_main_gl", sprintf("s%d_r%04d_%s.rds", D$s[i], D$r[i], D$job[i]))
  if (file.exists(g)) { v <- readRDS(g); if (isTRUE(v$ok)) D$main_key[i] <- as.character(v$key) } }
if (set == "slow") { D$p1_secs <- vapply(seq_len(nrow(D)), function(i) {
  g <- if (D$gen[i] == "V") sprintf("c_s%d_r%04d_grBAR_true_original.rds", D$s[i], D$r[i]) else sprintf("b_s%d_r%04d_%s.rds", D$s[i], D$r[i], D$job[i])
  readRDS(file.path("results/raw/csda_p1_profile", g))$secs }, 0); D$ratio <- ifelse(D$ok_S & D$ok_H, D$secs_S / D$secs_H, NA) }
write.csv(D[order(D$gen, D$job, D$s, D$r), ], file.path(RES, sprintf("csda_p4_fits_%s.csv", set)), row.names = FALSE)

f1 <- function(v) { v <- v[is.finite(v)]; if (length(v)) formatC(max(v), format = "e", digits = 1) else "-" }
q <- function(v) { v <- v[is.finite(v)]; if (length(v)) sprintf("%.2f [%.2f, %.2f]", median(v), quantile(v, 0.25), quantile(v, 0.75)) else "-" }
verdict <- !any(D$class %in% c("both finished, OUTSIDE", "status differs"))
tab <- function(x) { t <- table(x); paste(sprintf("%s %d", names(t), as.integer(t)), collapse = "; ") }
md <- c(sprintf("# Amendment P4-1 fits, set %s: series against hybrid (%s) (notes/CSDA_PHASE1_SPEC.md)", set, if (set == "main") "Stage P3 series runs against the reruns with H'" else "both with the amended code, new data"), "",
  sprintf("Pairs: %d. %s.", nrow(D), tab(D$class)), "",
  sprintf("Estimator unchanged (P3-3 rules, every pair): %s.", if (verdict) "PASS" else "FAIL"), "",
  sprintf("Where both finished (%d): same chosen lambda %d, same groups %d; largest coefficient or tau difference at the chosen lambda %s (threshold 1e-5); largest BIC difference %s (threshold 1e-3); smallest gap to the second-best BIC %s; largest coefficient difference along the whole path %s.",
          sum(both), sum(D$same_index, na.rm = TRUE), sum(D$same_key, na.rm = TRUE), f1(D$d_coef), f1(D$d_bic),
          { g <- D$bic_gap[is.finite(D$bic_gap)]; if (length(g)) formatC(min(g), format = "g", digits = 3) else "-" }, f1(D$d_path)), "",
  "| data | job | pairs | both finished | within | largest coef diff | largest BIC diff | failures series | failures hybrid |", "|---|---|---|---|---|---|---|---|---|",
  unlist(lapply(sort(unique(D$gen)), function(g) vapply(sort(unique(D$job[D$gen == g])), function(j) { x <- D[D$gen == g & D$job == j, ]
    sprintf("| %s | %s | %d | %d | %d | %s | %s | %d | %d |", g, j, nrow(x), sum(x$ok_S & x$ok_H), sum(x$pass %in% TRUE), f1(x$d_coef), f1(x$d_bic), sum(!x$ok_S), sum(!x$ok_H)) }, ""))), "")
if (any(!D$ok_S | !D$ok_H)) md <- c(md, sprintf("Failures by reason: series: %s. Hybrid: %s.", if (any(!D$ok_S)) tab(D$why_S[!D$ok_S]) else "none",
                                                if (any(!D$ok_H)) tab(D$why_H[!D$ok_H]) else "none"), "")
if (set == "main") { m <- D[D$gen == "M" & D$ok_S & !is.na(D$main_key), ]
  md <- c(md, sprintf("Series runs on Part M data reproducing the main study's saved groups: %d of %d.", sum(m$key_S == m$main_key), nrow(m)), "") }
if (set == "slow") { x <- D[is.finite(D$ratio), ]
  md <- c(md, sprintf("Time (P3-5): series against hybrid on %d fits finished in both; ratio series / hybrid median %s, range %.1f to %.1f; total series %.0f s, hybrid %.0f s.",
                      nrow(x), q(x$ratio), if (nrow(x)) min(x$ratio) else NA, if (nrow(x)) max(x$ratio) else NA, sum(x$secs_S), sum(x$secs_H)), "",
    "| fit | Stage P1 (series, profiler), s | series, s | hybrid, s | ratio | same groups |", "|---|---|---|---|---|---|",
    sprintf("| %s | %.0f | %s | %s | %s | %s |", D$id, D$p1_secs, ifelse(D$ok_S, sprintf("%.0f", D$secs_S), D$why_S), ifelse(D$ok_H, sprintf("%.0f", D$secs_H), D$why_H),
            ifelse(is.finite(D$ratio), sprintf("%.1f", D$ratio), "-"), ifelse(is.na(D$same_key), "-", ifelse(D$same_key, "yes", "NO"))), "") }
bad <- D[D$class %in% c("both finished, OUTSIDE", "status differs", "one at the time limit only"), ]
if (nrow(bad)) md <- c(md, "Pairs outside the rules or not compared:", sprintf("- %s: %s; index %s / %s; groups {%s} / {%s}; coef diff %s; BIC diff %s; series %s, hybrid %s",
  bad$id, bad$class, bad$index_S, bad$index_H, bad$key_S, bad$key_H, formatC(bad$d_coef, format = "e", digits = 1), formatC(bad$d_bic, format = "e", digits = 1),
  ifelse(bad$ok_S, "ok", bad$why_S), ifelse(bad$ok_H, "ok", bad$why_H)))
writeLines(md, file.path(RES, sprintf("csda_p4_fits_%s.md", set))); cat(md, sep = "\n")
