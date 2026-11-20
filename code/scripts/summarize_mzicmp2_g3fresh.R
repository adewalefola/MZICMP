# Summary and verdict of Stage G3 (notes/CSDA_PHASE1_SPEC.md), written before the G3 run.
# Rules (set in the spec): the grid start is validated if grBAR_free fails in at most 5% of data sets in every setting
# and, over the data sets where it used the grid start, grBAR_free's mean MCC (failures as 0) is at most 0.05 below
# grBAR_true's. A grBAR_free fit stopped by the time limit has no grid flag; such data sets count as failures in the
# first rule and are listed, but cannot enter the second.
# Usage, from the repository root: Rscript code/scripts/summarize_mzicmp2_g3fresh.R [indir=results/raw/mzicmp2_g3fresh]
#   [out=results/mzicmp2_g3fresh] [expect=800]
# Output: <out>.md, <out>.csv (one row per fit), <out>_rules.csv
args <- commandArgs(trailingOnly = TRUE); indir <- "results/raw/mzicmp2_g3fresh"; out <- "results/mzicmp2_g3fresh"; expect <- 800
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "indir") indir <- kv[2]; if (kv[1] == "out") out <- kv[2]; if (kv[1] == "expect") expect <- as.integer(kv[2]) }
NU <- c(0.5, 0.5, 0.5, 0.5, 2, 2, 2, 2); RHO <- c(0, 0, 0.8, 0.8, 0, 0, 0.8, 0.8)
JOBS <- c("grBAR_free", "gLasso_bar", "gALasso_bar", "grBAR_true")
grp_of <- function(key) if (is.na(key) || !nzchar(key)) integer(0) else as.integer(strsplit(key, ",")[[1]])
f <- list.files(indir, pattern = "^s[0-9]+_r[0-9]+_.*\\.rds$", full.names = TRUE)
D <- do.call(rbind, lapply(f, function(x) { v <- readRDS(x); m <- regmatches(basename(x), regexec("^s([0-9]+)_r([0-9]+)_(.*)\\.rds$", basename(x)))[[1]]
  s <- as.integer(m[2]); ok <- isTRUE(v$ok); g <- if (ok) grp_of(v$key) else integer(0)
  data.frame(s = s, r = as.integer(m[3]), job = m[4], nu = NU[s], rho = RHO[s], ok = ok, why = if (ok) NA_character_ else as.character(v$why),
    grid_used = if (is.null(v$grid_used)) NA else as.logical(v$grid_used), fallback_used = if (is.null(v$fallback_used)) NA else isTRUE(v$fallback_used),
    phi = if (is.null(v$phi)) NA_real_ else as.numeric(v$phi), bound = if (m[4] == "grBAR_free" && ok) isTRUE(v$bound) else NA,
    key = if (ok) v$key else NA_character_, mcc = if (ok) v$measures[["mcc"]] else 0, count_mcc = if (ok) v$measures[["count_mcc"]] else 0,
    zero_mcc = if (ok) v$measures[["zero_mcc"]] else 0, count_true = if (ok) sum(1:2 %in% g) else NA_integer_,
    count_wrong = if (ok) sum(g %in% 3:5) else NA_integer_, zero_true = if (ok) sum(6:7 %in% g) else NA_integer_,
    empty = ok && length(g) == 0, secs = if (is.null(v$secs)) NA_real_ else v$secs, stringsAsFactors = FALSE) }))
D <- D[order(D$s, D$r, match(D$job, JOBS)), ]; write.csv(D, paste0(out, ".csv"), row.names = FALSE)
G <- D[D$job == "grBAR_free", ]; nG <- nrow(G)

# rule 1: grBAR_free failures per setting
fs <- tapply(!G$ok, G$s, mean); r1 <- max(fs) <= 0.05
# rule 2: on the grid-start data sets, grBAR_free minus grBAR_true, mean MCC with failures as 0
gs <- G[G$grid_used %in% TRUE, c("s", "r")]
T <- D[D$job == "grBAR_true", c("s", "r", "ok", "mcc")]; P <- merge(merge(gs, G[, c("s", "r", "ok", "mcc")]), T, by = c("s", "r"), suffixes = c(".free", ".true"))
missing_true <- nrow(gs) - nrow(P)
d2 <- if (nrow(P)) mean(P$mcc.free) - mean(P$mcc.true) else NA_real_; r2 <- is.finite(d2) && d2 >= -0.05
verdict <- if (nG < expect || missing_true > 0) "INCOMPLETE" else if (r1 && r2) "VALIDATED" else "NOT VALIDATED"
R <- data.frame(rule = c("grBAR_free failures at most 5% in every setting", "grid-start data sets: grBAR_free minus grBAR_true, mean MCC (failures as 0) at least -0.05"),
                value = c(max(fs), d2), pass = c(r1, r2), stringsAsFactors = FALSE)
write.csv(R, paste0(out, "_rules.csv"), row.names = FALSE)

f3 <- function(v) ifelse(is.na(v), "-", sprintf("%.3f", v)); tl <- G[!G$ok & G$why %in% "time limit", ]
byset <- do.call(rbind, lapply(sort(unique(D$s)), function(s) { x <- D[D$s == s, ]; g <- x[x$job == "grBAR_free", ]
  data.frame(s = s, nu = NU[s], rho = RHO[s], data_sets = nrow(g), grid_used = sum(g$grid_used %in% TRUE),
    free_fail = mean(!g$ok), glasso_fail = mean(!x$ok[x$job == "gLasso_bar"]), galasso_fail = mean(!x$ok[x$job == "gALasso_bar"]),
    galasso_fallback = sum(x$fallback_used[x$job == "gALasso_bar"] %in% TRUE),
    mcc_free = mean(g$mcc), mcc_glasso = mean(x$mcc[x$job == "gLasso_bar"]), mcc_galasso = mean(x$mcc[x$job == "gALasso_bar"])) }))
gu <- G[G$grid_used %in% TRUE, ]; gu_ok <- gu[gu$ok, ]
why_tab <- function(j) { z <- D$why[D$job == j & !D$ok]; if (length(z)) paste(names(table(z)), table(z), collapse = "; ") else "none" }
md <- c("# Stage G3 summary: the grid start on fresh data (notes/CSDA_PHASE1_SPEC.md)", "",
  sprintf("Data sets with a grBAR_free result: %d of %d expected. Verdict (rules set in the spec): **%s**.", nG, expect, verdict), "",
  "| rule | value | pass |", "|---|---|---|", sprintf("| %s | %s | %s |", R$rule, f3(R$value), ifelse(R$pass, "yes", "NO")), "",
  sprintf("grBAR_free stopped by the time limit (no grid flag, counted as failures in rule 1): %s.", if (nrow(tl)) paste(sprintf("s%d r%d", tl$s, tl$r), collapse = ", ") else "none"),
  sprintf("Grid-start data sets: %d; grBAR_true missing on %d of them.", nrow(gs), missing_true), "",
  "## Where the grid start was used (descriptive)", "",
  sprintf("grBAR_free finished on %d of %d; phi_hat at a bound in %d; empty model in %d; both true count groups %d, one %d, none %d; a wrong count group in %d. Paired mean MCC (failures as 0): grBAR_free %s, grBAR_true %s.",
          nrow(gu_ok), nrow(gu), sum(gu_ok$bound), sum(gu_ok$empty), sum(gu_ok$count_true == 2), sum(gu_ok$count_true == 1), sum(gu_ok$count_true == 0),
          sum(gu_ok$count_wrong > 0), f3(if (nrow(P)) mean(P$mcc.free) else NA), f3(if (nrow(P)) mean(P$mcc.true) else NA)), "",
  "## By setting (descriptive; failure shares and mean MCC with failures as 0)", "",
  "| s | nu | rho | data sets | grid used | fail grBAR_free | fail gLasso | fail gALasso | gALasso ridge fallback | MCC grBAR_free | MCC gLasso | MCC gALasso |",
  "|---|---|---|---|---|---|---|---|---|---|---|---|",
  sprintf("| %d | %g | %g | %d | %d | %s | %s | %s | %d | %s | %s | %s |", byset$s, byset$nu, byset$rho, byset$data_sets, byset$grid_used, f3(byset$free_fail),
          f3(byset$glasso_fail), f3(byset$galasso_fail), byset$galasso_fallback, f3(byset$mcc_free), f3(byset$mcc_glasso), f3(byset$mcc_galasso)), "",
  "## Failures by reason", "", sprintf("- %s: %s", JOBS, vapply(JOBS, why_tab, "")))
writeLines(md, paste0(out, ".md")); cat("Wrote", paste0(out, c(".md", ".csv", "_rules.csv")), "\n"); cat("Verdict:", verdict, "\n")
