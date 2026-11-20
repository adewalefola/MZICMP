# Rerun with H' (Amendment P4-1, notes/CSDA_PHASE1_SPEC.md) for the numbers quoted in Section 3 of the paper: this file is
# code/scripts/check_p2_datasets.R with only the output names changed (csda_p4_p2datasets.*); the Stage P2 outputs stay as
# they are. Written 2026-11-20, before its run.
# Data-set check of the Stage P2 hybrid (notes/CSDA_PHASE1_SPEC.md, Amendment P2-2): for settings 1..10 and data sets
# r = 1..10 of the main study (Part M seeds, strength "half"), at the true parameters and at four shifted ones (count
# intercept +2, +5; phi = -6, 3), the log-likelihood, score and observed information with the hybrid (frozen region
# table) against the series. Target: within 1e-10 relative (log-likelihood: |difference| / |series|; score and
# information: largest absolute difference over the largest absolute entry of the series).
# Usage, from the repository root: Rscript code/scripts/check_p2_datasets.R [cores=12]
suppressPackageStartupMessages({ library(MASS); library(parallel) })
for (f in c("zicmp.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_hybrid.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); cores <- 12
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "cores") cores <- as.integer(kv[2]) }
genM <- mz2_generate                                                    # Part M seeds, as run_csda_p1_profile.R
environment(genM) <- list2env(list(mz2_seed_x = function(s, r, strength) 2027100000 + 10000 * s + r,
                                   mz2_seed_y = function(s, r, strength) 2027100000 + 10000 * s + r + 5000), parent = globalenv())
REG <- "results/csda_p2_regions.csv"; hash <- hyb_load(REG); HYB$M_saved <- HYB$M
cases <- expand.grid(s = 1:10, r = 1:10, shift = c("truth", "b0+2", "b0+5", "phi=-6", "phi=3"), stringsAsFactors = FALSE)
one <- function(k) { cs <- cases[k, ]; d <- genM(cs$s, cs$r, "half"); X <- d$X; y <- d$y; p <- ncol(X); par <- d$truth
  if (cs$shift == "b0+2") par[1] <- par[1] + 2; if (cs$shift == "b0+5") par[1] <- par[1] + 5
  if (cs$shift == "phi=-6") par[p + 2] <- -6; if (cs$shift == "phi=3") par[p + 2] <- 3
  ev <- function() { u <- mz2_parts(par, X, X, y); list(ll = mz2_loglik_parts(u, y), sc = mz2_score_parts(u, X, X, y), H = mz2_hessian_parts(u, X, X, y),
                                                         nG = sum(attr(u$t, "useG"))) }
  HYB$M <- NULL; t0 <- proc.time()[[3]]; S <- tryCatch(ev(), error = function(e) conditionMessage(e)); tS <- proc.time()[[3]] - t0
  HYB$M <- HYB$M_saved; t0 <- proc.time()[[3]]; H <- tryCatch(ev(), error = function(e) conditionMessage(e)); tH <- proc.time()[[3]] - t0
  base <- data.frame(s = cs$s, r = cs$r, case = cs$shift, n = length(y), secs_S = tS, secs_H = tH, stringsAsFactors = FALSE)
  if (is.character(S) || is.character(H)) return(cbind(base, status = paste("S:", if (is.character(S)) S else "ok", "/ H:", if (is.character(H)) H else "ok"),
                                                         nG = NA, ll = NA, score = NA, info = NA))
  cbind(base, status = "ok", nG = H$nG, ll = abs(H$ll - S$ll) / abs(S$ll), score = max(abs(H$sc - S$sc)) / max(abs(S$sc)),
        info = max(abs(H$H - S$H)) / max(abs(S$H))) }
R <- do.call(rbind, mclapply(seq_len(nrow(cases)), one, mc.cores = cores, mc.preschedule = FALSE))
write.csv(R, "results/csda_p4_p2datasets.csv", row.names = FALSE)
ok <- R[R$status == "ok", ]; pass <- ok$ll <= 1e-10 & ok$score <= 1e-10 & ok$info <= 1e-10
f2 <- function(v) formatC(v, format = "e", digits = 1)
md <- c("# Stage P2 data-set check: hybrid against series (notes/CSDA_PHASE1_SPEC.md, Amendment P2-2)", "",
  sprintf("Region table: %s (sha256 %s). Cases: %d; evaluated by both: %d; not evaluated: %d.", REG, hash, nrow(R), nrow(ok), nrow(R) - nrow(ok)), "",
  sprintf("Within 1e-10 for log-likelihood, score and information: %d of %d. Largest errors: log-likelihood %s, score %s, information %s.",
          sum(pass), nrow(ok), f2(max(ok$ll)), f2(max(ok$score)), f2(max(ok$info))), "",
  sprintf("Observations evaluated with G: %d of %d (%.1f%%).", sum(ok$nG), sum(ok$n), 100 * sum(ok$nG) / sum(ok$n)), "",
  "| case | data sets | G share | largest log-lik error | largest score error | largest information error | time S (s, sum) | time H (s, sum) |", "|---|---|---|---|---|---|---|---|",
  vapply(unique(ok$case), function(cs) { x <- ok[ok$case == cs, ]
    sprintf("| %s | %d | %.3f | %s | %s | %s | %.1f | %.1f |", cs, nrow(x), sum(x$nG) / sum(x$n), f2(max(x$ll)), f2(max(x$score)), f2(max(x$info)), sum(x$secs_S), sum(x$secs_H)) }, ""),
  "", if (nrow(R) > nrow(ok)) c("Not evaluated:", paste0("- s", R$s[R$status != "ok"], " r", R$r[R$status != "ok"], " ", R$case[R$status != "ok"], ": ", R$status[R$status != "ok"])) else "All cases evaluated.")
writeLines(md, "results/csda_p4_p2datasets.md"); cat("Wrote results/csda_p4_p2datasets.md and .csv\n")
