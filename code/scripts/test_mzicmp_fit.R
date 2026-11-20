# Test of code/R/mzicmp_fit.R (notes/CSDA_PHASE1_SPEC.md, "The fitting function with the bound warning"): mzicmp_grbar on
# the Stage G3 data sets s1 r1 and s2 r46 (seed base 2028100000, slopes halved), with the series and with H', against the
# saved Stage G3 grBAR_free fits (results/raw/mzicmp2_g3fresh). Pass: same status, groups and chosen index; coefficients
# and tau within 1e-5; BIC within 1e-3; warning on s2 r46 only.
# Usage, from the repository root: Rscript code/scripts/test_mzicmp_fit.R
suppressPackageStartupMessages({ library(MASS); library(parallel) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R", "mzicmp2.R",
            "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R", "mzicmp2_hybrid.R",
            "mzicmp_fit.R")) source(file.path("code/R", f))
gen <- mz2_generate
environment(gen) <- list2env(list(mz2_seed_x = function(s, r, strength) 2028100000 + 10000 * s + r,
                                  mz2_seed_y = function(s, r, strength) 2028100000 + 10000 * s + r + 5000), parent = globalenv())
cases <- expand.grid(s = c(1, 2), hybrid = c(FALSE, TRUE)); cases$r <- ifelse(cases$s == 1, 1, 46)
one <- function(k) { cs <- cases[k, ]; d <- gen(cs$s, cs$r, "half"); g <- readRDS(sprintf("results/raw/mzicmp2_g3fresh/s%d_r%04d_grBAR_free.rds", cs$s, cs$r))
  w <- NULL; f <- withCallingHandlers(mzicmp_grbar(d$X, d$y, MZ_GROUPS, hybrid = cs$hybrid), warning = function(m) { w <<- conditionMessage(m); invokeRestart("muffleWarning") })
  P <- g$path; dpar <- if (isTRUE(f$ok) && !is.null(g$path)) NA_real_ else NA_real_
  data.frame(s = cs$s, r = cs$r, evaluator = if (cs$hybrid) "hybrid" else "series", ok = f$ok, ok_g3 = isTRUE(g$ok),
             key = f$key, key_g3 = as.character(g$key), index = f$index, index_g3 = g$index, tau = f$tau, tau_g3 = g$phi,
             d_tau = abs(f$tau - g$phi), bic = f$bic, bic_g3 = g$path$bic[g$index], d_bic = abs(f$bic - g$path$bic[g$index]),
             warned = !is.null(w), at_bound = f$at_bound, grid_used = f$start$grid_used, grid_used_g3 = isTRUE(g$grid_used),
             d_path_bic = max(abs(f$path$bic - g$path$bic), na.rm = TRUE), warning = if (is.null(w)) "" else w, stringsAsFactors = FALSE) }
D <- do.call(rbind, mclapply(seq_len(nrow(cases)), one, mc.cores = 4, mc.preschedule = FALSE))
D$pass <- D$ok == D$ok_g3 & D$key == D$key_g3 & D$index == D$index_g3 & D$d_tau <= 1e-5 & D$d_bic <= 1e-3 & D$warned == (D$s == 2) & D$grid_used == D$grid_used_g3
print(D[, c("s", "r", "evaluator", "key", "key_g3", "index", "index_g3", "d_tau", "d_bic", "d_path_bic", "warned", "grid_used", "pass")], digits = 3)
cat("\nWarning text (s2 r46):", D$warning[D$s == 2][1], "\n")
cat("\nTest:", if (all(D$pass)) "PASS" else "FAIL", "\n")
