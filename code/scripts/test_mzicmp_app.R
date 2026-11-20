# Test of code/R/mzicmp_app.R (notes/CSDA_APPLICATION_SPEC.md, Section 2): with every group of size 8, mzicmp_glasso_fixed
# gives exactly the computation of run_method (code/scripts/run_mzicmp2_validate.R) for gLasso and gALasso_R, with the
# ridge start mzl_ridge_fixed, on Stage G3 data s1 r1 (seed base 2028100000) at group BAR's tau-hat from Stage G3, with
# the series and with H'. Pass: identical chosen index, groups and path (coefficients and BIC, bit for bit). Also runs
# mzicmp_refit on the chosen groups (reported only).
# Usage, from the repository root: Rscript code/scripts/test_mzicmp_app.R
suppressPackageStartupMessages({ library(MASS); library(parallel) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R", "mzicmp2.R",
            "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R", "mzicmp2_hybrid.R",
            "mzicmp_fit.R", "mzicmp_app.R")) source(file.path("code/R", f))
defs <- function(file, names) { env <- new.env(parent = globalenv())
  for (e in parse(file)) { t <- paste(deparse(e), collapse = " "); nm <- sub("^`?([A-Za-z_.0-9]+)`? <- .*$", "\\1", t)
    if (grepl("^[A-Za-z_.0-9]+ <- ", t) && nm %in% names) eval(e, envir = env) }
  stopifnot(all(names %in% ls(env))); env }
CAP <- new.env(); orig_gl <- mz2_glasso_path
envV <- defs("code/scripts/run_mzicmp2_validate.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_method"))
envV$GROUPS <- MZ_GROUPS; envV$K <- 5; envV$ACTIVE <- c(1, 2)
gen <- mz2_generate
environment(gen) <- list2env(list(mz2_seed_x = function(s, r, strength) 2028100000 + 10000 * s + r,
                                  mz2_seed_y = function(s, r, strength) 2028100000 + 10000 * s + r + 5000), parent = globalenv())
d <- gen(1, 1, "half"); X <- d$X; y <- d$y; p <- ncol(X); n <- length(y)
tau <- readRDS("results/raw/mzicmp2_g3fresh/s1_r0001_grBAR_free.rds")$phi
cases <- expand.grid(m = c("gLasso", "gALasso_R"), hybrid = c(FALSE, TRUE), stringsAsFactors = FALSE)
one <- function(k) { cs <- cases[k, ]
  if (cs$hybrid) hyb_load("results/csda_p2_regions.csv") else HYB$M <- NULL
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp_r <- grbar_layout(MZ_GROUPS)[-(p + 2)]; LAMS <- 10^seq(-2, log10(10 * n), length.out = 50)
  ridge <- tryCatch(mzl_ridge_fixed(X, X, y, lik, tau, xi = 10), error = function(e) list(converged = FALSE))
  assign("mz2_glasso_path", function(...) { P <- orig_gl(...); CAP$P <- P; P }, envir = globalenv())
  old <- envV$run_method(cs$m, tau, lik, X, y, grp_r, LAMS, n, ridge); Pold <- do.call(rbind, lapply(CAP$P, `[[`, "par"))
  assign("mz2_glasso_path", orig_gl, envir = globalenv())
  new <- mzicmp_glasso_fixed(X, y, MZ_GROUPS, tau, adaptive = cs$m == "gALasso_R", hybrid = cs$hybrid)
  ref <- if (isTRUE(new$ok)) mzicmp_refit(X, y, MZ_GROUPS, new$groups, hybrid = cs$hybrid) else NULL
  data.frame(method = cs$m, evaluator = if (cs$hybrid) "hybrid" else "series", ok = isTRUE(old$ok) && isTRUE(new$ok),
             same_index = identical(old$index, new$index), same_key = identical(as.character(old$key), new$key),
             same_path_par = identical(Pold, new$pars), same_path_bic = identical(old$path$bic, new$path$bic),
             key = new$key, index = new$index, refit_ok = isTRUE(ref$ok), refit_tau = if (isTRUE(ref$ok)) ref$tau else NA,
             refit_bic = if (isTRUE(ref$ok)) ref$bic else NA, stringsAsFactors = FALSE) }
D <- do.call(rbind, lapply(seq_len(nrow(cases)), one))
D$pass <- D$ok & D$same_index & D$same_key & D$same_path_par & D$same_path_bic
print(D, digits = 6); cat("\nTest:", if (all(D$pass)) "PASS" else "FAIL", "\n")
