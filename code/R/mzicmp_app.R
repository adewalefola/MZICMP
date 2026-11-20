# Helpers for the application of the paper (notes/CSDA_APPLICATION_SPEC.md). Source after code/R/mzicmp_fit.R; no
# existing function is changed. The same covariates enter the mean part and the zero part; groups labels the columns.
#
# mzicmp_glasso_fixed(X, y, groups, tau, adaptive): the group LASSO (adaptive = FALSE) or the adaptive group LASSO with
#   tau = log nu fixed, as run_method of code/scripts/run_mzicmp2_validate.R (gLasso, gALasso_R) with the ridge start of
#   code/R/mzicmp2_ridgefallback.R, but with omega_g = sqrt(p_g) taken from the groups instead of sqrt(8). With every
#   group of size 8 it is the old computation.
# mzicmp_refit(X, y, groups, sel): the unpenalized MZICMP fit of the selected groups (sel$count, sel$zero), tau
#   estimated, by the step-limited Newton method of the ridge start with xi = 0 (mzw_ridge: tau and every linear
#   predictor move by at most one unit per step; a tau beyond [-6, 3] is set to the bound and the coefficients refitted);
#   standard errors from the inverse observed information when it is positive definite.
# mzicmp_mean(par, X): the predicted marginal mean v = exp(beta0 + x beta).
mzicmp_set_evaluator <- function(hybrid, region_file = "results/csda_p2_regions.csv") {
  if (hybrid) { if (is.null(HYB$M) || !identical(HYB$file, region_file)) hyb_load(region_file) } else HYB$M <- NULL
}
mzicmp_glasso_fixed <- function(X, y, groups, tau, adaptive = FALSE, hybrid = TRUE, region_file = "results/csda_p2_regions.csv") {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X); K <- max(groups)
  old_M <- HYB$M; on.exit(HYB$M <- old_M, add = TRUE); mzicmp_set_evaluator(hybrid, region_file)
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp_r <- grbar_layout(groups)[-(p + 2)]; likr <- mz2_fix_phi(lik, tau, p)
  sizes <- c(tabulate(groups, K), tabulate(groups, K))
  fail <- function(why) list(ok = FALSE, why = why)
  if (adaptive) {
    ridge <- tryCatch(mzl_ridge_fixed(X, X, y, lik, tau, xi = 10), error = function(e) list(converged = FALSE))
    if (!isTRUE(ridge$converged)) return(fail("ridge fit at fixed phi not converged"))
    nr <- vapply(seq_len(max(grp_r)), function(g) sqrt(sum(ridge$theta[grp_r == g]^2)), 0)
    if (any(!is.finite(nr)) || any(nr <= 0)) return(fail("start group norm not finite and positive"))
    w <- sqrt(sizes) / nr
  } else w <- sqrt(sizes)
  nf <- mz2_null_fixed(lik, y, p, tau); if (!isTRUE(nf$converged)) return(fail("null fit at fixed phi not converged"))
  P <- mz2_glasso_path(likr, grp_r, nf$par[-(p + 2)], w, n)
  path <- data.frame(lambda = vapply(P, `[[`, 0, "lambda"), converged = vapply(P, function(z) isTRUE(z$converged), TRUE),
                     finite = vapply(P, function(z) isTRUE(z$finite), TRUE), bic = vapply(P, function(z) as.numeric(z$bic), 0),
                     k = vapply(P, function(z) as.numeric(z$k), 0))
  i <- mz2_choose(P); if (is.na(i)) return(c(fail("no converged fit on the grid"), list(path = path)))
  par <- mz2_full(P[[i]]$par, tau, p)
  sel <- list(count = sort(unique(groups[par[1 + seq_len(p)] != 0])), zero = sort(unique(groups[par[p + 3 + seq_len(p)] != 0])))
  list(ok = TRUE, why = NA_character_, par = par, tau = tau, groups = sel, key = support_key(par[1 + seq_len(p)], par[p + 3 + seq_len(p)], groups),
       index = i, lambda = P[[i]]$lambda, bic = P[[i]]$bic, weights = w, path = path, pars = do.call(rbind, lapply(P, `[[`, "par")))
}
mzicmp_refit <- function(X, y, groups, sel, hybrid = TRUE, region_file = "results/csda_p2_regions.csv") {
  X <- as.matrix(X); n <- nrow(X)
  old_M <- HYB$M; on.exit(HYB$M <- old_M, add = TRUE); mzicmp_set_evaluator(hybrid, region_file)
  cx <- which(groups %in% sel$count); cz <- which(groups %in% sel$zero)
  Xc <- X[, cx, drop = FALSE]; Zc <- X[, cz, drop = FALSE]; p <- ncol(Xc); q <- ncol(Zc)
  lik <- mz2_guard(mz2_lik(Xc, Zc, y), Xc, Zc)
  f <- mzw_ridge(Xc, Zc, y, lik, xi = 0)
  if (!isTRUE(f$converged)) return(list(ok = FALSE, why = f$why))
  par <- f$par; ll <- lik$ll(par); H <- -lik$hess(par); H <- (H + t(H)) / 2
  ev <- tryCatch(min(eigen(H, symmetric = TRUE, only.values = TRUE)$values), error = function(e) NA_real_)
  se <- if (is.finite(ev) && ev > 0) sqrt(diag(solve(H))) else rep(NA_real_, length(par))
  nm <- c("(count) intercept", paste0("(count) ", colnames(X)[cx]), "tau", "(zero) intercept", paste0("(zero) ", colnames(X)[cz]))
  k <- p + q
  list(ok = TRUE, why = NA_character_, par = setNames(par, nm), se = setNames(se, nm), tau = par[p + 2], ll = ll,
       bic = -2 * ll + log(n) * k, k = k, projected = isTRUE(f$projected), min_eigen = ev, cx = cx, cz = cz)
}
mzicmp_mean <- function(par, X) { p <- ncol(X); exp(par[1] + drop(as.matrix(X) %*% par[1 + seq_len(p)])) }
