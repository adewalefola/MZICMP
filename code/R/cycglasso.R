# Group lasso by the cyclic scheme of group cycBAR (notes/MZICMP_SPEC.md, Section 3): maximize
# l(theta) - lambda sum_g w_g ||theta_g||. Needs code/R/cycbar.R (pd_shift) and grbar.R (grbar_layout).

# Exact maximizer of b'theta - (1/2) theta' H theta - kappa ||theta|| for a positive definite block H: zero if
# ||b|| <= kappa, otherwise theta = V diag(1 / (e_k + kappa / r)) c, r > 0 the unique root of
# sum c_k^2 / (e_k r + kappa)^2 = 1 (decreasing in r).
glasso_block <- function(Hgg, b, kappa) {
  if (sqrt(sum(b^2)) <= kappa) return(list(theta = rep(0, length(b)), zero = TRUE))
  Hgg <- (Hgg + t(Hgg)) / 2
  ee <- eigen(Hgg, symmetric = TRUE); e <- ee$values; V <- ee$vectors
  if (any(e <= 0)) stop("block not positive definite")
  cc <- drop(crossprod(V, b)); c2 <- cc^2
  F <- function(r) sum(c2 / (e * r + kappa)^2) - 1
  hi <- sqrt(sum(c2)) / min(e)                                 # F(hi) <= 0
  r <- uniroot(F, c(0, hi), tol = 1e-14 * hi)$root
  list(theta = drop(V %*% (cc / (e + kappa / r))), zero = FALSE, r = r)
}

cycglasso_sweep <- function(th, old, H, sc, grp, kap, clamp = identity) {
  gq <- function(t) drop(sc - H %*% (t - old))
  iU <- which(grp == 0)
  if (length(iU)) { g <- gq(th); th[iU] <- th[iU] + drop(solve(H[iU, iU, drop = FALSE], g[iU])); th <- clamp(th) }
  for (gg in seq_len(max(grp))) {
    idx <- which(grp == gg); g <- gq(th)
    b <- drop(H[idx, idx, drop = FALSE] %*% th[idx]) + g[idx]
    th[idx] <- glasso_block(H[idx, idx, drop = FALSE], b, kap[gg])$theta
  }
  th
}

# One lambda; kap = lambda * w (one entry per group). Block-wise positive definite shift as Amendment 1 of
# notes/CYCBAR_SPEC.md. clamp: optional projection after the unpenalized update (Amendment 3 of notes/MZICMP_SPEC.md:
# phi kept in [-6, 3]); the default leaves the parameters unchanged.
cycglasso_one <- function(lik, grp, theta0, kap, tol = 1e-6, max_sweeps = 500, clamp = identity) {
  th <- clamp(theta0); shifted <- 0
  for (s in seq_len(max_sweeps)) {
    old <- th; sc <- lik$score(old); H <- -lik$hess(old); H <- (H + t(H)) / 2
    if (any(!is.finite(sc)) || any(!is.finite(H))) return(list(par = th * NA, converged = FALSE, sweeps = s, shifted = shifted, why = "non-finite score or Hessian"))
    for (bl in c(list(which(grp == 0)), lapply(seq_len(max(grp)), function(g) which(grp == g)))) {
      if (!length(bl)) next
      P <- pd_shift(H[bl, bl, drop = FALSE]); if (is.null(P)) return(list(par = th, converged = FALSE, sweeps = s, shifted = shifted, why = "no positive definite block"))
      if (P$mu > 0) { H[bl, bl] <- P$M; shifted <- shifted + 1 }
    }
    th <- tryCatch(cycglasso_sweep(th, old, H, sc, grp, kap, clamp), error = function(e) rep(NA_real_, length(th)))
    if (any(!is.finite(th))) return(list(par = th, converged = FALSE, sweeps = s, shifted = shifted, why = "non-finite"))
    if (max(abs(th - old)) < tol) return(list(par = th, converged = TRUE, sweeps = s, shifted = shifted, why = NA))
  }
  list(par = th, converged = FALSE, sweeps = max_sweeps, shifted = shifted, why = "sweep limit")
}

# KKT violation of theta for max l - sum kap_g ||theta_g|| given the score: largest of the unpenalized score (relative
# to 1 + |score| scale) and, per group, the relative violation as in jstart.R::galasso_kkt.
glasso_kkt <- function(sc, th, grp, kap) {
  vU <- if (any(grp == 0)) max(abs(sc[grp == 0])) else 0
  vG <- vapply(seq_len(max(grp)), function(g) { i <- grp == g; nt <- sqrt(sum(th[i]^2))
    if (nt > 0) sqrt(sum((sc[i] - kap[g] * th[i] / nt)^2)) / kap[g] else max(0, sqrt(sum(sc[i]^2)) / kap[g] - 1) }, 0)
  c(unpenalized = vU, groups = max(vG))
}

# Path from lambda_max (all groups zero at the null fit) down to ratio * lambda_max, warm starts.
cycglasso_path <- function(lik, grp, null_par, w, nlambda = 50, ratio = 0.01, tol = 1e-6, max_sweeps = 500, clamp = identity) {
  sc0 <- lik$score(null_par)
  lmax <- max(vapply(seq_len(max(grp)), function(g) sqrt(sum(sc0[grp == g]^2)) / w[g], 0))
  lams <- lmax * 10^seq(0, log10(ratio), length.out = nlambda)
  th <- null_par
  lapply(lams, function(lam) {
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(cycglasso_one(lik, grp, th, lam * w, tol, max_sweeps, clamp), error = function(e) list(par = th * NA, converged = FALSE, why = conditionMessage(e)))
    if (all(is.finite(f$par))) th <<- f$par
    list(lambda = lam, par = f$par, finite = all(is.finite(f$par)), converged = isTRUE(f$converged), sweeps = f$sweeps, shifted = f$shifted,
         why = f$why, secs = proc.time()[["elapsed"]] - t0)
  })
}
