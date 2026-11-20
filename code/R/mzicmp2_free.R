# Part W of notes/MZICMP2_SPEC.md: nu estimated inside the penalized fit. The V3 methods (gLasso, gALasso_R, grBAR_R)
# with the full guarded likelihood (83 parameters; phi = log nu at index p + 2, group 0 of grbar_layout, unpenalized)
# instead of the likelihood restricted at fixed phi, and phi projected onto [-6, 3] after every update (mz_clamp, as
# Amendment 3 of notes/MZICMP_SPEC.md). Source after mzicmp2_methods.R; nothing there is changed.

# BIC of B.2 on the full likelihood: the nonzero slopes are counted (phi is always in the model).
mzw_bic <- function(lik, par, grp, n) { ll <- lik$ll(par); k <- sum(par[grp > 0] != 0)
  list(bic = if (is.finite(ll)) -2 * ll + log(n) * k else NA_real_, ll = ll, k = k) }

# Ridge start (penalty xi on the slopes) with phi free, Amendment W-1: step-limited Newton of B-3 (linear predictors and
# phi move by at most 1 per step); if phi leaves [-6, 3], it is set to the bound it crossed and the coefficients are
# refitted there (mz2_fit_fixed with the same penalty).
mzw_ridge <- function(X, Z, y, lik, xi = 10) {
  p <- ncol(X); q <- ncol(Z); d <- xi * c(0, rep(1, p), 0, 0, rep(1, q)); A <- mz2_eta_map(X, Z)
  A83 <- rbind(cbind(A[, seq_len(p + 1)], 0, A[, (p + 2):ncol(A)]), c(rep(0, p + 1), 1, rep(0, q + 1)))
  f <- tryCatch(mz2_newton(mz_null_start(y, p, q), function(b) lik$ll(b) - 0.5 * sum(d * b^2), function(b) lik$score(b) - d * b,
                           function(b) lik$hess(b) - diag(d), A83, max_iter = 500), error = function(e) NULL)
  if (is.null(f)) return(list(converged = FALSE, why = "ridge fit (phi free) failed"))
  ph <- f$par[p + 2]
  if (isTRUE(f$converged) && ph >= -6 && ph <= 3) return(list(converged = TRUE, par = f$par, phi = ph, projected = FALSE))
  if (is.finite(ph) && (ph > 3 || ph < -6)) { pb <- if (ph > 3) 3 else -6
    g <- tryCatch(mz2_fit_fixed(X, Z, y, lik, pb, xi = xi, start = f$par[-(p + 2)]), error = function(e) list(converged = FALSE))
    if (isTRUE(g$converged)) return(list(converged = TRUE, par = g$par, phi = pb, projected = TRUE))
    return(list(converged = FALSE, why = "ridge refit at the bound not converged")) }
  list(converged = FALSE, why = "ridge fit (phi free) not converged inside [-6, 3]")
}

# Group BAR with phi free, from `start` at every lambda; cutoff after the iterations (as mz2_bar_path).
mzw_bar_path <- function(lik, grp, start, lambdas, n, p, delta = 0.01, cut = 0.05) {
  G <- max(grp)
  lapply(lambdas, function(lam) {
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(mzw_grbar_one(lik, grp, start, lam, p + 2, delta), error = function(e) list(par = start * NA, converged = FALSE, why = conditionMessage(e)))   # Amendment W-2
    th <- f$par; raw <- th
    if (all(is.finite(th))) { nr <- vapply(seq_len(G), function(g) sqrt(sum(th[grp == g]^2)), 0); th[grp > 0 & nr[pmax(grp, 1)] < cut] <- 0 }
    b <- if (all(is.finite(th))) mzw_bic(lik, th, grp, n) else list(bic = NA_real_, k = NA_real_)
    list(lambda = lam, par = th, par_raw = raw, finite = all(is.finite(th)), converged = isTRUE(f$converged), steps = f$steps, why = f$why,
         bic = b$bic, k = b$k, phi = th[p + 2], secs = proc.time()[["elapsed"]] - t0)
  })
}

# Group lasso (weights w) with phi free: cycglasso_path (unchanged) from the null fit at phi = 0, with the clamp.
mzw_glasso_path <- function(lik, grp, null_par, w, n, p) {
  P <- mzw_cycglasso_path(lik, grp, null_par, w, p + 2, nlambda = 50, ratio = 0.01)                                # Amendment W-2
  lapply(P, function(z) { b <- if (isTRUE(z$finite)) mzw_bic(lik, z$par, grp, n) else list(bic = NA_real_, k = NA_real_)
    z$steps <- z$sweeps; z$bic <- b$bic; z$k <- b$k; z$phi <- z$par[p + 2]; z })
}

# ---- Amendment W-2: active-set update for phi at a bound (copies of cycglasso_sweep, cycglasso_one,
# cycglasso_path and mz_grbar_one; the originals are unchanged). ip = index of phi; [lo, hi] = [-6, 3].
mzw_sweep <- function(th, old, H, sc, grp, kap, ip, lo = -6, hi = 3) {
  gq <- function(t) drop(sc - H %*% (t - old))
  iU <- which(grp == 0)
  if (length(iU)) { g <- gq(th); new <- th[iU] + drop(solve(H[iU, iU, drop = FALSE], g[iU])); j <- match(ip, iU)
    if (!is.na(j) && (new[j] < lo || new[j] > hi)) {
      th[ip] <- if (new[j] < lo) lo else hi; iR <- setdiff(iU, ip)
      if (length(iR)) { g <- gq(th); th[iR] <- th[iR] + drop(solve(H[iR, iR, drop = FALSE], g[iR])) }
    } else th[iU] <- new }
  for (gg in seq_len(max(grp))) {
    idx <- which(grp == gg); g <- gq(th)
    b <- drop(H[idx, idx, drop = FALSE] %*% th[idx]) + g[idx]
    th[idx] <- glasso_block(H[idx, idx, drop = FALSE], b, kap[gg])$theta
  }
  th
}
mzw_cycglasso_one <- function(lik, grp, theta0, kap, ip, tol = 1e-6, max_sweeps = 500) {
  th <- theta0; th[ip] <- min(max(th[ip], -6), 3); shifted <- 0
  for (s in seq_len(max_sweeps)) {
    old <- th; sc <- lik$score(old); H <- -lik$hess(old); H <- (H + t(H)) / 2
    if (any(!is.finite(sc)) || any(!is.finite(H))) return(list(par = th * NA, converged = FALSE, sweeps = s, shifted = shifted, why = "non-finite score or Hessian"))
    for (bl in c(list(which(grp == 0)), lapply(seq_len(max(grp)), function(g) which(grp == g)))) {
      if (!length(bl)) next
      P <- pd_shift(H[bl, bl, drop = FALSE]); if (is.null(P)) return(list(par = th, converged = FALSE, sweeps = s, shifted = shifted, why = "no positive definite block"))
      if (P$mu > 0) { H[bl, bl] <- P$M; shifted <- shifted + 1 }
    }
    th <- tryCatch(mzw_sweep(th, old, H, sc, grp, kap, ip), error = function(e) rep(NA_real_, length(th)))
    if (any(!is.finite(th))) return(list(par = th, converged = FALSE, sweeps = s, shifted = shifted, why = "non-finite"))
    if (max(abs(th - old)) < tol) return(list(par = th, converged = TRUE, sweeps = s, shifted = shifted, why = NA))
  }
  list(par = th, converged = FALSE, sweeps = max_sweeps, shifted = shifted, why = "sweep limit")
}
mzw_cycglasso_path <- function(lik, grp, null_par, w, ip, nlambda = 50, ratio = 0.01) {
  sc0 <- lik$score(null_par)
  lmax <- max(vapply(seq_len(max(grp)), function(g) sqrt(sum(sc0[grp == g]^2)) / w[g], 0))
  lams <- lmax * 10^seq(0, log10(ratio), length.out = nlambda); th <- null_par
  lapply(lams, function(lam) {
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(mzw_cycglasso_one(lik, grp, th, lam * w, ip), error = function(e) list(par = th * NA, converged = FALSE, why = conditionMessage(e)))
    if (all(is.finite(f$par))) th <<- f$par
    list(lambda = lam, par = f$par, finite = all(is.finite(f$par)), converged = isTRUE(f$converged), sweeps = f$sweeps, shifted = f$shifted,
         why = f$why, secs = proc.time()[["elapsed"]] - t0)
  })
}
mzw_grbar_one <- function(lik, grp, theta0, lambda, ip, delta = 0.01, tol = 1e-6, max_steps = 200, lo = -6, hi = 3) {
  th <- theta0; th[ip] <- min(max(th[ip], lo), hi); pen <- grp > 0; G <- max(grp); halvings <- 0; shifted <- 0
  solve_pd <- function(M, g) { mu <- 0; R <- tryCatch(chol(M), error = function(e) NULL)
    while (is.null(R)) { mu <- if (mu == 0) 1e-6 * max(abs(diag(M))) else 10 * mu; R <- tryCatch(chol(M + diag(mu, nrow(M))), error = function(e) NULL)
      if (mu > 1e6 * max(abs(diag(M)))) break }
    if (is.null(R)) return(NULL); if (mu > 0) shifted <<- shifted + 1; backsolve(R, forwardsolve(t(R), g)) }
  for (m in seq_len(max_steps)) {
    nrm2 <- vapply(seq_len(G), function(g) sum(th[grp == g]^2), 0)
    D <- numeric(length(th)); D[pen] <- 1 / (nrm2[grp[pen]] + delta^2)
    Q <- function(b) lik$ll(b) - 0.5 * lambda * sum(D * b^2)
    s <- lik$score(th); H <- -lik$hess(th); M <- H + lambda * diag(D); gq <- s - lambda * D * th
    st <- solve_pd(M, gq)
    if (is.null(st)) return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "no positive definite system"))
    if (any(!is.finite(st))) return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "non-finite step"))
    base <- th
    if (th[ip] + st[ip] < lo || th[ip] + st[ip] > hi) {             # phi would leave the range: hold it at the bound
      base[ip] <- if (th[ip] + st[ip] < lo) lo else hi; iR <- setdiff(seq_along(th), ip)
      s2 <- lik$score(base); H2 <- -lik$hess(base); M2 <- (H2 + lambda * diag(D))[iR, iR]; g2 <- (s2 - lambda * D * base)[iR]
      if (any(!is.finite(s2)) || any(!is.finite(H2))) return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "non-finite score or Hessian at the bound"))
      sr <- solve_pd(M2, g2); if (is.null(sr) || any(!is.finite(sr))) return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "no step at the bound"))
      st <- numeric(length(th)); st[iR] <- sr }
    a <- 1; q0 <- Q(th)
    repeat { qa <- Q(base + a * st); if (is.finite(qa) && qa >= q0 - 1e-10 * (1 + abs(q0))) break
      a <- a / 2; halvings <- halvings + 1; if (a < 1e-8) break }
    if (!is.finite(qa) || qa < q0 - 1e-10 * (1 + abs(q0)))
      return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "no ascent step"))
    new <- base + a * st
    if (max(abs(new - th)) < tol) return(list(par = new, converged = TRUE, steps = m, halvings = halvings, shifted = shifted, why = NA))
    th <- new
  }
  list(par = th, converged = FALSE, steps = max_steps, halvings = halvings, shifted = shifted, why = "step limit")
}
