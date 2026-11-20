# Paths and rule (a) for the MZICMP feasibility study (notes/MZICMP_SPEC.md, Section 3). Needs code/R/zicmp.R,
# grbar.R (grbar_one, grbar_layout), cycbar.R (cycbar_one, pd_shift), cycglasso.R, grrso.R (support_key, key_groups),
# mzicmp.R and dgp_mzicmp.R.

# BIC at an estimate, phi profiled with the coefficients fixed: Newton on phi from the estimate's own phi with the
# analytic first and second derivatives (step halving, kept in [-6, 3]); if that does not converge, golden section
# over [-6, 3] (mz_bic_profile). k = nonzero slopes of both parts.
mz_bic <- function(par, X, Z, y) {
  p <- ncol(X); q <- ncol(Z); n <- length(y); ip <- p + 2
  k <- sum(par[c(1 + seq_len(p), p + 3 + seq_len(q))] != 0)
  tw <- NULL
  f <- function(ph, third) { b <- par; b[ip] <- ph; u <- tryCatch(mz_parts(b, X, Z, y, third = third, t0 = tw), error = function(e) NULL)
    if (is.null(u)) return(NULL); tw <<- u$t; u }
  ph <- min(max(par[ip], -6), 3); u <- f(ph, TRUE); ok <- FALSE
  if (!is.null(u)) {
    val <- mz_loglik_parts(u, y)
    for (it in 1:50) {
      D <- mz_obs_derivs(u, y); g <- sum(D$lp); h <- sum(D$lpp)
      st <- if (is.finite(h) && h < 0) -g / h else sign(g) * 0.5
      st <- max(min(st, 1), -1); a <- 1; nv <- -Inf
      repeat { new <- min(max(ph + a * st, -6), 3); un <- f(new, TRUE); nv <- if (is.null(un)) -Inf else mz_loglik_parts(un, y)
        if (nv >= val - 1e-12 || a < 1e-6) break; a <- a / 2 }
      if (!is.finite(nv) || nv < val - 1e-12) break
      done <- abs(new - ph) < 1e-8
      ph <- new; val <- nv; u <- un
      if (done || (abs(g) < 1e-8 * (1 + abs(val)))) { ok <- TRUE; break }
    }
  }
  if (!ok) { b <- mz_bic_profile(par, X, Z, y); return(c(b, method = "golden")) }
  list(bic = -2 * val + log(n) * k, ll = val, phi = ph, k = k, boundary = min(abs(ph - c(-6, 3))) < 1e-3, method = "newton")
}

path_bic <- function(P, X, y) lapply(P, function(z) {
  b <- if (isTRUE(z$finite)) tryCatch(mz_bic(z$par, X, X, y), error = function(e) NULL) else NULL
  c(z, list(bic = if (is.null(b)) NA else b$bic, k = if (is.null(b)) NA else b$k, phi_prof = if (is.null(b)) NA else b$phi,
            boundary = if (is.null(b)) NA else b$boundary, bic_method = if (is.null(b)) NA else b$method)) })

# Group BAR as published (grbar_one, here its copy mz_grbar_one with phi kept in [-6, 3] (Amendment 3): re-expanded Newton BAR step, delta = 0.01, safeguards) from `start` at every
# lambda, cutoff 0.05 after the iterations.
mz_bar_path <- function(lik, grp, start, lambdas, X, y, delta = 0.01, cut = 0.05) {
  G <- max(grp); clamp <- mz_clamp(ncol(X) + 2)
  P <- lapply(lambdas, function(lam) {
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(mz_grbar_one(lik, grp, start, lam, clamp, delta), error = function(e) list(par = start * NA, converged = FALSE, why = conditionMessage(e)))
    th <- f$par
    if (all(is.finite(th))) { nr <- vapply(seq_len(G), function(g) sqrt(sum(th[grp == g]^2)), 0); th[grp > 0 & nr[pmax(grp, 1)] < cut] <- 0 }
    list(lambda = lam, par = th, finite = all(is.finite(th)), converged = isTRUE(f$converged), steps = f$steps, why = f$why, secs = proc.time()[["elapsed"]] - t0)
  })
  path_bic(P, X, y)
}

# Group cycBAR (cycbar_one, Amendment 1 of notes/CYCBAR_SPEC.md; here its copy mz_cycbar_one, phi kept in [-6, 3]) from `start` at every lambda; no delta, no cutoff.
mz_cycbar_path <- function(lik, grp, start, lambdas, X, y) {
  clamp <- mz_clamp(ncol(X) + 2)
  P <- lapply(lambdas, function(lam) {
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(mz_cycbar_one(lik, grp, start, lam, clamp, 1e-6, 500), error = function(e) list(par = start * NA, converged = FALSE, why = conditionMessage(e)))
    list(lambda = lam, par = f$par, finite = all(is.finite(f$par)), converged = isTRUE(f$converged), steps = f$sweeps, shifted = f$shifted,
         why = f$why, secs = proc.time()[["elapsed"]] - t0)
  })
  path_bic(P, X, y)
}

mz_glasso_path <- function(lik, grp, null_par, X, y, w = rep(sqrt(8), max(grp))) {
  P <- cycglasso_path(lik, grp, null_par, w, nlambda = 50, ratio = 0.01, clamp = mz_clamp(ncol(X) + 2))
  P <- lapply(P, function(z) { z$steps <- z$sweeps; z })
  path_bic(P, X, y)
}

# Amendment 3 of notes/MZICMP_SPEC.md: phi is kept in [-6, 3] in every fit. MZICMP copies of grbar_one (code/R/grbar.R)
# and cycbar_one / cyc_sweep (code/R/cycbar.R), identical except that phi (entry ip) is projected onto [lo, hi] after
# each update; while phi stays inside they give the same numbers as the originals (check C11). The originals are not
# changed (they are used by the ZINB studies).
mz_clamp <- function(ip, lo = -6, hi = 3) function(th) { th[ip] <- min(max(th[ip], lo), hi); th }

mz_grbar_one <- function(lik, grp, theta0, lambda, clamp, delta = 0.01, tol = 1e-6, max_steps = 200) {
  th <- clamp(theta0); pen <- grp > 0; G <- max(grp); halvings <- 0; shifted <- 0
  for (m in seq_len(max_steps)) {
    nrm2 <- vapply(seq_len(G), function(g) sum(th[grp == g]^2), 0)
    D <- numeric(length(th)); D[pen] <- 1 / (nrm2[grp[pen]] + delta^2)
    Q <- function(b) lik$ll(b) - 0.5 * lambda * sum(D * b^2)
    s <- lik$score(th); H <- -lik$hess(th)
    M <- H + lambda * diag(D); gq <- s - lambda * D * th; mu <- 0
    R <- tryCatch(chol(M), error = function(e) NULL)
    while (is.null(R)) {
      mu <- if (mu == 0) 1e-6 * max(abs(diag(M))) else 10 * mu
      R <- tryCatch(chol(M + diag(mu, nrow(M))), error = function(e) NULL)
      if (mu > 1e6 * max(abs(diag(M)))) break
    }
    if (is.null(R)) return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "no positive definite system"))
    if (mu > 0) shifted <- shifted + 1
    st <- backsolve(R, forwardsolve(t(R), gq))
    if (any(!is.finite(st))) return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "non-finite step"))
    a <- 1; q0 <- Q(th)
    repeat { qa <- Q(clamp(th + a * st)); if (is.finite(qa) && qa >= q0 - 1e-10 * (1 + abs(q0))) break
      a <- a / 2; halvings <- halvings + 1; if (a < 1e-8) break }
    if (!is.finite(qa) || qa < q0 - 1e-10 * (1 + abs(q0)))
      return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "no ascent step"))
    new <- clamp(th + a * st)
    if (max(abs(new - th)) < tol) return(list(par = new, converged = TRUE, steps = m, halvings = halvings, shifted = shifted, why = NA))
    th <- new
  }
  list(par = th, converged = FALSE, steps = max_steps, halvings = halvings, shifted = shifted, why = "step limit")
}

mz_cyc_sweep <- function(th, old, H, sc, grp, lambda, clamp) {
  gq <- function(t) drop(sc - H %*% (t - old))
  iU <- which(grp == 0)
  if (length(iU)) { g <- gq(th); th[iU] <- th[iU] + drop(solve(H[iU, iU, drop = FALSE], g[iU])); th <- clamp(th) }
  for (gg in seq_len(max(grp))) {
    idx <- which(grp == gg); g <- gq(th)
    b <- drop(H[idx, idx, drop = FALSE] %*% th[idx]) + g[idx]
    th[idx] <- group_bar_block(H[idx, idx, drop = FALSE], b, lambda)$theta
  }
  th
}

mz_cycbar_one <- function(lik, grp, theta0, lambda, clamp, tol = 1e-6, max_sweeps = 500) {
  th <- clamp(theta0); shifted <- 0
  for (s in seq_len(max_sweeps)) {
    old <- th; sc <- lik$score(old); H <- -lik$hess(old); H <- (H + t(H)) / 2
    if (any(!is.finite(sc)) || any(!is.finite(H))) return(list(par = th * NA, converged = FALSE, sweeps = s, shifted = shifted, why = "non-finite score or Hessian"))
    for (bl in c(list(which(grp == 0)), lapply(seq_len(max(grp)), function(g) which(grp == g)))) {
      if (!length(bl)) next
      P <- pd_shift(H[bl, bl, drop = FALSE]); if (is.null(P)) return(list(par = th, converged = FALSE, sweeps = s, shifted = shifted, why = "no positive definite block"))
      if (P$mu > 0) { H[bl, bl] <- P$M; shifted <- shifted + 1 }
    }
    th <- tryCatch(mz_cyc_sweep(th, old, H, sc, grp, lambda, clamp), error = function(e) rep(NA_real_, length(th)))
    if (any(!is.finite(th))) return(list(par = th, converged = FALSE, sweeps = s, shifted = shifted, why = "non-finite"))
    if (max(abs(th - old)) < tol) return(list(par = th, converged = TRUE, sweeps = s, shifted = shifted, why = NA))
  }
  list(par = th, converged = FALSE, sweeps = max_sweeps, shifted = shifted, why = "sweep limit")
}
