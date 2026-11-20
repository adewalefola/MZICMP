# Cyclic group BAR (group cycBAR) and group BAR without its cutoff (notes/CYCBAR_SPEC.md). Needs code/R/zinb.R,
# grbar.R (grbar_one, grbar_layout) and jstart.R (bic_profile_phi). Written from Kawaguchi, Shen, Suchard and Li
# (2020/2021, JCGS), Theorem 1 and Algorithm 1, extended by me to groups; not their code.

# BAR fixed point of one group block: (Hgg + (lambda / r^2) I) theta = b, r = ||theta||. Returns the larger root (as in
# Theorem 1) or exact zero when no nonzero fixed point exists. With Hgg = V diag(e) V', c = V'b and u = r^2, a nonzero
# fixed point solves F(u) = sum c_k^2 u / (e_k u + lambda)^2 = 1.
group_bar_block <- function(Hgg, b, lambda, ngrid = 200) {
  Hgg <- (Hgg + t(Hgg)) / 2
  ee <- eigen(Hgg, symmetric = TRUE); e <- ee$values; V <- ee$vectors
  if (any(e <= 0)) stop("block not positive definite")
  cc <- drop(crossprod(V, b)); c2 <- cc^2
  if (all(c2 == 0)) return(list(theta = rep(0, length(b)), zero = TRUE, u = 0))
  F <- function(u) vapply(u, function(v) sum(c2 * v / (e * v + lambda)^2), 0)
  u_hi <- 4 * sum(c2 / e^2)                                   # every nonzero root lies below sum c^2 / e^2; F(u_hi) <= 1/4
  peaks <- lambda / e
  u_lo <- min(c(peaks, u_hi)) * 1e-6
  grid <- sort(unique(c(exp(seq(log(u_lo), log(u_hi), length.out = ngrid)), peaks[peaks > u_lo & peaks < u_hi])))
  Fg <- F(grid)
  # refine the largest value of F around the best grid point (F can have narrow peaks)
  k <- which.max(Fg); lo <- grid[max(1, k - 1)]; hi <- grid[min(length(grid), k + 1)]
  o <- optimize(function(v) F(exp(v)), c(log(lo), log(hi)), maximum = TRUE, tol = 1e-12)
  if (max(Fg) < 1 && o$objective < 1) return(list(theta = rep(0, length(b)), zero = TRUE, u = 0, Fmax = max(o$objective, Fg)))
  if (o$objective >= 1) { grid <- sort(c(grid, exp(o$maximum))); Fg <- F(grid) }
  i <- max(which(Fg >= 1)); stopifnot(i < length(grid))      # F(u_hi) < 1, so a crossing lies to the right of grid[i]
  us <- uniroot(function(v) F(v) - 1, c(grid[i], grid[i + 1]), tol = 1e-14 * grid[i + 1])$root
  theta <- drop(V %*% (cc / (e + lambda / us)))
  list(theta = theta, zero = FALSE, u = us, Fmax = max(Fg))
}

# One Gauss-Seidel sweep over the blocks of the quadratic model q(theta) = const + sc'(theta - old) - (1/2)(theta -
# old)' H (theta - old): the unpenalized block (grp == 0) by its exact maximizer, then each group by its BAR fixed point.
cyc_sweep <- function(th, old, H, sc, grp, lambda) {
  gq <- function(t) drop(sc - H %*% (t - old))
  iU <- which(grp == 0)
  if (length(iU)) { g <- gq(th); th[iU] <- th[iU] + drop(solve(H[iU, iU, drop = FALSE], g[iU])) }
  nz <- 0
  for (gg in seq_len(max(grp))) {
    idx <- which(grp == gg); g <- gq(th)
    b <- drop(H[idx, idx, drop = FALSE] %*% th[idx]) + g[idx]
    blk <- group_bar_block(H[idx, idx, drop = FALSE], b, lambda)
    th[idx] <- blk$theta; nz <- nz + !blk$zero
  }
  th
}

# Positive definite shift as in code/R/grbar.R::grbar_one.
pd_shift <- function(M) {
  if (any(!is.finite(M))) return(NULL)                         # guard added 2026-11-09: a non-finite block looped forever
  mu <- 0; R <- tryCatch(chol(M), error = function(e) NULL)
  while (is.null(R)) {
    mu <- if (mu == 0) 1e-6 * max(abs(diag(M))) else 10 * mu
    if (!is.finite(mu) || mu == 0) return(NULL)
    R <- tryCatch(chol(M + diag(mu, nrow(M))), error = function(e) NULL)
    if (mu > 1e6 * max(abs(diag(M)))) return(NULL)
  }
  list(M = M + diag(mu, nrow(M)), mu = mu)
}

# Group cycBAR at one lambda on a likelihood (lik: ll, score, hess for the full parameter vector), from theta0.
cycbar_one <- function(lik, grp, theta0, lambda, tol = 1e-6, max_sweeps = 500) {
  th <- theta0; shifted <- 0
  for (s in seq_len(max_sweeps)) {
    old <- th; sc <- lik$score(old); H <- -lik$hess(old); H <- (H + t(H)) / 2
    if (any(!is.finite(sc)) || any(!is.finite(H))) return(list(par = th * NA, converged = FALSE, sweeps = s, shifted = shifted, why = "non-finite score or Hessian"))
    # Amendment 1 (notes/CYCBAR_SPEC.md): shift block by block (U and each group), only blocks that are not positive definite
    for (bl in c(list(which(grp == 0)), lapply(seq_len(max(grp)), function(g) which(grp == g)))) {
      if (!length(bl)) next
      P <- pd_shift(H[bl, bl, drop = FALSE]); if (is.null(P)) return(list(par = th, converged = FALSE, sweeps = s, shifted = shifted, why = "no positive definite block"))
      if (P$mu > 0) { H[bl, bl] <- P$M; shifted <- shifted + 1 }
    }
    th <- tryCatch(cyc_sweep(th, old, H, sc, grp, lambda), error = function(e) rep(NA_real_, length(th)))
    if (any(!is.finite(th))) return(list(par = th, converged = FALSE, sweeps = s, shifted = shifted, why = "non-finite"))
    if (max(abs(th - old)) < tol) return(list(par = th, converged = TRUE, sweeps = s, shifted = shifted, why = NA))
  }
  list(par = th, converged = FALSE, sweeps = max_sweeps, shifted = shifted, why = "sweep limit")
}

# Group cycBAR on a fixed quadratic b'theta - (1/2) theta' H theta (checks K4): sweeps until the change is below tol.
cycbar_quad <- function(H, b, grp, theta0, lambda, tol = 1e-12, max_sweeps = 10000) {
  th <- theta0
  for (s in seq_len(max_sweeps)) {
    old <- th; th <- cyc_sweep(th, old, H, drop(b - H %*% old), grp, lambda)
    if (max(abs(th - old)) < tol) return(list(par = th, converged = TRUE, sweeps = s))
  }
  list(par = th, converged = FALSE, sweeps = max_sweeps)
}

# ZINB path: group cycBAR at each lambda from `start`, BIC rule (a) ingredients as for BAR_pub.
zinb_lik <- function(X, Z, y) list(ll = function(b) zinb_loglik(b, X, Z, y), score = function(b) .zinb_score(b, X, Z, y),
                                   hess = function(b) .zinb_hessian(b, X, Z, y))
cycbar_path <- function(X, Z, y, groups, start, lambdas, tol = 1e-6, max_sweeps = 500) {
  lik <- zinb_lik(X, Z, y); grp <- grbar_layout(groups)
  lapply(lambdas, function(lam) {
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(cycbar_one(lik, grp, start, lam, tol, max_sweeps), error = function(e) list(par = start * NA, converged = FALSE, why = conditionMessage(e)))
    th <- f$par; fin <- all(is.finite(th))
    b <- if (fin) bic_profile_phi(th, X, Z, y) else list(bic = NA, k = NA)
    list(lambda = lam, par = th, finite = fin, converged = isTRUE(f$converged), sweeps = f$sweeps, shifted = f$shifted, why = f$why,
         bic = b$bic, k = b$k, secs = proc.time()[["elapsed"]] - t0)
  })
}

# Part A: group BAR exactly as BAR_pub (grbar_one from `start` at each lambda), keeping the estimate before the cutoff.
grbar_raw_path <- function(X, Z, y, groups, start, lambdas, delta = 0.01) {
  lik <- zinb_lik(X, Z, y); grp <- grbar_layout(groups)
  lapply(lambdas, function(lam) {
    f <- tryCatch(grbar_one(lik, grp, start, lam, delta), error = function(e) list(par = start * NA, converged = FALSE, why = conditionMessage(e)))
    list(lambda = lam, raw = f$par, converged = isTRUE(f$converged), why = f$why)
  })
}
# Apply a group-norm cutoff to a raw path (as grbar_from_start does with thr = 0.05) and compute BIC rule (a) inputs.
apply_cutoff <- function(rawpath, groups, cut, X, Z, y) {
  grp <- grbar_layout(groups); G <- max(grp)
  lapply(rawpath, function(z) {
    th <- z$raw
    if (all(is.finite(th))) { nr <- vapply(seq_len(G), function(g) sqrt(sum(th[grp == g]^2)), 0); th[grp > 0 & nr[pmax(grp, 1)] < cut] <- 0 }
    b <- if (all(is.finite(th))) bic_profile_phi(th, X, Z, y) else list(bic = NA, k = NA)
    list(lambda = z$lambda, par = th, finite = all(is.finite(th)), converged = z$converged, bic = b$bic, k = b$k)
  })
}
