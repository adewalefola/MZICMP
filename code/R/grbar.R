# Group broken adaptive ridge (group BAR), Method 2 of Iqbal, Mallick and Ogundimu (2025, Algorithm 2), written from
# the paper for any likelihood with a score and a Hessian (notes/ZICMP_SPEC.md, Section 2). Not GRAZIM's code.
#
# lik: list(ll = function(par), score = function(par), hess = function(par)) for the full parameter vector.
# grp: one label per parameter, 0 for unpenalized entries (intercepts, dispersion), 1..G for the penalized groups
#      (count and zero groups carry different labels).
# Ridge start: maximize ll - (xi/2) sum ||theta_g||^2 (Newton, code/R/zicmp.R::newton_ml).
# BAR step at lambda: theta <- (H + lambda D)^(-1) (H theta + s), H = -Hessian, s = score at theta,
#   D = diag(1 / (||theta_g||^2 + delta^2)) on group g, 0 on unpenalized entries. Every lambda starts from the ridge
#   estimate. The BAR step is the Newton step of Q(theta) = ll(theta) - (lambda/2) theta' D theta with D fixed at the
#   current iterate; it is halved until Q does not decrease (a safeguard not in the paper; without it the step
#   diverged on ZICMP data at large lambda).
# After convergence groups with ||theta_g|| < thr are set to zero; BIC = -2 ll + log(n) df at that estimate.

grbar_one <- function(lik, grp, theta0, lambda, delta = 0.01, tol = 1e-6, max_steps = 200) {
  th <- theta0; pen <- grp > 0; G <- max(grp); halvings <- 0; shifted <- 0
  for (m in seq_len(max_steps)) {
    nrm2 <- vapply(seq_len(G), function(g) sum(th[grp == g]^2), 0)
    D <- numeric(length(th)); D[pen] <- 1 / (nrm2[grp[pen]] + delta^2)
    # Q is the objective of step m (weights fixed at theta^(m)); the BAR step is its Newton step.
    Q <- function(b) lik$ll(b) - 0.5 * lambda * sum(D * b^2)
    s <- lik$score(th); H <- -lik$hess(th)
    # Newton step of Q: (H + lambda D)^(-1) (s - lambda D theta), equal to the paper's (H + lambda D)^(-1) (H theta + s)
    # - theta. If H + lambda D is not positive definite (it can be away from the optimum for ZICMP), mu I is added,
    # mu = 1e-6, 1e-5, ... times the largest diagonal entry, until it is (also a safeguard; counted in `shifted`).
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
    # Safeguard (not in the paper; notes/ZICMP_RESULTS.md): halve the step until Q does not decrease.
    repeat { qa <- Q(th + a * st); if (is.finite(qa) && qa >= q0 - 1e-10 * (1 + abs(q0))) break
      a <- a / 2; halvings <- halvings + 1; if (a < 1e-8) break }
    if (!is.finite(qa) || qa < q0 - 1e-10 * (1 + abs(q0)))
      return(list(par = th, converged = FALSE, steps = m, halvings = halvings, why = "no ascent step"))
    new <- th + a * st
    if (max(abs(new - th)) < tol) return(list(par = new, converged = TRUE, steps = m, halvings = halvings, shifted = shifted, why = NA))
    th <- new
  }
  list(par = th, converged = FALSE, steps = max_steps, halvings = halvings, shifted = shifted, why = "step limit")
}

grbar_path <- function(lik, grp, start, n, lambdas = 10^seq(-2, log10(10 * n), length.out = 50), xi = 10,
                       delta = 0.01, thr = 0.05, thr_alt = 1e-3, tol = 1e-6, max_steps = 200) {
  t0 <- proc.time()[["elapsed"]]
  d <- xi * (grp > 0)
  ridge <- newton_ml(start, lik$ll, lik$score, lik$hess, pen = list(d = d))
  if (!ridge$converged) return(list(ok = FALSE, error = "ridge start did not converge", secs = proc.time()[["elapsed"]] - t0))
  G <- max(grp)
  zero_small <- function(th, cut) {
    nr <- vapply(seq_len(G), function(g) sqrt(sum(th[grp == g]^2)), 0)
    th[grp > 0 & nr[pmax(grp, 1)] < cut] <- 0; th
  }
  path <- lapply(lambdas, function(lam) {
    f <- grbar_one(lik, grp, ridge$par, lam, delta, tol, max_steps)
    th <- zero_small(f$par, thr); th_alt <- zero_small(f$par, thr_alt)
    ll <- lik$ll(th); df <- sum(th[grp > 0] != 0)
    list(lambda = lam, par = th, par_alt = th_alt, raw = f$par, ll = ll, df = df, bic = -2 * ll + log(n) * df,
         ll_alt = lik$ll(th_alt), df_alt = sum(th_alt[grp > 0] != 0),
         converged = f$converged, steps = f$steps, halvings = f$halvings, why = f$why)
  })
  bic <- vapply(path, function(z) if (z$converged && is.finite(z$bic)) z$bic else Inf, 0)
  bic_alt <- vapply(path, function(z) if (z$converged && is.finite(z$ll_alt)) -2 * z$ll_alt + log(n) * z$df_alt else Inf, 0)
  pick <- function(b) { if (all(!is.finite(b))) return(NA); w <- which(b == min(b)); max(w) }   # ties: larger lambda
  k <- pick(bic); k_alt <- pick(bic_alt)
  secs <- proc.time()[["elapsed"]] - t0
  if (is.na(k)) return(list(ok = FALSE, error = "no converged BAR fit on the lambda grid", secs = secs, ridge = ridge$par))
  list(ok = TRUE, par = path[[k]]$par, lambda = lambdas[k], k = k, edge = k %in% c(1, length(lambdas)),
       par_alt = if (is.na(k_alt)) NULL else path[[k_alt]]$par_alt, k_alt = k_alt,
       ridge = ridge$par, n_converged = sum(vapply(path, function(z) z$converged, TRUE)),
       halvings = sum(vapply(path, function(z) z$halvings, 0)),
       path = lapply(path, function(z) z[c("lambda", "ll", "df", "bic", "converged", "steps", "why")]), secs = secs)
}

# Parameter layout (beta0, beta, dispersion, gamma0, gamma) with groups as in code/R/dgp_sim2.R: count groups 1..K,
# zero groups K+1..2K.
grbar_layout <- function(groups) { K <- max(groups); c(0, groups, 0, 0, groups + K) }

# Selected groups of each part from a full parameter vector.
grbar_support <- function(par, groups) {
  p <- length(groups)
  list(count = sort(unique(groups[par[1 + seq_len(p)] != 0])), zero = sort(unique(groups[par[p + 3 + seq_len(p)] != 0])))
}
