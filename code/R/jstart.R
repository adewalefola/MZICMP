# Estimators built on the Jeffreys-penalised expansion point (notes/FORMULATION_SPEC.md). Needs code/R/zinb.R,
# grrso.R, grbar.R, zicmp.R (newton_ml) and jeffreys_zinb.R. Parameter vector par = (beta0, beta, a, gamma0, gamma),
# phi = exp(-a); the information I(theta; phi) of jzinb_info is for the 62 coefficients (beta0, beta, gamma0, gamma).

# Least-squares approximation at theta-tilde with curvature I(theta-tilde), phi fixed at phi-tilde. The intercepts are
# profiled out exactly; penalized coefficients are scaled by c_j = sqrt(S_jj / n) (information scaling).
jzinb_lsa <- function(par, X, Z, n) {
  p <- ncol(X); q <- ncol(Z)
  I <- jzinb_info(par, X, Z); I <- (I + t(I)) / 2
  th <- par[-(p + 2)]                                        # coefficients only, order (beta0, beta, gamma0, gamma)
  iP <- c(1 + seq_len(p), p + 2 + seq_len(q)); iU <- c(1, p + 2)    # 62-vector: beta0 1, beta 2..p+1, gamma0 p+2, gamma
  v <- drop(I %*% th)
  IUU <- I[iU, iU]; IUP <- I[iU, iP]
  S <- I[iP, iP] - crossprod(IUP, solve(IUU, IUP)); S <- (S + t(S)) / 2
  b <- v[iP] - drop(crossprod(IUP, solve(IUU, v[iU])))
  cs <- sqrt(diag(S) / n)
  Se <- S / outer(cs, cs); be <- b / cs
  ev <- eigen(Se, symmetric = TRUE, only.values = TRUE)$values
  list(XtX = Se, Xty = be, yty = sum(be * solve(Se, be)), S = S, b = b, scale = cs, iP = iP, iU = iU, v = v, IUU = IUU, IUP = IUP,
       a = par[p + 2], p = p, q = q, eta_tilde = th[iP] * cs, theta_tilde = th[iP], min_eig = min(ev), pd = min(ev) > 0)
}

# Full parameter vector (63 entries) from penalized coefficients theta_P (unscaled): intercepts profiled, a = a-tilde.
jlsa_full_par <- function(Q, thP) {
  th <- numeric(Q$p + Q$q + 2); th[Q$iP] <- thP
  th[Q$iU] <- drop(solve(Q$IUU, Q$v[Q$iU] - Q$IUP %*% thP))
  append(th, Q$a, after = Q$p + 1)
}

# BIC at a penalized estimate: -2 max_a l(theta, a) + k log n, k = nonzero count and zero slopes (rule (a) of the spec).
bic_profile_phi <- function(par, X, Z, y) {
  p <- ncol(X); q <- ncol(Z); n <- length(y)
  f <- function(a) { b <- par; b[p + 2] <- a; v <- zinb_loglik(b, X, Z, y); if (is.finite(v)) v else -1e300 }
  o <- optimize(f, c(-15, 10), maximum = TRUE, tol = 1e-8)
  k <- sum(par[c(1 + seq_len(p), p + 3 + seq_len(q))] != 0)        # slopes of both parts in the 63-vector
  list(bic = -2 * o$objective + log(n) * k, ll = o$objective, a = o$maximum, k = k)
}

# One-step grouped RSO on the LSA: one budget over both parts, weights w_g = ||eta-tilde_g||^-gamma (median one).
grrso_lsa_path <- function(Q, groups, taus, gamma, X, Z, y, line = "exact") {
  K <- max(groups); grp <- c(groups, groups + K); d <- as.numeric(table(factor(grp, levels = seq_len(2 * K))))
  nrm <- vapply(seq_len(2 * K), function(g) sqrt(sum(Q$eta_tilde[grp == g]^2)), 0)
  w <- if (gamma == 0) rep(1, 2 * K) else { ww <- pmax(nrm, 1e-8)^(-gamma); ww / median(ww) }
  u <- NULL
  lapply(taus, function(tau) {
    f <- grrso_core(Q$XtX, Q$Xty, Q$yty, grp, d, w, rep(1L, 2 * K), tau, start = u, line = line)
    u <<- f$u
    par <- jlsa_full_par(Q, f$coef / Q$scale)
    b <- if (all(is.finite(par))) bic_profile_phi(par, X, Z, y) else list(bic = NA, k = NA)
    list(tau = tau, par = par, finite = all(is.finite(par)), converged = f$converged, support = f$support, bic = b$bic, k = b$k)
  })
}

# One-step grBAR on the same LSA, on the unscaled coefficients (as published, the penalty acts on theta):
# theta_P <- (S + lambda D)^(-1) S theta-tilde_P with D = diag(1 / (||theta_g||^2 + delta^2)), from theta-tilde.
grbar_lsa_path <- function(Q, groups, lambdas, X, Z, y, delta = 0.01, thr = 0.05, tol = 1e-6, max_steps = 1000) {
  K <- max(groups); grp <- c(groups, groups + K); St <- drop(Q$S %*% Q$theta_tilde)
  lapply(lambdas, function(lam) {
    th <- Q$theta_tilde; conv <- FALSE
    for (m in seq_len(max_steps)) {
      nr2 <- vapply(seq_len(2 * K), function(g) sum(th[grp == g]^2), 0)
      new <- tryCatch(drop(solve(Q$S + lam * diag(1 / (nr2[grp] + delta^2)), St)), error = function(e) rep(NA_real_, length(th)))
      if (any(!is.finite(new))) break
      if (max(abs(new - th)) < tol) { th <- new; conv <- TRUE; break }
      th <- new
    }
    nr <- vapply(seq_len(2 * K), function(g) sqrt(sum(th[grp == g]^2)), 0)
    th[nr[grp] < thr] <- 0
    par <- jlsa_full_par(Q, th)
    b <- if (all(is.finite(par))) bic_profile_phi(par, X, Z, y) else list(bic = NA, k = NA)
    list(lambda = lam, par = par, finite = all(is.finite(par)), converged = conv, bic = b$bic, k = b$k)
  })
}

# grBAR as published (re-expanded on the log-likelihood at each step; code/R/grbar.R::grbar_one with its safeguards),
# started from theta-tilde instead of the ridge fit.
grbar_from_start <- function(X, Z, y, groups, start, lambdas, delta = 0.01, thr = 0.05) {
  lik <- list(ll = function(b) zinb_loglik(b, X, Z, y), score = function(b) .zinb_score(b, X, Z, y), hess = function(b) .zinb_hessian(b, X, Z, y))
  grp <- grbar_layout(groups); G <- max(grp)
  lapply(lambdas, function(lam) {
    f <- tryCatch(grbar_one(lik, grp, start, lam, delta), error = function(e) list(par = start * NA, converged = FALSE, why = conditionMessage(e)))
    th <- f$par
    if (all(is.finite(th))) { nr <- vapply(seq_len(G), function(g) sqrt(sum(th[grp == g]^2)), 0); th[grp > 0 & nr[pmax(grp, 1)] < thr] <- 0 }
    b <- if (all(is.finite(th))) bic_profile_phi(th, X, Z, y) else list(bic = NA, k = NA)
    list(lambda = lam, par = th, finite = all(is.finite(th)), converged = isTRUE(f$converged), why = f$why, bic = b$bic, k = b$k)
  })
}

# Adaptive group lasso on the LSA (notes/SIM1_SPEC.md, ALASSO_lsa): minimize (eta - eta~)' S_C (eta - eta~) +
# lambda sum_g f_g ||eta_g||, f_g = sqrt(d_g) / ||eta~_g|| (scaled to median one), by accelerated proximal gradient
# (FISTA with restart) and group soft thresholding; lambda from lambda_max (all groups zero) down to ratio * lambda_max.
group_soft <- function(v, grp, thr) {
  out <- v
  for (g in unique(grp)) { i <- grp == g; nv <- sqrt(sum(v[i]^2)); out[i] <- if (nv <= thr[g]) 0 else v[i] * (1 - thr[g] / nv) }
  out
}
# One group lasso solve: FISTA with adaptive restart from eta0; L = 2 * largest eigenvalue of S.
galasso_core <- function(S, et, grp, f, lam, eta0, L, tol = 1e-13, max_iter = 100000) {
  Se <- drop(S %*% et); x <- eta0; z <- eta0; tk <- 1; conv <- FALSE
  for (it in seq_len(max_iter)) {
    grad <- 2 * (drop(S %*% z) - Se)
    xn <- group_soft(z - grad / L, grp, lam * f / L)
    tn <- (1 + sqrt(1 + 4 * tk^2)) / 2
    if (sum((xn - x) * (z - xn)) > 0) { z <- xn; tn <- 1 } else z <- xn + ((tk - 1) / tn) * (xn - x)   # adaptive restart
    if (max(abs(xn - x)) < tol * (1 + max(abs(et)))) { x <- xn; conv <- TRUE; break }
    x <- xn; tk <- tn
  }
  list(eta = x, converged = conv, iter = it)
}
galasso_lsa_path <- function(Q, groups, X, Z, y, nlambda = 100, ratio = 1e-4, tol = 1e-13, max_iter = 100000) {
  K <- max(groups); grp <- c(groups, groups + K); d <- as.numeric(table(factor(grp, levels = seq_len(2 * K))))
  nrm <- vapply(seq_len(2 * K), function(g) sqrt(sum(Q$eta_tilde[grp == g]^2)), 0)
  f <- sqrt(d) / pmax(nrm, 1e-8); f <- f / median(f)
  S <- Q$XtX; et <- Q$eta_tilde; Se <- drop(S %*% et)
  g0 <- -2 * Se                                           # gradient of the quadratic at eta = 0
  lmax <- max(vapply(seq_len(2 * K), function(g) sqrt(sum(g0[grp == g]^2)) / f[g], 0))
  lams <- lmax * 10^seq(0, log10(ratio), length.out = nlambda)
  L <- 2 * max(eigen(S, symmetric = TRUE, only.values = TRUE)$values); eta <- numeric(length(et))
  lapply(lams, function(lam) {
    sol <- galasso_core(S, et, grp, f, lam, eta, L, tol, max_iter); x <- sol$eta; conv <- sol$converged
    eta <<- x
    par <- jlsa_full_par(Q, x / Q$scale)
    b <- if (all(is.finite(par))) bic_profile_phi(par, X, Z, y) else list(bic = NA, k = NA)
    list(lambda = lam, par = par, eta = x, finite = all(is.finite(par)), converged = conv, bic = b$bic, k = b$k, a = b$a)
  })
}

# KKT violation of a group lasso solution eta at lambda (for check C1): largest relative violation over groups.
galasso_kkt <- function(S, et, grp, f, lam, eta) {
  grad <- 2 * (drop(S %*% eta) - drop(S %*% et))
  v <- vapply(unique(grp), function(g) { i <- grp == g; ne <- sqrt(sum(eta[i]^2))
    if (ne > 0) sqrt(sum((grad[i] + lam * f[g] * eta[i] / ne)^2)) / (lam * f[g]) else max(0, sqrt(sum(grad[i]^2)) / (lam * f[g]) - 1) }, 0)
  max(v)
}

# Restricted Jeffreys refit for a support key (support_key format: count groups 1..K, zero groups K+1..2K).
# Returns the full parameter vector (zeros outside the support), the log-likelihood at the fit and k.
jzinb_refit_key <- function(key, X, Z, y, groups) {
  K <- max(groups); kg <- key_groups(key, K)
  cx <- which(groups %in% kg$count); cz <- which(groups %in% kg$zero)
  f <- tryCatch(jzinb_fit(X[, cx, drop = FALSE], Z[, cz, drop = FALSE], y), error = function(e) list(ok = FALSE, error = conditionMessage(e)))
  if (!isTRUE(f$ok)) return(list(ok = FALSE, key = key, error = f$error))
  p <- ncol(X); q <- ncol(Z); px <- length(cx); pz <- length(cz)
  par <- numeric(p + q + 3)
  par[1] <- f$par[1]; par[1 + cx] <- f$par[1 + seq_len(px)]; par[p + 2] <- f$par[px + 2]
  par[p + 3] <- f$par[px + 3]; par[p + 3 + cz] <- f$par[px + 3 + seq_len(pz)]
  ll <- zinb_loglik(par, X, Z, y)
  list(ok = is.finite(ll), key = key, par = par, ll = ll, k = px + pz, bic = -2 * ll + log(length(y)) * (px + pz),
       converged = isTRUE(f$converged), secs = f$secs)
}
