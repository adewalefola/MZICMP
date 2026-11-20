# Zero-inflated Conway-Maxwell-Poisson (ZICMP) model, rate parametrization (Sellers and Raim 2016):
#   P(Y = y) = lambda^y / (y!)^nu / Z(lambda, nu),  log lambda = beta0 + x'beta,  nu = exp(phi),
#   logit p = gamma0 + z'gamma (structural-zero probability).
# Parameter vector: par = (beta0, beta, phi, gamma0, gamma), the order of code/R/zinb.R.
# Z is a truncated sum j = 0..J with one J for all observations (notes/ZICMP_SPEC.md, Section 1).
# Score and Hessian analytic (the Hessian is checked against the central difference of the score in
# code/scripts/check_zicmp.R).

zicmp_split <- function(par, p, q) {
  list(b0 = par[1], b = par[1 + seq_len(p)], phi = par[p + 2], g0 = par[p + 3], g = par[p + 3 + seq_len(q)])
}

# Truncation point: approximate mode plus 10 approximate SDs plus 20, doubled until the last term is below 1e-16 of
# the largest term for every observation. Above J_max (a trial point with tiny nu or huge lambda) it stops, and the
# log-likelihood is then -Inf, so step halving moves back.
cmp_trunc <- function(eta, nu, y = 0, J_max = 2e4) {
  m <- exp(min(max(eta) / nu, 30))
  J <- ceiling(max(m + 10 * sqrt(m / nu) + 20, max(y) + 20))
  if (J > J_max) stop("cmp_trunc: truncation point above J_max")
  repeat {
    j <- 0:J; lg <- lgamma(j + 1)
    top <- max(eta); last <- J * top - nu * lg[J + 1]
    peak <- max(j * top - nu * lg)
    # the term ratio j -> j + 1 is lambda / (j + 1)^nu, decreasing in j: once below 1, terms fall from there on
    if (last - peak < log(1e-16) && top - nu * log(J + 1) < 0) return(J)
    J <- 2 * J
    if (J > J_max) stop("cmp_trunc: truncation point above J_max")
  }
}

# Log Z, E[Y] and E[log Y!] for each observation (truncated pmf).
cmp_moments <- function(eta, nu, J) {
  j <- 0:J; lg <- lgamma(j + 1)
  L <- outer(eta, j) - matrix(nu * lg, length(eta), J + 1, byrow = TRUE)
  mx <- apply(L, 1, max)
  W <- exp(L - mx)
  s <- rowSums(W)
  M <- (W %*% cbind(j, lg, j^2, j * lg, lg^2)) / s
  list(logZ = mx + log(s), m1 = M[, 1], m2 = M[, 2], v11 = M[, 3] - M[, 1]^2, c12 = M[, 4] - M[, 1] * M[, 2],
       v22 = M[, 5] - M[, 2]^2)
}

zicmp_parts <- function(par, X, Z, y) {
  s <- zicmp_split(par, ncol(X), ncol(Z))
  eta <- s$b0 + drop(X %*% s$b); eta_z <- s$g0 + drop(Z %*% s$g); nu <- exp(s$phi)
  J <- cmp_trunc(eta, nu, y)
  c(list(eta = eta, nu = nu, J = J, pi = plogis(eta_z), log_pi = plogis(eta_z, log.p = TRUE),
         log_1mpi = plogis(-eta_z, log.p = TRUE)), cmp_moments(eta, nu, J))
}

zicmp_loglik <- function(par, X, Z, y) {
  u <- tryCatch(zicmp_parts(par, X, Z, y), error = function(e) NULL)
  if (is.null(u)) return(-Inf)
  z0 <- y == 0
  a1 <- u$log_pi[z0]; a2 <- u$log_1mpi[z0] - u$logZ[z0]
  m <- pmax(a1, a2)
  l0 <- m + log(exp(a1 - m) + exp(a2 - m))
  yp <- y[!z0]
  l1 <- u$log_1mpi[!z0] + yp * u$eta[!z0] - u$nu * lgamma(yp + 1) - u$logZ[!z0]
  sum(l0) + sum(l1)
}

zicmp_score <- function(par, X, Z, y) {
  u <- zicmp_parts(par, X, Z, y); nu <- u$nu
  z0 <- y == 0
  d_c <- numeric(length(y)); d_z <- numeric(length(y)); d_phi <- numeric(length(y))
  yp <- y[!z0]
  d_c[!z0] <- yp - u$m1[!z0]
  d_phi[!z0] <- nu * (u$m2[!z0] - lgamma(yp + 1))
  d_z[!z0] <- -u$pi[!z0]
  # y = 0: r = (1 - pi) f0 / (pi + (1 - pi) f0), f0 = 1 / Z
  r <- plogis(u$log_1mpi[z0] - u$logZ[z0] - u$log_pi[z0])
  d_c[z0] <- -r * u$m1[z0]
  d_phi[z0] <- r * nu * u$m2[z0]
  d_z[z0] <- (1 - r) - u$pi[z0]
  c(sum(d_c), drop(crossprod(X, d_c)), sum(d_phi), sum(d_z), drop(crossprod(Z, d_z)))
}

# Analytic Hessian. With g = log f0 = -log Z: g_eta = -m1, g_phi = nu m2, g_eta,eta = -Var(Y),
# g_eta,phi = nu Cov(Y, log Y!), g_phi,phi = nu m2 - nu^2 Var(log Y!). For y > 0 the count block is that of
# y eta - nu log y! + g; for y = 0, l = log(p + (1 - p) e^g) with r = plogis(g - zeta):
# l_cc' = r g_cc' + r (1 - r) g_c g_c', l_c,zeta = -r (1 - r) g_c, l_zeta,zeta = r (1 - r) - p (1 - p).
zicmp_hessian <- function(par, X, Z, y) {
  u <- zicmp_parts(par, X, Z, y); nu <- u$nu; n <- length(y)
  z0 <- y == 0; lgy <- lgamma(y + 1)
  ge <- -u$m1; gp <- nu * u$m2; gee <- -u$v11; gep <- nu * u$c12; gpp <- nu * u$m2 - nu^2 * u$v22
  hee <- gee; hep <- gep; hpp <- gpp - nu * lgy * (!z0)   # y > 0 (the -nu log y! term enters phi,phi only)
  hzz <- -u$pi * (1 - u$pi); hez <- numeric(n); hpz <- numeric(n)
  r <- plogis(u$log_1mpi[z0] - u$logZ[z0] - u$log_pi[z0]); rr <- r * (1 - r)
  hee[z0] <- r * gee[z0] + rr * ge[z0]^2
  hep[z0] <- r * gep[z0] + rr * ge[z0] * gp[z0]
  hpp[z0] <- r * gpp[z0] + rr * gp[z0]^2
  hez[z0] <- -rr * ge[z0]; hpz[z0] <- -rr * gp[z0]
  hzz[z0] <- rr - u$pi[z0] * (1 - u$pi[z0])
  X1 <- cbind(1, X); Z1 <- cbind(1, Z)
  Hcc <- crossprod(X1, hee * X1); Hcp <- crossprod(X1, hep); Hpp <- sum(hpp)
  Hcz <- crossprod(X1, hez * Z1); Hpz <- crossprod(Z1, hpz); Hzz <- crossprod(Z1, hzz * Z1)
  rbind(cbind(Hcc, Hcp, Hcz), cbind(t(Hcp), Hpp, t(Hpz)), cbind(t(Hcz), Hpz, Hzz))
}

zicmp_hessian_numeric <- function(par, X, Z, y, h = 1e-5) {
  k <- length(par); H <- matrix(0, k, k)
  for (j in seq_len(k)) {
    e <- numeric(k); e[j] <- h * max(1, abs(par[j]))
    H[, j] <- (zicmp_score(par + e, X, Z, y) - zicmp_score(par - e, X, Z, y)) / (2 * e[j])
  }
  (H + t(H)) / 2
}

# Log-density of ZICMP for single values (used by the checks), and an inverse-CDF sampler.
dzicmp_log <- function(y, lambda, nu, p) {
  eta <- log(lambda); J <- cmp_trunc(eta, nu, y, J_max = 1e6)
  mo <- cmp_moments(eta, nu, J)
  lf <- y * eta - nu * lgamma(y + 1) - mo$logZ
  a1 <- if (p > 0) log(p) else -Inf; a2 <- log1p(-p) + lf
  m <- pmax(a1, a2)
  ifelse(y == 0, m + log(exp(a1 - m) + exp(a2 - m)), a2)
}

rzicmp_own <- function(eta, nu, pz) {
  n <- length(eta); J <- cmp_trunc(eta, nu)
  j <- 0:J; lg <- lgamma(j + 1)
  L <- outer(eta, j) - matrix(nu * lg, n, J + 1, byrow = TRUE)
  P <- exp(L - apply(L, 1, max)); P <- P / rowSums(P)
  C <- t(apply(P, 1, cumsum))
  u <- runif(n)
  y <- rowSums(C < u)                 # number of cumulative probabilities below u = the drawn value
  y[runif(n) < pz] <- 0
  y
}

# Newton-Raphson with step halving for any log-likelihood (ll, score, hess functions of par).
newton_ml <- function(par, ll, score, hess, tol = 1e-8, max_iter = 200, pen = NULL) {
  # pen: optional list(d = diagonal penalty vector) for maximizing ll - 0.5 * sum(d * par^2)
  d <- if (is.null(pen)) 0 * par else pen$d
  f <- function(b) ll(b) - 0.5 * sum(d * b^2)
  val <- f(par); conv <- FALSE; it <- 0
  while (it < max_iter) {
    it <- it + 1
    g <- score(par) - d * par
    H <- -hess(par) + diag(d, length(par))
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step)) || sum(step * g) <= 0) step <- g / max(1, sqrt(sum(g^2)))
    s <- 1; new <- par + step; nv <- f(new)
    while ((!is.finite(nv) || nv < val - 1e-12) && s > 1e-10) { s <- s / 2; new <- par + s * step; nv <- f(new) }
    if (!is.finite(nv) || nv < val - 1e-12) break
    done <- abs(nv - val) < tol * (1 + abs(val)) && max(abs(new - par)) < 1e-6
    par <- new; val <- nv
    if (done) { conv <- TRUE; break }
  }
  g <- score(par) - d * par
  list(par = par, value = val, loglik = ll(par), converged = conv && max(abs(g)) < 1e-4, max_score = max(abs(g)),
       iter = it)
}

# Newton with a positive-definite shift (notes/ZICMP_MLE_SPEC.md): when -Hessian is not positive definite, mu I is
# added (mu = 1e-6, 1e-5, ... times the largest diagonal entry) instead of falling back to a gradient step. Same step
# halving and convergence rule as newton_ml. Used by zicmp_mle only; newton_ml (the group BAR ridge start) is unchanged.
newton_ml_pd <- function(par, ll, score, hess, tol = 1e-8, max_iter = 500, diverge = 15) {
  val <- ll(par); conv <- FALSE; it <- 0; shifted <- 0
  while (it < max_iter) {
    it <- it + 1
    g <- score(par); H <- -hess(par); mu <- 0
    R <- tryCatch(chol(H), error = function(e) NULL)
    while (is.null(R)) {
      mu <- if (mu == 0) 1e-6 * max(abs(diag(H)), 1) else 10 * mu
      R <- tryCatch(chol(H + diag(mu, nrow(H))), error = function(e) NULL)
      if (mu > 1e8 * max(abs(diag(H)), 1)) break
    }
    if (is.null(R)) break
    if (mu > 0) shifted <- shifted + 1
    step <- backsolve(R, forwardsolve(t(R), g))
    if (any(!is.finite(step))) break
    s <- 1; new <- par + step; nv <- ll(new)
    while ((!is.finite(nv) || nv < val - 1e-12) && s > 1e-10) { s <- s / 2; new <- par + s * step; nv <- ll(new) }
    if (!is.finite(nv) || nv < val - 1e-12) break
    done <- abs(nv - val) < tol * (1 + abs(val)) && max(abs(new - par)) < 1e-6
    par <- new; val <- nv
    if (done) { conv <- TRUE; break }
  }
  g <- score(par); ms <- max(abs(g)); converged <- conv && ms < 1e-4
  list(par = par, value = val, loglik = val, converged = converged, max_score = ms, iter = it, shifted = shifted,
       status = if (converged) "converged" else if (max(abs(par)) > diverge) "MLE may not exist (diverging parameters)" else "not converged")
}

# ZICMP MLE from a ZIP start (pscl::zeroinfl, poisson, phi = 0) unless `start` is given. Since 2026-11-07 it uses
# newton_ml_pd (before: newton_ml; notes/ZICMP_MLE_SPEC.md).
zicmp_start <- function(X, Z, y) {
  d <- data.frame(y = y, setNames(as.data.frame(X), paste0("x", seq_len(ncol(X)))),
                  setNames(as.data.frame(Z), paste0("z", seq_len(ncol(Z)))))
  f <- as.formula(paste("y ~", paste0("x", seq_len(ncol(X)), collapse = " + "), "|",
                        paste0("z", seq_len(ncol(Z)), collapse = " + ")))
  fit <- suppressWarnings(pscl::zeroinfl(f, data = d, dist = "poisson", link = "logit"))
  unname(c(fit$coefficients$count, 0, fit$coefficients$zero))
}

zicmp_mle <- function(X, Z, y, start = NULL, ...) {
  if (is.null(start)) start <- zicmp_start(X, Z, y)
  newton_ml_pd(start, function(b) zicmp_loglik(b, X, Z, y), function(b) zicmp_score(b, X, Z, y),
               function(b) zicmp_hessian(b, X, Z, y), ...)
}
