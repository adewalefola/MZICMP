# MZICMP with the mode-centred CMP series (notes/MZICMP2_SPEC.md, Part A). Source after zicmp.R and mzicmp.R, which
# are not changed: this file adds new functions (suffix 2) and uses mz_split, mz_eta, mz_info_w and newton_ml_pd.
# The C++ series is code/src/cmp_series.cpp (compiled library cached in code/src/.build).
Rcpp::sourceCpp("code/src/cmp_series.cpp", cacheDir = "code/src/.build")

CMP2_EPS <- 1e-20; CMP2_WMAX <- 1e7

# Moments of (Y, log Y!) at (t, nu) per observation, with the centred log-density at y (if given).
cmp_mom2 <- function(t, nu, y = numeric(0), third = TRUE) {
  M <- cmp_series_cpp(t, nu, if (length(y) == length(t)) as.numeric(y) else numeric(0), third, CMP2_EPS, CMP2_WMAX)
  if (any(M$err != 0)) stop(if (any(M$err == 2)) "cmp_series: series window above cap" else "cmp_series: mode above 1e15")
  M
}

# t(mu, nu) with |log m - log mu| < tol (Part A.2, step 6): vectorized Newton on log m (dm/dt = Var Y, steps bounded
# by 2) from t0 or the approximate start cmp_t_start; a trial t beyond the series limits (mode or window cap) is backed
# off by halving the step (as in cmp_solve_fast). Rows not converged after max_iter steps get a per-row Newton
# safeguarded by a bracket with bisection, where a t beyond the limits counts as an upper bracket. The only error is
# a root that is itself beyond the limits.
cmp_mom2_try <- function(t, nu) cmp_series_cpp(t, nu, numeric(0), FALSE, CMP2_EPS, CMP2_WMAX)
cmp_solve_t2 <- function(mu, nu, y = numeric(0), tol = 1e-12, max_iter = 100, t0 = NULL) {
  if (any(!is.finite(mu)) || any(mu <= 0) || !is.finite(nu) || nu <= 0) stop("cmp_solve_t2: invalid mean or dispersion")
  n <- length(mu); ts <- cmp_t_start(mu, nu); t <- ts; M <- cmp_mom2_try(t, nu)
  if (!is.null(t0) && length(t0) == n && all(is.finite(t0))) {             # per row, the closer of the warm and the approximate start
    near <- which(abs(t0 - ts) <= 2)                                         # a warm start far from the approximation is not tried
    if (length(near)) {
      M0 <- cmp_mom2_try(t0[near], nu); e0 <- abs(log(M0$m) - log(mu[near])); e1 <- abs(log(M$m[near]) - log(mu[near]))
      u <- M0$err == 0 & is.finite(e0) & (M$err[near] != 0 | !is.finite(e1) | e0 < e1); use0 <- near[u]
      if (length(use0)) { t[use0] <- t0[use0]; for (z in names(M)) M[[z]][use0] <- M0[[z]][u] }
    }
  }
  k <- 0
  while (any(M$err != 0) && k < 60) { i <- which(M$err != 0); t[i] <- t[i] - 1; k <- k + 1
    Mi <- cmp_mom2_try(t[i], nu); for (z in names(M)) M[[z]][i] <- Mi[[z]] }
  done <- rep(FALSE, n)
  if (all(M$err == 0)) for (it in seq_len(max_iter)) {
    err <- log(M$m) - log(mu); done <- is.finite(err) & abs(err) < tol
    if (all(done)) break
    i <- which(!done); st <- pmax(pmin(-err[i] * M$m[i] / M$V[i], 2), -2); st[!is.finite(st)] <- -1
    for (h in 0:40) {
      Mi <- cmp_mom2_try(t[i] + st, nu); bad <- Mi$err != 0
      if (!any(bad)) break
      st[bad] <- st[bad] / 2
    }
    if (any(Mi$err != 0)) break
    t[i] <- t[i] + st; for (z in names(M)) M[[z]][i] <- Mi[[z]]
  }
  if (!all(done)) for (i in which(!done)) t[i] <- cmp_solve_row2(mu[i], nu, tol, ts[i])
  list(t = t)
}
cmp_solve_row2 <- function(mu, nu, tol, t) {
  f <- function(t) { M <- cmp_mom2_try(t, nu); if (M$err != 0) NULL else c(log(M$m) - log(mu), M$m / M$V) }
  lo <- -Inf; hi <- Inf; v <- f(t); k <- 0
  while (is.null(v) && k < 200) { hi <- t; t <- t - 1; k <- k + 1; v <- f(t) }
  if (is.null(v)) stop("cmp_solve_t2: series window above cap")
  for (it in 1:500) {
    if (abs(v[1]) < tol) return(t)
    if (v[1] < 0) lo <- t else hi <- t
    tn <- t - max(min(v[1] / v[2], 2), -2)
    if (!is.finite(tn) || !(tn > lo && tn < hi)) tn <- if (is.finite(lo) && is.finite(hi)) (lo + hi) / 2 else if (is.finite(hi)) hi - 1 else lo + 1
    vn <- f(tn)
    while (is.null(vn)) {
      hi <- tn
      if (is.finite(lo) && hi - lo < 1e-13 * (1 + abs(hi))) stop("cmp_solve_t2: series window above cap")
      tn <- if (is.finite(lo)) (lo + hi) / 2 else tn - 1; vn <- f(tn)
    }
    t <- tn; v <- vn
  }
  stop("cmp_solve_t2: no convergence")
}

# Everything per observation at par (as mz_parts), with the centred log-density lfy and E log Y! - log y! (elmy).
mz2_parts <- function(par, X, Z, y, third = TRUE, t0 = NULL) {
  s <- mz_split(par, ncol(X), ncol(Z)); nu <- exp(s$phi)
  ev <- s$b0 + drop(X %*% s$b); ez <- s$g0 + drop(Z %*% s$g)
  log_pi <- plogis(ez, log.p = TRUE); log_1mpi <- plogis(-ez, log.p = TRUE); mu <- exp(ev - log_1mpi)
  so <- cmp_solve_t2(mu, nu, t0 = t0); M <- cmp_mom2(so$t, nu, y, third)
  c(list(ev = ev, ez = ez, nu = nu, pi = plogis(ez), log_pi = log_pi, log_1mpi = log_1mpi, mu = mu, t = so$t, elmy = M$eg - M$dlgy), M)
}

mz2_loglik_parts <- function(u, y) {
  z0 <- y == 0
  a1 <- u$log_pi[z0]; a2 <- u$log_1mpi[z0] + u$lfy[z0]; m <- pmax(a1, a2)
  sum(m + log(exp(a1 - m) + exp(a2 - m))) + sum(u$log_1mpi[!z0] + u$lfy[!z0])
}
mz2_loglik <- function(par, X, Z, y) {
  u <- tryCatch(mz2_parts(par, X, Z, y, third = FALSE), error = function(e) NULL)
  if (is.null(u)) return(-Inf)
  mz2_loglik_parts(u, y)
}

# As mz_obs_derivs, with E log Y! - log y! taken from the centred series (elmy) instead of el - lgamma(y + 1).
mz2_obs_derivs <- function(u, y) {
  nu <- u$nu; mu <- u$mu; V <- u$V; pi <- u$pi; z0 <- y == 0; d <- y - mu
  ts <- mu / V; tn <- u$C / V
  tss <- (mu - u$k3 * ts^2) / V; tsn <- (u$k21 * ts - u$k3 * ts * tn) / V; tnn <- (2 * u$k21 * tn - u$k3 * tn^2 - u$k12) / V
  Gs <- d * ts; Gn <- d * tn + u$elmy; Gss <- -mu^2 / V + d * tss; Gsn <- d * tsn; Gnn <- d * tnn + u$C^2 / V - u$W
  Gp <- nu * Gn; Gsp <- nu * Gsn; Gpp <- nu^2 * Gnn + nu * Gn
  gv <- Gs; gz <- Gs * pi; gp <- Gp
  gvv <- Gss; gvz <- Gss * pi; gzz <- Gss * pi^2 + Gs * pi * (1 - pi); gvp <- Gsp; gzp <- Gsp * pi; gpp <- Gpp
  lv <- gv; lz <- -pi + gz; lp <- gp
  lvv <- gvv; lvz <- gvz; lzz <- -pi * (1 - pi) + gzz; lvp <- gvp; lzp <- gzp; lpp <- gpp
  if (any(z0)) {
    g <- u$lfy[z0]; r <- plogis(g - u$ez[z0]); rr <- r * (1 - r); hz <- (1 - r) - pi[z0]; hzz <- rr - pi[z0] * (1 - pi[z0])
    a <- function(v) v[z0]
    lv[z0] <- r * a(gv); lz[z0] <- r * a(gz) + hz; lp[z0] <- r * a(gp)
    lvv[z0] <- rr * a(gv)^2 + r * a(gvv)
    lvz[z0] <- rr * a(gv) * a(gz) + r * a(gvz) - rr * a(gv)
    lvp[z0] <- rr * a(gv) * a(gp) + r * a(gvp)
    lzz[z0] <- rr * a(gz)^2 + r * a(gzz) - 2 * rr * a(gz) + hzz
    lzp[z0] <- rr * a(gz) * a(gp) + r * a(gzp) - rr * a(gp)
    lpp[z0] <- rr * a(gp)^2 + r * a(gpp)
  }
  list(lv = lv, lz = lz, lp = lp, lvv = lvv, lvz = lvz, lvp = lvp, lzz = lzz, lzp = lzp, lpp = lpp)
}
mz2_score_parts <- function(u, X, Z, y) {
  D <- mz2_obs_derivs(u, y)
  c(sum(D$lv), drop(crossprod(X, D$lv)), sum(D$lp), sum(D$lz), drop(crossprod(Z, D$lz)))
}
mz2_hessian_parts <- function(u, X, Z, y) {
  D <- mz2_obs_derivs(u, y); X1 <- cbind(1, X); Z1 <- cbind(1, Z)
  Hcc <- crossprod(X1, D$lvv * X1); Hcp <- crossprod(X1, D$lvp); Hpp <- sum(D$lpp)
  Hcz <- crossprod(X1, D$lvz * Z1); Hpz <- crossprod(Z1, D$lzp); Hzz <- crossprod(Z1, D$lzz * Z1)
  rbind(cbind(Hcc, Hcp, Hcz), cbind(t(Hcp), Hpp, t(Hpz)), cbind(t(Hcz), Hpz, Hzz))
}
mz2_score <- function(par, X, Z, y) mz2_score_parts(mz2_parts(par, X, Z, y), X, Z, y)
mz2_hessian <- function(par, X, Z, y) mz2_hessian_parts(mz2_parts(par, X, Z, y), X, Z, y)

# Likelihood object (as mz_lik): parts cached for the last parameter vector, rate solve warm-started.
mz2_lik <- function(X, Z, y) {
  last <- NULL; lu <- NULL; tw <- NULL
  get <- function(b, third) {
    if (is.null(last) || !identical(b, last) || (third && is.null(lu$k3) || (third && anyNA(lu$k3)))) {
      lu <<- mz2_parts(b, X, Z, y, third = third, t0 = tw); last <<- b; tw <<- lu$t }
    lu }
  list(ll = function(b) { u <- tryCatch(get(b, FALSE), error = function(e) NULL); if (is.null(u)) -Inf else mz2_loglik_parts(u, y) },
       score = function(b) mz2_score_parts(get(b, TRUE), X, Z, y),
       hess = function(b) mz2_hessian_parts(get(b, TRUE), X, Z, y))
}

# Expected information weights of the coefficients given nu (as mz_weights), with the new series.
mz2_weights <- function(ev, ez, phi, t0 = NULL) {
  nu <- exp(phi); pi <- plogis(ez); mu <- exp(ev - plogis(-ez, log.p = TRUE))
  so <- cmp_solve_t2(mu, nu, t0 = t0); M <- cmp_mom2(so$t, nu, third = FALSE)
  f0 <- exp(-M$logZ); a <- mu^2 / M$V; P0 <- pi + (1 - pi) * f0; r0 <- (1 - pi) * f0 / P0; e0 <- (1 - r0) - pi - pi * r0 * a
  S2 <- a - f0 * a^2; S1 <- f0 * a; S0 <- 1 - f0
  w <- cbind(vv = (1 - pi) * S2 + P0 * r0^2 * a^2,
        vz = (1 - pi) * pi * (S2 - S1) - P0 * r0 * a * e0,
        zz = (1 - pi) * pi^2 * (S2 - 2 * S1 + S0) + P0 * e0^2)
  attr(w, "t") <- so$t; w
}
mz2_info <- function(par, X, Z) { e <- mz_eta(par, X, Z); mz_info_w(mz2_weights(e$ev, e$ez, e$phi), X, Z) }

# Sampler (Part A.2, step 7): structural zeros with probability pi, otherwise inverse CDF over the series window.
rmzicmp2 <- function(ev, ez, nu) {
  n <- length(ev); pi <- plogis(ez); mu <- exp(ev) / (1 - pi)
  so <- cmp_solve_t2(mu, nu)
  d <- cmp_sample_cpp(so$t, nu, runif(n), CMP2_EPS, CMP2_WMAX); if (any(d$err != 0)) stop("rmzicmp2: series window above cap")
  y <- d$y; y[runif(n) < pi] <- 0
  list(y = as.integer(y), t = so$t)
}
