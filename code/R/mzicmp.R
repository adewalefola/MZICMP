# Marginalized zero-inflated Conway-Maxwell-Poisson (MZICMP) model (notes/MZICMP_SPEC.md, Sections 1-2).
#   logit pi = gamma0 + z'gamma (structural-zero probability), log v = beta0 + x'beta (overall mean v = E(Y)),
#   Y = 0 with probability pi, otherwise CMP with mean mu = v / (1 - pi) and dispersion nu = exp(phi).
# Parameter vector par = (beta0, beta, phi, gamma0, gamma), the order of code/R/zinb.R and zicmp.R.
# The CMP rate lambda_c (t = log lambda_c) is solved from the mean. Needs code/R/zicmp.R (cmp_trunc, newton_ml_pd).
# Relation to Zhang et al. (2026, JRSS A, eqs 8-10): their phi = 1 - pi, their gamma = -gamma, their r = nu.

mz_split <- function(par, p, q) list(b0 = par[1], b = par[1 + seq_len(p)], phi = par[p + 2], g0 = par[p + 3], g = par[p + 3 + seq_len(q)])

# Moments of (Y, L = log Y!) under CMP(t, nu) truncated at J: log Z, m = E Y, EL, V = Var Y, C = Cov(Y, L), W = Var L
# and, if third = TRUE, k3 = E(Y - m)^3, k21 = E(Y - m)^2 (L - EL), k12 = E(Y - m)(L - EL)^2 (from central deviations).
cmp_mom <- function(t, nu, J, third = TRUE) {
  j <- 0:J; lg <- lgamma(j + 1); n <- length(t)
  L <- outer(t, j) - matrix(nu * lg, n, J + 1, byrow = TRUE)
  mx <- L[cbind(seq_len(n), max.col(L, ties.method = "first"))]
  P <- exp(L - mx); s <- rowSums(P); P <- P / s
  m <- drop(P %*% j); el <- drop(P %*% lg)
  D1 <- matrix(j, n, J + 1, byrow = TRUE) - m; D2 <- matrix(lg, n, J + 1, byrow = TRUE) - el
  PD1 <- P * D1; PD2 <- P * D2
  out <- list(logZ = mx + log(s), m = m, el = el, V = rowSums(PD1 * D1), C = rowSums(PD1 * D2), W = rowSums(PD2 * D2))
  if (third) { out$k3 <- rowSums(PD1 * D1 * D1); out$k21 <- rowSums(PD1 * D1 * D2); out$k12 <- rowSums(PD1 * D2 * D2) }
  out
}

# The same moments with the observations grouped by the size of their truncation point. For a common nu the
# truncation point grows with t, so rows are ranked by t and grouped from the top as 1, 2, 4, 8, ... rows; each group
# gets its own J from cmp_trunc (the 1e-16 tail rule at the group's largest rate, and J >= max y + 20). The values
# equal those of one common J up to the truncated tails; only the work changes (one observation with a long tail no
# longer sets J for all). J is returned per observation.
cmp_mom_b <- function(t, nu, y = 0, J_max = 2e4, third = TRUE) {
  n <- length(t); yv <- if (length(y) == n) y else rep(y[1], n)
  key <- floor(log2(n + 1 - rank(t, ties.method = "first")))
  nm <- c("logZ", "m", "el", "V", "C", "W", if (third) c("k3", "k21", "k12"))
  out <- setNames(lapply(nm, function(z) numeric(n)), nm); Jv <- integer(n)
  for (k in unique(key)) {
    i <- which(key == k); J <- cmp_trunc(t[i], nu, yv[i], J_max)
    M <- cmp_mom(t[i], nu, J, third)
    for (z in nm) out[[z]][i] <- M[[z]]
    Jv[i] <- J
  }
  out$J <- Jv; out
}

# t(mu, nu): m(t, nu) = mu with tolerance 1e-12 on |log m - log mu|. Returns t, J per observation and the moments
# (without third moments) at the returned t. t0: optional warm start (a previous solution).
# Three stages (2026-11-10, code tests before Stage 0; the solution is the same root in every stage):
#  1. vectorized Newton on log m (dm/dt = Var Y, steps bounded by 2) from t0; a trial t whose series would need more
#     than J_max terms is backed off (start lowered, overshooting step halved, at most 8 halvings per step and 5
#     steps with halving), otherwise the stage gives up;
#  2. the same from the approximate start of Section 1.1;
#  3. per observation (largest mean first), Newton safeguarded by a bracket [lo, hi] with bisection, where hi is any t
#     with m > mu or a series above J_max. Only a root that itself needs more than J_max terms is an error.
cmp_t_start <- function(mu, nu) { a <- mu + (nu - 1) / (2 * nu); if (nu < 0.05) log(mu / (1 + mu)) else nu * log(ifelse(a > mu / 2, a, mu / 2)) }
cmp_solve_fast <- function(mu, nu, y, J_max, tol, max_iter, t) {
  mom <- function(t) tryCatch(cmp_mom_b(t, nu, y, J_max, third = FALSE), error = function(e) NULL)
  M <- mom(t); k <- 0
  while (is.null(M) && k < 60) { t <- t - 1; k <- k + 1; M <- mom(t) }
  if (is.null(M)) return(NULL)
  halved <- 0
  for (it in seq_len(max_iter)) {
    err <- log(M$m) - log(mu)
    if (all(is.finite(err)) && max(abs(err)) < tol) return(list(t = t, J = M$J, iter = it, M = M))
    if (any(!is.finite(err)) || any(!is.finite(M$V)) || any(M$V <= 0)) return(NULL)
    st <- pmax(pmin(-err * M$m / M$V, 2), -2)
    for (h in 0:8) { tn <- t + st / 2^h; Mn <- mom(tn); if (!is.null(Mn)) break }
    if (is.null(Mn)) return(NULL)
    if (h > 0) { halved <- halved + 1; if (halved > 5) return(NULL) }
    t <- tn; M <- Mn
  }
  NULL
}
cmp_solve_row <- function(mu, nu, y, J_max, tol, t) {
  mom1 <- function(t) tryCatch(cmp_mom_b(t, nu, y, J_max, third = FALSE), error = function(e) NULL)
  lo <- -Inf; hi <- Inf; M <- mom1(t); k <- 0
  while (is.null(M) && k < 200) { hi <- t; t <- t - 1; k <- k + 1; M <- mom1(t) }
  if (is.null(M)) return(NULL)
  for (it in 1:300) {
    err <- log(M$m) - log(mu)
    if (!is.finite(err) || !is.finite(M$V) || M$V <= 0) return(NULL)
    if (abs(err) < tol) return(t)
    if (err < 0) lo <- t else hi <- t
    tn <- t - max(min(err * M$m / M$V, 2), -2)
    if (!(tn > lo && tn < hi)) tn <- if (is.finite(lo) && is.finite(hi)) (lo + hi) / 2 else if (is.finite(hi)) hi - 1 else lo + 1
    Mn <- mom1(tn)
    while (is.null(Mn)) {
      hi <- tn
      if (is.finite(lo) && hi - lo < 1e-13 * (1 + abs(hi))) return(NULL)
      tn <- if (is.finite(lo)) (lo + hi) / 2 else tn - 1
      Mn <- mom1(tn)
    }
    t <- tn; M <- Mn
  }
  NULL
}
cmp_solve_t <- function(mu, nu, y = 0, J_max = 2e4, tol = 1e-12, max_iter = 100, t0 = NULL) {
  if (any(!is.finite(mu)) || any(mu <= 0) || !is.finite(nu) || nu <= 0) stop("cmp_solve_t: invalid mean or dispersion")
  if (!is.null(t0) && length(t0) == length(mu) && all(is.finite(t0))) {
    r <- cmp_solve_fast(mu, nu, y, J_max, tol, max_iter, t0); if (!is.null(r)) return(r) }
  ts <- cmp_t_start(mu, nu)
  r <- cmp_solve_fast(mu, nu, y, J_max, tol, max_iter, ts); if (!is.null(r)) return(r)
  yv <- if (length(y) == length(mu)) y else rep(y[1], length(mu)); t <- numeric(length(mu))
  for (i in order(mu, decreasing = TRUE)) {
    ti <- cmp_solve_row(mu[i], nu, yv[i], J_max, tol, ts[i]); if (is.null(ti)) stop("cmp_solve_t: truncation point above J_max")
    t[i] <- ti
  }
  M <- tryCatch(cmp_mom_b(t, nu, y, J_max, third = FALSE), error = function(e) NULL)
  if (is.null(M)) stop("cmp_solve_t: truncation point above J_max")
  list(t = t, J = M$J, iter = NA, M = M)
}

# Everything per observation at par: linear predictors, pi, mu, t and the CMP moments at the solved t.
mz_parts <- function(par, X, Z, y, J_max = 2e4, third = TRUE, t0 = NULL) {
  s <- mz_split(par, ncol(X), ncol(Z)); nu <- exp(s$phi)
  ev <- s$b0 + drop(X %*% s$b); ez <- s$g0 + drop(Z %*% s$g)
  log_pi <- plogis(ez, log.p = TRUE); log_1mpi <- plogis(-ez, log.p = TRUE)
  ls <- ev - log_1mpi; mu <- exp(ls)                                # log mu = eta_v + log(1 + exp(eta_z))
  so <- cmp_solve_t(mu, nu, y, J_max, t0 = t0)
  M <- if (third) cmp_mom_b(so$t, nu, y, J_max, TRUE) else so$M
  c(list(ev = ev, ez = ez, nu = nu, pi = plogis(ez), log_pi = log_pi, log_1mpi = log_1mpi, mu = mu, t = so$t), M)
}

mz_loglik_parts <- function(u, y) {
  z0 <- y == 0
  a1 <- u$log_pi[z0]; a2 <- u$log_1mpi[z0] - u$logZ[z0]; m <- pmax(a1, a2)
  yp <- y[!z0]
  sum(m + log(exp(a1 - m) + exp(a2 - m))) + sum(u$log_1mpi[!z0] + yp * u$t[!z0] - u$nu * lgamma(yp + 1) - u$logZ[!z0])
}
mz_loglik <- function(par, X, Z, y) {
  u <- tryCatch(mz_parts(par, X, Z, y, third = FALSE), error = function(e) NULL)
  if (is.null(u)) return(-Inf)
  mz_loglik_parts(u, y)
}

# Per-observation first and second derivatives of l in (eta_v, eta_z, phi) (spec Section 1.2).
mz_obs_derivs <- function(u, y) {
  nu <- u$nu; mu <- u$mu; V <- u$V; pi <- u$pi; z0 <- y == 0; Ly <- lgamma(y + 1); d <- y - mu
  ts <- mu / V; tn <- u$C / V
  tss <- (mu - u$k3 * ts^2) / V; tsn <- (u$k21 * ts - u$k3 * ts * tn) / V; tnn <- (2 * u$k21 * tn - u$k3 * tn^2 - u$k12) / V
  Gs <- d * ts; Gn <- d * tn + u$el - Ly; Gss <- -mu^2 / V + d * tss; Gsn <- d * tsn; Gnn <- d * tnn + u$C^2 / V - u$W
  Gp <- nu * Gn; Gsp <- nu * Gsn; Gpp <- nu^2 * Gnn + nu * Gn
  # g = G(s(eta_v, eta_z), phi): ds/deta_v = 1, ds/deta_z = pi, d2s/deta_z2 = pi (1 - pi)
  gv <- Gs; gz <- Gs * pi; gp <- Gp
  gvv <- Gss; gvz <- Gss * pi; gzz <- Gss * pi^2 + Gs * pi * (1 - pi); gvp <- Gsp; gzp <- Gsp * pi; gpp <- Gpp
  # y > 0: l = log(1 - pi) + g
  lv <- gv; lz <- -pi + gz; lp <- gp
  lvv <- gvv; lvz <- gvz; lzz <- -pi * (1 - pi) + gzz; lvp <- gvp; lzp <- gzp; lpp <- gpp
  # y = 0: l = h(eta_z, g) = log(pi + (1 - pi) e^g), r = plogis(g - eta_z)
  if (any(z0)) {
    g <- -u$logZ[z0]; r <- plogis(g - u$ez[z0]); rr <- r * (1 - r); hz <- (1 - r) - pi[z0]; hzz <- rr - pi[z0] * (1 - pi[z0])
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

mz_score_parts <- function(u, X, Z, y) {
  D <- mz_obs_derivs(u, y)
  c(sum(D$lv), drop(crossprod(X, D$lv)), sum(D$lp), sum(D$lz), drop(crossprod(Z, D$lz)))
}
mz_hessian_parts <- function(u, X, Z, y) {
  D <- mz_obs_derivs(u, y); X1 <- cbind(1, X); Z1 <- cbind(1, Z)
  Hcc <- crossprod(X1, D$lvv * X1); Hcp <- crossprod(X1, D$lvp); Hpp <- sum(D$lpp)
  Hcz <- crossprod(X1, D$lvz * Z1); Hpz <- crossprod(Z1, D$lzp); Hzz <- crossprod(Z1, D$lzz * Z1)
  rbind(cbind(Hcc, Hcp, Hcz), cbind(t(Hcp), Hpp, t(Hpz)), cbind(t(Hcz), Hpz, Hzz))
}
mz_score <- function(par, X, Z, y) mz_score_parts(mz_parts(par, X, Z, y), X, Z, y)
mz_hessian <- function(par, X, Z, y) mz_hessian_parts(mz_parts(par, X, Z, y), X, Z, y)

# Likelihood object for grbar_one / cycbar_one / newton_ml_pd. Speed-ups only (the same numbers as mz_loglik,
# mz_score, mz_hessian up to the 1e-12 tolerance of the rate solve; checked in check_mzicmp.R): the parts of the last
# parameter vector are cached, third moments are computed only for the score and Hessian, and the rate solve is
# warm-started from the last solution.
mz_lik <- function(X, Z, y) {
  last <- NULL; lu <- NULL; tw <- NULL
  get <- function(b, third) {
    if (is.null(last) || !identical(b, last) || (third && is.null(lu$k3))) {
      lu <<- mz_parts(b, X, Z, y, third = third, t0 = tw); last <<- b; tw <<- lu$t }
    lu }
  list(ll = function(b) { u <- tryCatch(get(b, FALSE), error = function(e) NULL); if (is.null(u)) -Inf else mz_loglik_parts(u, y) },
       score = function(b) mz_score_parts(get(b, TRUE), X, Z, y),
       hess = function(b) mz_hessian_parts(get(b, TRUE), X, Z, y))
}

# Expected information of the coefficients given nu: per-observation weights (spec Section 1.3).
mz_weights <- function(ev, ez, phi) {
  nu <- exp(phi); pi <- plogis(ez); mu <- exp(ev - plogis(-ez, log.p = TRUE))
  so <- cmp_solve_t(mu, nu); M <- so$M
  f0 <- exp(-M$logZ); a <- mu^2 / M$V; P0 <- pi + (1 - pi) * f0; r0 <- (1 - pi) * f0 / P0; e0 <- (1 - r0) - pi - pi * r0 * a
  S2 <- a - f0 * a^2; S1 <- f0 * a; S0 <- 1 - f0
  cbind(vv = (1 - pi) * S2 + P0 * r0^2 * a^2,
        vz = (1 - pi) * pi * (S2 - S1) - P0 * r0 * a * e0,
        zz = (1 - pi) * pi^2 * (S2 - 2 * S1 + S0) + P0 * e0^2)
}
mz_eta <- function(par, X, Z) { s <- mz_split(par, ncol(X), ncol(Z)); list(ev = s$b0 + drop(X %*% s$b), ez = s$g0 + drop(Z %*% s$g), phi = s$phi) }
mz_info_w <- function(w, X, Z) {
  C <- cbind(1, X); Z1 <- cbind(1, Z)
  rbind(cbind(crossprod(C, C * w[, "vv"]), crossprod(C, Z1 * w[, "vz"])),
        cbind(crossprod(Z1, C * w[, "vz"]), crossprod(Z1, Z1 * w[, "zz"])))
}
mz_info <- function(par, X, Z) { e <- mz_eta(par, X, Z); mz_info_w(mz_weights(e$ev, e$ez, e$phi), X, Z) }

mz_jobj <- function(par, X, Z, y) {
  ll <- mz_loglik(par, X, Z, y); if (!is.finite(ll)) return(-Inf)
  I <- tryCatch(mz_info(par, X, Z), error = function(e) NULL); if (is.null(I) || any(!is.finite(I))) return(-Inf)
  R <- tryCatch(chol((I + t(I)) / 2), error = function(e) NULL); if (is.null(R)) return(-Inf)
  ll + sum(log(diag(R)))                                             # (1/2) log det I
}
mz_jgrad <- function(par, X, Z, y, h = 1e-5) {
  e <- mz_eta(par, X, Z); C <- cbind(1, X); Z1 <- cbind(1, Z)
  I <- mz_info_w(mz_weights(e$ev, e$ez, e$phi), X, Z); M <- chol2inv(chol((I + t(I)) / 2))
  kc <- ncol(C); ic <- seq_len(kc); iz <- kc + seq_len(ncol(Z1))
  hcc <- rowSums((C %*% M[ic, ic]) * C); hcz <- rowSums((C %*% M[ic, iz]) * Z1); hzz <- rowSums((Z1 %*% M[iz, iz]) * Z1)
  dw <- function(dv, dz, dp) (mz_weights(e$ev + dv, e$ez + dz, e$phi + dp) - mz_weights(e$ev - dv, e$ez - dz, e$phi - dp)) / (2 * h)
  tr <- function(D) D[, "vv"] * hcc + 2 * D[, "vz"] * hcz + D[, "zz"] * hzz
  t_v <- tr(dw(h, 0, 0)); t_z <- tr(dw(0, h, 0)); t_p <- tr(dw(0, 0, h))
  mz_score(par, X, Z, y) + 0.5 * c(drop(crossprod(C, t_v)), sum(t_p), drop(crossprod(Z1, t_z)))
}

# Starts and auxiliary fits (spec Section 2).
mz_null_start <- function(y, p, q) c(log(mean(y)), rep(0, p), 0, min(4, max(-4, qlogis(mean(y == 0)) - 1)), rep(0, q))
mz_restrict <- function(lik, full, idx) {
  put <- function(b) { f <- full; f[idx] <- b; f }
  list(ll = function(b) lik$ll(put(b)), score = function(b) lik$score(put(b))[idx], hess = function(b) lik$hess(put(b))[idx, idx, drop = FALSE], put = put)
}
# Amendment 2 of notes/MZICMP_SPEC.md: phi restricted to [-6, 3] (the profile range of Section 3). With all slopes at
# zero the CMP likelihood usually keeps rising toward the geometric limit nu -> 0 and has no maximum; then phi = -6
# and (beta0, gamma0) are maximized with phi fixed.
# Computed as a profile (code test before Stage 0: L-BFGS-B stopped on a -Inf log-likelihood): for each phi,
# (beta0, gamma0) by Newton; phi by golden section over [-6, 3]; then Newton on all three from there if phi is inside.
mz_null_fit <- function(X, Z, y, lik = mz_lik(X, Z, y)) {
  p <- ncol(X); q <- ncol(Z); st <- mz_null_start(y, p, q); i2 <- c(1, p + 3); cur <- st[i2]
  fit2 <- function(ph, s2) { b <- st; b[p + 2] <- ph; R2 <- mz_restrict(lik, b, i2)
    f <- tryCatch(newton_ml_pd(s2, R2$ll, R2$score, R2$hess, max_iter = 200), error = function(e) NULL)
    if (is.null(f) || !is.finite(f$value)) NULL else c(f, list(full = R2$put(f$par))) }
  prof <- function(ph) { f <- fit2(ph, cur); if (is.null(f)) return(-1e300); cur <<- f$par; f$value }
  o <- optimize(prof, c(-6, 3), maximum = TRUE, tol = 1e-6)
  lo <- fit2(-6, cur)
  if (!is.null(lo) && (o$maximum < -6 + 1e-3 || lo$value >= o$objective))
    return(list(par = lo$full, converged = isTRUE(lo$converged), max_score = lo$max_score, phi_at_bound = TRUE))
  f2 <- fit2(o$maximum, cur); if (is.null(f2)) return(list(par = NULL, converged = FALSE, phi_at_bound = NA))
  R <- mz_restrict(lik, f2$full, c(1, p + 2, p + 3))
  f <- tryCatch(newton_ml_pd(f2$full[c(1, p + 2, p + 3)], R$ll, R$score, R$hess, max_iter = 500), error = function(e) NULL)
  if (!is.null(f) && f$converged && f$par[2] >= -6 && f$par[2] <= 3)
    return(list(par = R$put(f$par), converged = TRUE, max_score = f$max_score, phi_at_bound = FALSE))
  list(par = f2$full, converged = isTRUE(f2$converged), max_score = f2$max_score, phi_at_bound = FALSE)          # profile maximum (phi to 1e-6)
}
mz_ridge <- function(X, Z, y, start, xi = 10, lik = mz_lik(X, Z, y)) {
  p <- ncol(X); q <- ncol(Z); d <- xi * c(0, rep(1, p), 0, 0, rep(1, q))
  f <- newton_ml_pd(start, function(b) lik$ll(b) - 0.5 * sum(d * b^2), function(b) lik$score(b) - d * b,
                    function(b) lik$hess(b) - diag(d), max_iter = 500)
  list(par = f$par, converged = f$converged, max_score = f$max_score, iter = f$iter)
}
mz_mle <- function(X, Z, y, lik = mz_lik(X, Z, y)) {
  f <- newton_ml_pd(mz_null_start(y, ncol(X), ncol(Z)), lik$ll, lik$score, lik$hess, max_iter = 500)
  p <- ncol(X); mc <- max(abs(f$par[-(p + 2)]))
  list(par = f$par, converged = f$converged, status = f$status, max_coef = mc, blew_up = mc > 15)
}
# Jeffreys-penalized fit from the given starts (null and ridge), keeping the highest objective.
mz_jfit <- function(X, Z, y, starts, maxit = 5000) {
  t0 <- proc.time()[["elapsed"]]
  fits <- lapply(starts, function(st) {
    if (is.null(st) || !is.finite(mz_jobj(st, X, Z, y))) return(NULL)
    o <- tryCatch(optim(st, mz_jobj, mz_jgrad, X = X, Z = Z, y = y, method = "BFGS",
                        control = list(fnscale = -1, maxit = maxit, reltol = 1e-14)), error = function(e) NULL)
    if (is.null(o) || !is.finite(o$value)) return(NULL)
    g <- tryCatch(mz_jgrad(o$par, X, Z, y), error = function(e) NULL); if (is.null(g)) return(NULL)
    list(par = o$par, value = o$value, max_grad = max(abs(g)))
  })
  fits <- fits[!vapply(fits, is.null, TRUE)]
  if (!length(fits)) return(list(ok = FALSE, error = "no usable start", secs = proc.time()[["elapsed"]] - t0))
  vals <- vapply(fits, function(f) f$value, 0); k <- which.max(vals); f <- fits[[k]]
  list(ok = TRUE, par = f$par, value = f$value, max_grad = f$max_grad, converged = f$max_grad < 1e-4, start_used = names(fits)[k],
       start_values = vals, secs = proc.time()[["elapsed"]] - t0)
}

# BIC rule (a): phi profiled over [-6, 3] with the coefficients fixed; k = nonzero slopes of both parts.
mz_bic_profile <- function(par, X, Z, y) {
  p <- ncol(X); q <- ncol(Z); n <- length(y)
  f <- function(ph) { b <- par; b[p + 2] <- ph; v <- mz_loglik(b, X, Z, y); if (is.finite(v)) v else -1e300 }
  o <- optimize(f, c(-6, 3), maximum = TRUE, tol = 1e-8)
  k <- sum(par[c(1 + seq_len(p), p + 3 + seq_len(q))] != 0)
  list(bic = -2 * o$objective + log(n) * k, ll = o$objective, phi = o$maximum, k = k, boundary = min(abs(o$maximum - c(-6, 3))) < 1e-3)
}

# Sampler: structural zeros with probability pi, otherwise inverse CDF on the truncated CMP pmf (J_max 1e6).
rmzicmp <- function(ev, ez, nu) {
  n <- length(ev); pi <- plogis(ez); mu <- exp(ev) / (1 - pi)
  so <- cmp_solve_t(mu, nu, J_max = 1e6)
  u <- runif(n); y <- integer(n)
  for (J in unique(so$J)) {                                       # rows grouped by their truncation point
    i <- which(so$J == J); j <- 0:J
    L <- outer(so$t[i], j) - matrix(nu * lgamma(j + 1), length(i), J + 1, byrow = TRUE)
    P <- exp(L - apply(L, 1, max)); P <- P / rowSums(P); Cm <- t(apply(P, 1, cumsum)); if (length(i) == 1) Cm <- matrix(Cm, 1)
    y[i] <- rowSums(Cm < u[i])
  }
  y[runif(n) < pi] <- 0
  list(y = y, J = max(so$J))
}
