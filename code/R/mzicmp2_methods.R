# Starts, nu and methods of the second MZICMP round (notes/MZICMP2_SPEC.md, Part B). Needs code/R/zicmp.R, grbar.R,
# cycbar.R, grrso.R, cycglasso.R, mzicmp.R, mzicmp_methods.R (mz_grbar_one, used unchanged) and mzicmp2.R.
# Parameter order as before: (beta0, beta, phi, gamma0, gamma); with phi fixed, the restricted vector drops entry p + 2.

# Jeffreys objective l + c (1/2) log det I and its gradient, with the new series (copies of mz_jobj, mz_jgrad).
mz2_half_logdet <- function(par, X, Z) {
  I <- tryCatch(mz2_info(par, X, Z), error = function(e) NULL); if (is.null(I) || any(!is.finite(I))) return(NA_real_)
  R <- tryCatch(chol((I + t(I)) / 2), error = function(e) NULL); if (is.null(R)) NA_real_ else sum(log(diag(R)))
}
mz2_jobj <- function(par, X, Z, y) {
  ll <- mz2_loglik(par, X, Z, y); if (!is.finite(ll)) return(-Inf)
  hd <- mz2_half_logdet(par, X, Z); if (!is.finite(hd)) -Inf else ll + hd
}
mz2_jgrad <- function(par, X, Z, y, h = 1e-5) {
  e <- mz_eta(par, X, Z); C <- cbind(1, X); Z1 <- cbind(1, Z)
  w0 <- mz2_weights(e$ev, e$ez, e$phi); tc <- attr(w0, "t"); I <- mz_info_w(w0, X, Z); M <- chol2inv(chol((I + t(I)) / 2))
  kc <- ncol(C); ic <- seq_len(kc); iz <- kc + seq_len(ncol(Z1))
  hcc <- rowSums((C %*% M[ic, ic]) * C); hcz <- rowSums((C %*% M[ic, iz]) * Z1); hzz <- rowSums((Z1 %*% M[iz, iz]) * Z1)
  dw <- function(dv, dz, dp) (mz2_weights(e$ev + dv, e$ez + dz, e$phi + dp, tc) - mz2_weights(e$ev - dv, e$ez - dz, e$phi - dp, tc)) / (2 * h)
  tr <- function(D) D[, "vv"] * hcc + 2 * D[, "vz"] * hcz + D[, "zz"] * hzz
  t_v <- tr(dw(h, 0, 0)); t_z <- tr(dw(0, h, 0)); t_p <- tr(dw(0, 0, h))
  sc <- mz2_score(par, X, Z, y); pg <- 0.5 * c(drop(crossprod(C, t_v)), sum(t_p), drop(crossprod(Z1, t_z)))
  structure(sc + pg, penalty = pg)
}
mz2_full <- function(th, phi, p) append(th, phi, after = p + 1)             # restricted (82) -> full (83)

# Inner fit of J / JCR at fixed phi: theta_phi = argmax l + (1/2) log det I. Amendment B-1: modified Newton with the
# negative log-likelihood Hessian of the coefficients and the Jeffreys gradient, step halving on the Jeffreys objective.
mz2_jinner <- function(phi, X, Z, y, theta0, max_iter = 200, gtol = 1e-6, eta_step = 1) {
  p <- ncol(X); full <- function(th) mz2_full(th, phi, p); drop_phi <- function(v) v[-(p + 2)]
  X1 <- cbind(1, X); Z1 <- cbind(1, Z); ic <- seq_len(p + 1); iz <- p + 1 + seq_len(ncol(Z1))   # Amendment B-2
  f <- function(th) mz2_jobj(full(th), X, Z, y)
  th <- theta0; val <- f(th); if (!is.finite(val)) return(NULL)
  it <- 0; halvings <- 0; why <- "iteration limit"; A <- matrix(0, length(th), length(th)); s_prev <- NULL; pg_prev <- NULL
  repeat {
    it <- it + 1; if (it > max_iter) break
    G <- tryCatch(mz2_jgrad(full(th), X, Z, y), error = function(e) NULL); if (is.null(G) || any(!is.finite(G))) { why <- "gradient failed"; break }
    g <- drop_phi(as.numeric(G)); pg <- drop_phi(attr(G, "penalty"))
    if (!is.null(s_prev)) {                                                  # PSB update: A s = -(change in the penalty gradient)
      yA <- -(pg - pg_prev); r <- yA - drop(A %*% s_prev); ss <- sum(s_prev^2)
      if (ss > 0) A <- A + (outer(r, s_prev) + outer(s_prev, r)) / ss - sum(r * s_prev) * outer(s_prev, s_prev) / ss^2
    }
    if (max(abs(g)) < gtol) { why <- "gradient"; break }
    H <- tryCatch(-mz2_hessian(full(th), X, Z, y)[-(p + 2), -(p + 2)], error = function(e) NULL); if (is.null(H) || any(!is.finite(H))) { why <- "Hessian failed"; break }
    B <- H + A; B <- (B + t(B)) / 2; P <- pd_shift(B); if (is.null(P)) { why <- "no positive definite system"; break }
    st <- drop(solve(P$M, g)); a <- 1
    if (is.finite(eta_step)) { de <- max(abs(drop(X1 %*% st[ic])), abs(drop(Z1 %*% st[iz]))); if (is.finite(de) && de > eta_step) st <- st * (eta_step / de) }
    repeat { nv <- f(th + a * st); if (is.finite(nv) && nv >= val - 1e-12 * (1 + abs(val))) break
      a <- a / 2; halvings <- halvings + 1; if (a < 2^-30) break }
    if (!is.finite(nv) || nv < val - 1e-12 * (1 + abs(val))) { why <- "no ascent step"; break }
    gain <- nv - val; s_prev <- a * st; pg_prev <- pg; th <- th + s_prev; val <- nv
    if (max(abs(s_prev)) < 1e-10) { why <- "step"; break }
    if (gain < 1e-11 * (1 + abs(val))) { why <- "no gain"; break }
  }
  par <- full(th); gr <- tryCatch(drop_phi(as.numeric(mz2_jgrad(par, X, Z, y))), error = function(e) NULL)
  ll <- mz2_loglik(par, X, Z, y); hd <- mz2_half_logdet(par, X, Z)
  if (is.null(gr) || !is.finite(ll) || !is.finite(hd)) return(NULL)
  list(theta = th, par = par, ll = ll, hld = hd, max_grad = max(abs(gr)), iter = it, halvings = halvings, stop = why)
}

# J (cc = 0) and JCR (cc = -1): phi_hat = argmax over [-6, 3] of l(theta_phi, phi) + cc (1/2) log det I(theta_phi; phi),
# Brent (optimize, tol 1e-5). Inner fits are cached by phi and warm-started from the cached fit with the nearest phi.
mz2_jstarts <- function(X, Z, y, theta_start, versions = c(J = 0, JCR = -1), tol = 1e-5) {
  cache <- list(); phis <- numeric(0)
  inner_at <- function(phi) {
    key <- sprintf("%.17g", phi); if (!is.null(cache[[key]])) return(cache[[key]])
    th0 <- if (length(phis)) { k <- which.min(abs(phis - phi)); f0 <- cache[[sprintf("%.17g", phis[k])]]; if (is.list(f0)) f0$theta else theta_start } else theta_start
    f <- tryCatch(mz2_jinner(phi, X, Z, y, th0), error = function(e) NULL)
    if (is.null(f) && !identical(th0, theta_start)) f <- tryCatch(mz2_jinner(phi, X, Z, y, theta_start), error = function(e) NULL)
    cache[[key]] <<- if (is.null(f)) NA else f; phis <<- c(phis, phi); cache[[key]]
  }
  out <- lapply(versions, function(cc) {
    t0 <- proc.time()[["elapsed"]]
    prof <- function(phi) { f <- inner_at(phi); if (!is.list(f)) -1e300 else f$ll + cc * f$hld }
    o <- optimize(prof, c(-6, 3), maximum = TRUE, tol = tol)
    f <- inner_at(o$maximum)
    if (!is.list(f)) return(list(usable = FALSE, why = "no finite profile at phi_hat", secs = proc.time()[["elapsed"]] - t0))
    list(usable = TRUE, par = f$par, phi = o$maximum, profile = o$objective, ll = f$ll, hld = f$hld, max_grad = f$max_grad,
         converged = f$max_grad < 1e-4, bound = min(abs(o$maximum - c(-6, 3))) < 1e-3, secs = proc.time()[["elapsed"]] - t0)
  })
  out$inner_fits <- length(phis); out$inner_failed <- sum(vapply(cache, function(z) !is.list(z), TRUE)); out
}

mz2_ridge <- function(X, Z, y, lik, xi = 10) {
  p <- ncol(X); q <- ncol(Z); d <- xi * c(0, rep(1, p), 0, 0, rep(1, q))
  f <- newton_ml_pd(mz_null_start(y, p, q), function(b) lik$ll(b) - 0.5 * sum(d * b^2), function(b) lik$score(b) - d * b,
                    function(b) lik$hess(b) - diag(d), max_iter = 500)
  list(par = f$par, converged = isTRUE(f$converged), max_score = f$max_score)
}
mz2_mle <- function(X, Z, y, lik) {
  f <- newton_ml_pd(mz_null_start(y, ncol(X), ncol(Z)), lik$ll, lik$score, lik$hess, max_iter = 500)
  p <- ncol(X); list(par = f$par, converged = isTRUE(f$converged), max_score = f$max_score, max_coef = max(abs(f$par[-(p + 2)])))
}

# phi used along the path for a start: the estimate projected onto [-6, 3]; bound flag as in B.1.
mz2_start_phi <- function(phi) { ph <- min(max(phi, -6), 3); list(phi = ph, bound = ph != phi || min(abs(ph - c(-6, 3))) < 1e-3) }

# Likelihood with phi fixed (restricted to the 82 coefficients).
mz2_fix_phi <- function(lik, phi, p) { full <- numeric(2 * p + 3); full[p + 2] <- phi; mz_restrict(lik, full, setdiff(seq_len(2 * p + 3), p + 2)) }

mz2_bic_fixed <- function(likr, th, grp_r, n) { ll <- likr$ll(th); k <- sum(th[grp_r > 0] != 0); list(bic = if (is.finite(ll)) -2 * ll + log(n) * k else NA_real_, ll = ll, k = k) }

# Group BAR with phi fixed, from start_r at every lambda; cutoff after the iterations (as mz_bar_path).
mz2_bar_path <- function(likr, grp_r, start_r, lambdas, n, delta = 0.01, cut = 0.05) {
  G <- max(grp_r)
  lapply(lambdas, function(lam) {
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(mz_grbar_one(likr, grp_r, start_r, lam, identity, delta), error = function(e) list(par = start_r * NA, converged = FALSE, why = conditionMessage(e)))
    th <- f$par
    if (all(is.finite(th))) { nr <- vapply(seq_len(G), function(g) sqrt(sum(th[grp_r == g]^2)), 0); th[grp_r > 0 & nr[pmax(grp_r, 1)] < cut] <- 0 }
    b <- if (all(is.finite(th))) mz2_bic_fixed(likr, th, grp_r, n) else list(bic = NA_real_, k = NA_real_)
    list(lambda = lam, par = th, finite = all(is.finite(th)), converged = isTRUE(f$converged), steps = f$steps, why = f$why,
         bic = b$bic, k = b$k, secs = proc.time()[["elapsed"]] - t0)
  })
}

# Null fit at fixed phi: beta0 and gamma0 maximized with all slopes zero.
mz2_null_fixed <- function(lik, y, p, phi) {
  b <- mz_null_start(y, p, p); b[p + 2] <- phi; R2 <- mz_restrict(lik, b, c(1, p + 3)); n <- length(y)
  A <- rbind(cbind(rep(1, n), 0), cbind(0, rep(1, n)))                       # Amendment B-3: step limit
  f <- tryCatch(mz2_newton(b[c(1, p + 3)], R2$ll, R2$score, R2$hess, A, max_iter = 200), error = function(e) NULL)
  if (is.null(f) || !is.finite(f$value)) return(list(converged = FALSE))
  list(par = R2$put(f$par), converged = isTRUE(f$converged))
}

# Group lasso (weights w) with phi fixed: path from lambda_max at the null fit, warm starts (cycglasso_path unchanged).
mz2_glasso_path <- function(likr, grp_r, null_r, w, n) {
  P <- cycglasso_path(likr, grp_r, null_r, w, nlambda = 50, ratio = 0.01)
  lapply(P, function(z) { b <- if (isTRUE(z$finite)) mz2_bic_fixed(likr, z$par, grp_r, n) else list(bic = NA_real_, k = NA_real_)
    z$steps <- z$sweeps; z$bic <- b$bic; z$k <- b$k; z })
}

# B.2: the BIC chooses only among converged, finite fits; smallest BIC, ties to the smaller k.
mz2_choose <- function(P) {
  ok <- vapply(P, function(z) isTRUE(z$finite) && isTRUE(z$converged) && is.finite(z$bic), TRUE)
  if (!any(ok)) return(NA_integer_)
  i <- which(ok); i[order(vapply(P[i], `[[`, 0, "bic"), vapply(P[i], function(z) as.numeric(z$k), 0))[1]]
}

# ---- Amendment B-3 (notes/MZICMP2_SPEC.md, B.7) ----
# newton_ml_pd (code/R/zicmp.R, unchanged) with a step limit: before step halving, the Newton step is scaled down so
# that no linear predictor (the rows of A %*% par) changes by more than eta_step. Otherwise the same algorithm.
mz2_newton <- function(par, ll, score, hess, A, eta_step = 1, tol = 1e-8, max_iter = 500, diverge = 15) {
  val <- ll(par); conv <- FALSE; it <- 0; shifted <- 0; limited <- 0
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
    de <- max(abs(drop(A %*% step))); if (is.finite(de) && de > eta_step) { step <- step * (eta_step / de); limited <- limited + 1 }
    s <- 1; new <- par + step; nv <- ll(new)
    while ((!is.finite(nv) || nv < val - 1e-12) && s > 1e-10) { s <- s / 2; new <- par + s * step; nv <- ll(new) }
    if (!is.finite(nv) || nv < val - 1e-12) break
    done <- abs(nv - val) < tol * (1 + abs(val)) && max(abs(new - par)) < 1e-6
    par <- new; val <- nv
    if (done) { conv <- TRUE; break }
  }
  g <- score(par); ms <- max(abs(g)); converged <- conv && ms < 1e-4
  list(par = par, value = val, loglik = val, converged = converged, max_score = ms, iter = it, shifted = shifted, limited = limited,
       status = if (converged) "converged" else if (max(abs(par)) > diverge) "MLE may not exist (diverging parameters)" else "not converged")
}
# Linear predictors of the coefficients (beta0, beta, gamma0, gamma) with phi fixed: block diagonal of (1, X), (1, Z).
mz2_eta_map <- function(X, Z) {
  C <- cbind(1, X); Z1 <- cbind(1, Z); A <- matrix(0, nrow(C) + nrow(Z1), ncol(C) + ncol(Z1))
  A[seq_len(nrow(C)), seq_len(ncol(C))] <- C; A[nrow(C) + seq_len(nrow(Z1)), ncol(C) + seq_len(ncol(Z1))] <- Z1; A
}
# Likelihood with phi fixed when X and Z differ in width (mz2_fix_phi assumes the same width).
mz2_fix_phi2 <- function(lik, phi, p, q) { full <- numeric(p + q + 3); full[p + 2] <- phi; mz_restrict(lik, full, setdiff(seq_len(p + q + 3), p + 2)) }
# Fit of the coefficients at fixed phi: ML (xi = 0) or ridge with penalty xi on the slopes, from start (default: the
# null start). plain = TRUE uses newton_ml_pd instead of mz2_newton (only for the check of B.7).
mz2_fit_fixed <- function(X, Z, y, lik, phi, xi = 0, start = NULL, plain = FALSE, max_iter = 500) {
  p <- ncol(X); q <- ncol(Z); d <- xi * c(0, rep(1, p), 0, rep(1, q)); L <- mz2_fix_phi2(lik, phi, p, q)
  th0 <- if (is.null(start)) mz_null_start(y, p, q)[-(p + 2)] else start
  fl <- function(b) L$ll(b) - 0.5 * sum(d * b^2); fs <- function(b) L$score(b) - d * b; fh <- function(b) L$hess(b) - diag(d, length(b))
  f <- if (plain) newton_ml_pd(th0, fl, fs, fh, max_iter = max_iter) else mz2_newton(th0, fl, fs, fh, mz2_eta_map(X, Z), max_iter = max_iter)
  list(theta = f$par, par = mz2_full(f$par, phi, p), converged = isTRUE(f$converged), max_score = f$max_score, iter = f$iter,
       limited = if (is.null(f$limited)) NA else f$limited, value = f$value)
}

# ---- Part V (notes/MZICMP2_SPEC.md): nu from a reduced model ----
# X, Z: the selected columns of each part (possibly none). phi_hat by Brent over [-6, 3] (tol 1e-5) of
# l(theta_phi, phi) + cc (1/2) log det I(theta_phi; phi): O (cc = 0) and CR (cc = -1). ML fits at fixed phi by mz2_newton,
# cached; warm start from the converged fit with the nearest phi (else, or if that fails, the null start). A phi whose
# fit did not converge counts as -Inf.
mz2_reduced_profile <- function(X, Z, y, versions = c(O = 0, CR = -1), tol = 1e-5, guard = TRUE) {
  p <- ncol(X); q <- ncol(Z); lik <- mz2_lik(X, Z, y); if (guard) lik <- mz2_guard(lik, X, Z)    # Amendment B-4
  th_null <- mz_null_start(y, p, q)[-(p + 2)]
  cache <- list(); phis <- numeric(0)
  fit_at <- function(phi) {
    key <- sprintf("%.17g", phi); if (!is.null(cache[[key]])) return(cache[[key]])
    okp <- phis[vapply(phis, function(f) is.list(cache[[sprintf("%.17g", f)]]), TRUE)]
    th0 <- if (length(okp)) cache[[sprintf("%.17g", okp[which.min(abs(okp - phi))])]]$theta else th_null
    f <- tryCatch(mz2_fit_fixed(X, Z, y, lik, phi, start = th0), error = function(e) NULL)
    if ((is.null(f) || !f$converged) && !identical(th0, th_null)) f <- tryCatch(mz2_fit_fixed(X, Z, y, lik, phi), error = function(e) NULL)
    r <- NA
    if (!is.null(f) && f$converged) { ll <- mz2_loglik(f$par, X, Z, y); hd <- mz2_half_logdet(f$par, X, Z)
      if (is.finite(ll) && is.finite(hd)) r <- list(theta = f$theta, par = f$par, ll = ll, hld = hd, iter = f$iter) }
    cache[[key]] <<- r; phis <<- c(phis, phi); r
  }
  out <- lapply(versions, function(cc) {
    t0 <- proc.time()[["elapsed"]]
    o <- optimize(function(phi) { f <- fit_at(phi); if (!is.list(f)) -1e300 else f$ll + cc * f$hld }, c(-6, 3), maximum = TRUE, tol = tol)
    f <- fit_at(o$maximum)
    if (!is.list(f)) return(list(ok = FALSE, why = "fit at phi_hat not converged", phi = o$maximum, secs = proc.time()[["elapsed"]] - t0))
    list(ok = TRUE, why = NA, phi = o$maximum, profile = o$objective, ll = f$ll, hld = f$hld, par = f$par,
         bound = min(abs(o$maximum - c(-6, 3))) < 1e-3, secs = proc.time()[["elapsed"]] - t0)
  })
  out$fits <- length(phis); out$failed <- sum(vapply(cache, function(z) !is.list(z), TRUE)); out$p <- p; out$q <- q; out
}

# ---- Amendment B-4 (notes/MZICMP2_SPEC.md, B.8) ----
# The likelihood restricted to the region where every training observation has |logit pi_i| <= bound,
# log v_i >= -bound and log mu_i <= bound (mu_i = v_i / (1 - pi_i)); outside it ll = -Inf and score / Hessian are NA.
mz2_inside <- function(par, X, Z, bound = 25) {
  e <- mz_eta(par, X, Z); if (any(!is.finite(e$ev)) || any(!is.finite(e$ez))) return(FALSE)
  max(abs(e$ez)) <= bound && min(e$ev) >= -bound && max(e$ev - plogis(-e$ez, log.p = TRUE)) <= bound
}
mz2_guard <- function(lik, X, Z, bound = 25) {
  force(lik); force(X); force(Z)                        # evaluated now: callers may reassign lik <- mz2_guard(lik, ...)
  ins <- function(b) mz2_inside(b, X, Z, bound)
  list(ll = function(b) if (ins(b)) lik$ll(b) else -Inf,
       score = function(b) if (ins(b)) lik$score(b) else rep(NA_real_, length(b)),
       hess = function(b) if (ins(b)) lik$hess(b) else matrix(NA_real_, length(b), length(b)))
}
