# Grouped ridge selection operator (grouped RSO) for ZINB regression (plan v2, Section 3; notes/PILOT_SPEC.md).
#
# Quadratic. At an expansion point theta0 with score g and observed information H, the negative log-likelihood is
# approximated by (1/2)(theta - t)' H (theta - t) + const, with the Newton target t = theta0 + H^{-1} g (t = MLE and
# g = 0 for the one-step LSA). With v = H theta0 + g = H t, the unpenalized parameters U = (beta0, log alpha, gamma0)
# are profiled out exactly: (1/2)(theta_P - t_P)' S (theta_P - t_P), S = H_PP - H_PU H_UU^{-1} H_UP, linear term
# b = S t_P = v_P - H_PU H_UU^{-1} v_U, and theta_U = H_UU^{-1}(v_U - H_UP theta_P). Coefficients are standardized,
# eta_j = c_j theta_j, by the column standard deviations ("sd") or by c_j = sqrt(S_jj / n) ("info").
#
# Grouped RSO. For allocations kappa_g >= 0 (one per group, in either part) and weights w_g,
#   eta(kappa) = argmin (eta - eta_t)' S_eta (eta - eta_t) + sum_g (w_g / kappa_g) ||eta_g||^2
#              = G (G S_eta G + W)^{-1} G b_eta,   G = diag(sqrt(kappa_g(j))),  W = diag(w_g(j)),
# and kappa minimizes the unpenalized loss (eta(kappa) - eta_t)' S_eta (eta(kappa) - eta_t) subject to
# sum_{g in budget b} d_g kappa_g = tau_b. Shares u_g = d_g kappa_g are moved by the modified coordinate descent used in
# Wu (2021): u_j = t tau_b, the other shares of budget b rescaled to (1 - t) tau_b, t in [0, 1] chosen by a line search
# that also compares t = 0 and t = 1.

# Ridge solution and loss for coefficient-level allocations kap (zero allowed) and weights w.
grrso_coef <- function(XtX, Xty, kap, w) {
  b <- numeric(length(kap))
  act <- which(kap > 0)
  if (length(act)) {
    g <- sqrt(kap[act])
    A <- (g * XtX[act, act, drop = FALSE]) * rep(g, each = length(act))
    b[act] <- g * solve(A + diag(w[act], length(act)), g * Xty[act])
  }
  b
}
grrso_loss <- function(XtX, Xty, yty, kap, w) {
  b <- grrso_coef(XtX, Xty, kap, w)
  yty - 2 * sum(b * Xty) + drop(crossprod(b, XtX %*% b))
}

# Core solver on a quadratic given by XtX, Xty, yty. grp: group of each coefficient (1..G); d: group sizes; w: group
# weights; budget: budget of each group; tau: one value per budget. line = "golden" (15 golden-section steps, as RSOFast,
# plus the end points; tol 1e-3 tau) or "exact" (stats::optimize plus the end points; tol 1e-10 tau). Shares at or below
# zero_tol * tau_b after convergence are set to zero and the rest of that budget rescaled (0.002 golden, 1e-6 exact).
grrso_core <- function(XtX, Xty, yty, grp, d, w, budget, tau, start = NULL, line = c("golden", "exact"),
                       tol = NULL, zero_tol = NULL, max_sweeps = NULL) {
  line <- match.arg(line)
  if (is.null(tol)) tol <- if (line == "golden") 1e-3 else 1e-10
  # Shares at or below zero_tol * tau_b are set to zero: 0.002 for golden (as RSOFast); 1e-6 for exact, which removes
  # the rounding residue (1e-11 to 1e-9 of tau) that the line search leaves where the optimum is zero (fix of 2026-11-04).
  if (is.null(zero_tol)) zero_tol <- if (line == "golden") 2e-3 else 1e-6
  if (is.null(max_sweeps)) max_sweeps <- if (line == "golden") 50L else 2000L
  if (identical(getOption("grrso.engine"), "cpp")) {            # same algorithm in C++ (code/src/grrso_fast.cpp)
    f <- grrso_core_cpp(XtX, Xty, yty, as.integer(grp), as.numeric(d), as.numeric(w), as.integer(budget), as.numeric(tau),
                        if (is.null(start)) NULL else as.numeric(start), as.integer(line == "exact"), tol, zero_tol, as.integer(max_sweeps))
    u <- drop(f$u)
    return(list(u = u, kappa = drop(f$kappa), coef = drop(f$coef), loss = f$loss, support = which(u > 0),
                converged = f$converged, sweeps = f$sweeps))
  }
  G <- length(d); B <- max(budget)
  stopifnot(length(w) == G, length(budget) == G, length(tau) == B, all(tau > 0), all(w > 0))
  wc <- w[grp]
  tau_g <- tau[budget]
  u <- if (is.null(start) || any(!is.finite(start))) tau_g * d / ave(d, budget, FUN = sum) else {
    s <- pmax(start, 0); tot <- ave(s, budget, FUN = sum)
    ifelse(tot > 0, tau_g * s / tot, tau_g * d / ave(d, budget, FUN = sum))
  }
  f <- function(u) grrso_loss(XtX, Xty, yty, (u / d)[grp], wc)
  move <- function(u, j, t) {
    b <- budget[j]; idx <- which(budget == b & seq_len(G) != j)
    other <- sum(u[idx]); out <- u
    out[idx] <- if (other > 0) u[idx] * (1 - t) * tau[b] / other else 0
    out[j] <- t * tau[b]
    out
  }
  gr <- (sqrt(5) - 1) / 2
  cur <- f(u); converged <- FALSE; sweeps <- 0L
  while (sweeps < max_sweeps) {
    sweeps <- sweeps + 1L; old <- u; old_loss <- cur
    for (j in seq_len(G)) {
      b <- budget[j]
      if (sum(u[budget == b]) - u[j] <= 1e-10 * tau[b]) next
      h <- function(t) f(move(u, j, t))
      if (line == "golden") {
        a <- 0; bb <- 1; c1 <- bb - gr * (bb - a); d1 <- a + gr * (bb - a); fc <- h(c1); fd <- h(d1)
        for (k in 1:15) {
          if (fc < fd) { bb <- d1; d1 <- c1; fd <- fc; c1 <- bb - gr * (bb - a); fc <- h(c1) }
          else { a <- c1; c1 <- d1; fc <- fd; d1 <- a + gr * (bb - a); fd <- h(d1) }
        }
        tm <- (a + bb) / 2; cand <- c(tm, 0, 1); val <- c(h(tm), h(0), h(1))
      } else {
        o <- stats::optimize(h, c(0, 1), tol = 1e-12); cand <- c(o$minimum, 0, 1); val <- c(o$objective, h(0), h(1))
      }
      k <- which.min(val)
      if (val[k] < cur - 1e-12 * (1 + abs(cur))) { u <- move(u, j, cand[k]); cur <- val[k] }
    }
    if (max(abs(u - old) / tau_g) < tol || (line == "golden" && abs(old_loss - cur) < 1e-6 * tol * (1 + abs(cur)))) {
      converged <- TRUE; break
    }
  }
  if (zero_tol > 0) {
    small <- u <= zero_tol * tau_g & u > 0
    if (any(small)) {
      u[small] <- 0
      tot <- ave(u, budget, FUN = sum)
      u <- ifelse(tot > 0, u * tau_g / tot, u)
      cur <- f(u)
    }
  }
  kap <- (u / d)[grp]
  list(u = u, kappa = u / d, coef = grrso_coef(XtX, Xty, kap, wc), loss = cur, support = which(u > 0),
       converged = converged, sweeps = sweeps)
}

# Quadratic at expansion point par (order beta0, beta, log alpha, gamma0, gamma) with observed information info and
# score (NULL = 0, the one-step LSA at the MLE). sds: standard deviations of the columns of X and Z (for "sd").
grrso_quadratic <- function(par, info, p, q, n, score = NULL, scaling = c("sd", "info"), sds = NULL) {
  scaling <- match.arg(scaling)
  iP <- c(1 + seq_len(p), p + 3 + seq_len(q)); iU <- c(1, p + 2, p + 3)
  v <- drop(info %*% par) + (if (is.null(score)) 0 else score)
  HUU <- info[iU, iU]; HUP <- info[iU, iP]
  S <- info[iP, iP] - crossprod(HUP, solve(HUU, HUP)); S <- (S + t(S)) / 2
  b <- v[iP] - drop(crossprod(HUP, solve(HUU, v[iU])))
  cs <- if (scaling == "info") sqrt(diag(S) / n) else { stopifnot(length(sds) == length(iP)); sds }
  Se <- S / outer(cs, cs); be <- b / cs
  yty <- tryCatch(sum(be * solve(Se, be)), error = function(e) 0)
  list(XtX = Se, Xty = be, yty = yty, scale = cs, iP = iP, iU = iU, v = v, HUU = HUU, HUP = HUP, n_par = length(par))
}

# Full parameter vector at standardized penalized coefficients eta: theta_P = eta / scale, theta_U profiled.
grrso_full_par <- function(Q, eta) {
  thP <- eta / Q$scale
  out <- numeric(Q$n_par)
  out[Q$iP] <- thP
  out[Q$iU] <- drop(solve(Q$HUU, Q$v[Q$iU] - Q$HUP %*% thP))
  out
}

# Observed information made positive definite when it is not (eigenvalues floored at 1e-8 times the largest).
pd_info <- function(info) {
  e <- eigen((info + t(info)) / 2, symmetric = TRUE)
  fl <- 1e-8 * max(e$values)
  if (min(e$values) >= fl) return(list(info = (info + t(info)) / 2, shifted = FALSE))
  list(info = e$vectors %*% (pmax(e$values, fl) * t(e$vectors)), shifted = TRUE)
}

# Ridge ZINB: minimize -loglik + (lambda/2) sum_{j in P} (s_j theta_j)^2 by Newton with step halving, for each lambda
# (largest first, warm starts); lambda chosen by BIC with df = trace((H + lambda D)^{-1} H) over P (H profiled at the
# solution). Returns the chosen estimate and the path.
zinb_ridge <- function(X, Z, y, sds, lambdas = 10^seq(-1, 3, by = 0.5), tol = 1e-8, max_iter = 200) {
  p <- ncol(X); q <- ncol(Z); n <- length(y)
  iP <- c(1 + seq_len(p), p + 3 + seq_len(q))
  D <- numeric(p + q + 3); D[iP] <- sds^2
  par <- numeric(p + q + 3)
  par[1] <- log(mean(y) + 0.5); par[p + 3] <- qlogis(min(max(mean(y == 0) - 0.05, 0.05), 0.95))
  obj <- function(th, lam) -zinb_loglik(th, X, Z, y) + lam / 2 * sum(D * th^2)
  out <- list()
  for (lam in sort(lambdas, decreasing = TRUE)) {
    cur <- obj(par, lam); conv <- FALSE
    for (it in seq_len(max_iter)) {
      g <- .zinb_score(par, X, Z, y) - lam * D * par
      H <- -.zinb_hessian(par, X, Z, y) + lam * diag(D)
      Hp <- pd_info(H)$info
      step <- solve(Hp, g)
      s <- 1; new <- par + step; nv <- obj(new, lam)
      while ((!is.finite(nv) || nv > cur + 1e-12) && s > 1e-10) { s <- s / 2; new <- par + s * step; nv <- obj(new, lam) }
      if (!is.finite(nv) || nv > cur + 1e-12) break
      done <- abs(cur - nv) < tol * (1 + abs(cur)) && max(abs(new - par)) < 1e-6
      par <- new; cur <- nv
      if (done) { conv <- TRUE; break }
    }
    I0 <- -.zinb_hessian(par, X, Z, y)
    df <- tryCatch(sum(diag(solve(I0 + lam * diag(D), I0)[iP, iP, drop = FALSE])), error = function(e) NA)
    out[[length(out) + 1]] <- list(lambda = lam, par = par, converged = conv, df = df,
                                   bic = -2 * zinb_loglik(par, X, Z, y) + log(n) * df)
  }
  bic <- vapply(out, function(z) if (is.finite(z$bic)) z$bic else Inf, 0)
  k <- which.min(bic)
  list(par = out[[k]]$par, lambda = out[[k]]$lambda, converged = out[[k]]$converged, path = out,
       edge = k %in% c(1, length(out)))
}

# Supports as keys: groups 1..K of the count part and K+1..2K of the zero part with a nonzero coefficient.
support_key <- function(count_coef, zero_coef, groups) {
  K <- max(groups)
  paste(c(sort(unique(groups[count_coef != 0])), K + sort(unique(groups[zero_coef != 0]))), collapse = ",")
}
key_groups <- function(key, K) {
  gs <- if (nzchar(key)) as.integer(strsplit(key, ",")[[1]]) else integer(0)
  list(count = gs[gs <= K], zero = gs[gs > K] - K)
}

# ML refit of each support key; df = number of covariates in the model. Starts from the sub-vector of start_par when
# given (and finite), else from pscl::zeroinfl. Returns BIC, convergence and the full parameter vector of each key.
refit_supports <- function(keys, X, Z, y, groups, start_par = NULL) {
  K <- max(groups); n <- length(y); p <- ncol(X); q <- ncol(Z)
  lapply(keys, function(k) {
    kg <- key_groups(k, K)
    cx <- which(groups %in% kg$count); cz <- which(groups %in% kg$zero)
    idx <- c(1, 1 + cx, p + 2, p + 3, p + 3 + cz)
    m <- NULL
    if (!is.null(start_par) && all(is.finite(start_par)) && max(abs(start_par)) < 50)
      m <- tryCatch(zinb_mle(X[, cx, drop = FALSE], Z[, cz, drop = FALSE], y, start = start_par[idx]), error = function(e) NULL)
    if (is.null(m) || !m$converged)
      m <- tryCatch(zinb_mle(X[, cx, drop = FALSE], Z[, cz, drop = FALSE], y), error = function(e) NULL)
    if (is.null(m) || !is.finite(m$loglik)) return(list(key = k, ok = FALSE, bic = NA_real_, par = NULL))
    full <- numeric(p + q + 3); full[idx] <- m$par
    list(key = k, ok = isTRUE(m$converged), bic = -2 * m$loglik + log(n) * (length(cx) + length(cz)), par = full)
  })
}

# Multi-start ML refit (notes/REFIT_SPEC.md, Section 1): for each support, zinb_mle from the sub-vector of each full
# parameter vector in `starts` (named list; NULL, non-finite or max |par| >= 50 entries are skipped) and from the
# default start; the converged fit with the highest log-likelihood is kept. Same output as refit_supports, plus the
# log-likelihood and convergence of every start and the winning start.
refit_supports_multi <- function(keys, X, Z, y, groups, starts = list()) {
  K <- max(groups); n <- length(y); p <- ncol(X); q <- ncol(Z)
  starts <- starts[vapply(starts, function(s) !is.null(s) && all(is.finite(s)) && max(abs(s)) < 50, TRUE)]
  lapply(keys, function(k) {
    kg <- key_groups(k, K)
    cx <- which(groups %in% kg$count); cz <- which(groups %in% kg$zero)
    idx <- c(1, 1 + cx, p + 2, p + 3, p + 3 + cz)
    Xs <- X[, cx, drop = FALSE]; Zs <- Z[, cz, drop = FALSE]
    fits <- c(lapply(starts, function(s) tryCatch(zinb_mle(Xs, Zs, y, start = s[idx]), error = function(e) NULL)),
              list(default = tryCatch(zinb_mle(Xs, Zs, y), error = function(e) NULL)))
    ll <- vapply(fits, function(m) if (is.null(m) || !is.finite(m$loglik)) NA_real_ else m$loglik, 0)
    cv <- vapply(fits, function(m) !is.null(m) && isTRUE(m$converged) && is.finite(m$loglik), TRUE)
    if (!any(cv)) return(list(key = k, ok = FALSE, bic = NA_real_, par = NULL, ll = ll, conv = cv, win = NA_character_))
    j <- which(cv)[which.max(ll[cv])]
    full <- numeric(p + q + 3); full[idx] <- fits[[j]]$par
    list(key = k, ok = TRUE, bic = -2 * ll[j] + log(n) * (length(cx) + length(cz)), par = full, loglik = ll[[j]],
         ll = ll, conv = cv, win = names(fits)[j])
  })
}

# Choose by refitted BIC among converged refits.
choose_refit <- function(ref) {
  ok <- vapply(ref, function(z) isTRUE(z$ok), TRUE)
  if (!any(ok)) return(NULL)
  b <- vapply(ref, function(z) if (isTRUE(z$ok)) z$bic else Inf, 0)
  ref[[which.min(b)]]
}

# One iterative grouped RSO fit at a fixed tau: re-expand at the current estimate until the estimate and the support
# settle. start: full parameter vector; u0: starting shares. safeguard = TRUE: step halving on the merit function
# F(theta) = -loglik(theta) + (1/2) sum_g (w_g / kappa_g) ||eta_g||^2 at the new allocation (PILOT_SPEC.md, Section 10);
# FALSE reproduces stages 1 and 2 exactly. reweight = gamma > 0 (notes/PILOT4_SPEC.md, Section 1): after each outer
# step the weights become c0 (||eta_g|| + 1e-4)^(-gamma) at the current estimate; NULL keeps w fixed (T1-T4).
grrso_iter_fit <- function(X, Z, y, sds, grp, d, w, budget, tau, start, u0 = NULL, line = "golden",
                           max_outer = 50, tol = 1e-6, safeguard = FALSE, trace = FALSE, reweight = NULL, c0 = 1) {
  p <- ncol(X); q <- ncol(Z); n <- length(y); iP <- c(1 + seq_len(p), p + 3 + seq_len(q))
  par <- start; u <- u0; key_old <- ""; conv <- FALSE; shifted <- FALSE; halved <- 0L; stuck <- 0L; tr <- NULL
  merit <- function(th, kap) {
    ll <- zinb_loglik(th, X, Z, y); if (!is.finite(ll)) return(Inf)
    eta <- th[iP] * sds; k <- kap[grp]; nz <- eta != 0
    if (any(nz & k <= 0)) return(Inf)
    -ll + 0.5 * sum(w[grp][nz] / k[nz] * eta[nz]^2)
  }
  for (it in seq_len(max_outer)) {
    sc <- .zinb_score(par, X, Z, y); H <- .zinb_hessian(par, X, Z, y)
    if (safeguard && (any(!is.finite(sc)) || any(!is.finite(H)))) return(list(ok = FALSE))
    pi_ <- pd_info(-H); shifted <- shifted || pi_$shifted
    Q <- grrso_quadratic(par, pi_$info, p, q, n, score = sc, scaling = "sd", sds = sds)
    fit <- grrso_core(Q$XtX, Q$Xty, Q$yty, grp, d, w, budget, tau, start = u, line = line)
    full <- grrso_full_par(Q, fit$coef)
    if (any(!is.finite(full))) return(list(ok = FALSE))
    new <- full; sup <- fit$support
    if (safeguard) {
      base <- par; base[iP[fit$kappa[grp] <= 0]] <- 0
      F0 <- merit(base, fit$kappa); if (!is.finite(F0)) return(list(ok = FALSE))
      ok_F <- function(Fv) is.finite(Fv) && Fv <= F0 + 1e-10 * (1 + abs(F0))
      F1 <- merit(full, fit$kappa); s <- 1
      while (!ok_F(F1) && s > 2^-30) { s <- s / 2; new <- base + s * (full - base); F1 <- merit(new, fit$kappa) }
      if (s < 1) halved <- halved + 1L
      if (!ok_F(F1)) { new <- base; F1 <- F0; stuck <- stuck + 1L }
      if (trace) tr <- rbind(tr, data.frame(step = it, F_base = F0, F_new = F1, s = s, loglik = zinb_loglik(new, X, Z, y)))
      sup <- which(vapply(seq_along(d), function(g) any(new[iP][grp == g] != 0), TRUE))
    }
    key <- paste(sup, collapse = ",")
    done <- max(abs(full - par) / (1 + abs(par))) < tol && key == key_old
    par <- new; u <- fit$u; key_old <- key
    if (done) { conv <- TRUE; break }
    if (!is.null(reweight)) {
      eta_c <- par[iP] * sds
      w <- c0 * (vapply(seq_along(d), function(g) sqrt(sum(eta_c[grp == g]^2)), 0) + 1e-4)^(-reweight)
    }
  }
  list(ok = TRUE, par = par, u = u, eta = fit$coef, support = sup, converged = conv, outer = it, shifted = shifted,
       halved = halved, stuck = stuck, trace = tr)
}

# Grouped RSO for ZINB over a tau grid, tuned by BIC (a) at the penalized estimates and (b) after an ML refit of each
# distinct group support. groups: group of each column of X (= Z here). approx: "lsa" (one-step at the MLE) or
# "iterative" (from the ridge estimate). weights: "none" or "adaptive" (from the ridge estimate). taus: vector (one
# budget) or two-column matrix (count, zero budgets).
grrso_zinb <- function(X, Z, y, groups, taus, approx = c("lsa", "iterative"), weights = c("none", "adaptive"),
                       scaling = c("sd", "info"), line = "golden", mle = NULL, ridge = NULL, refit = TRUE,
                       safeguard = FALSE, reweight = NULL) {
  approx <- match.arg(approx); weights <- match.arg(weights); scaling <- match.arg(scaling)
  if (!is.null(reweight) && (weights != "adaptive" || approx != "iterative")) stop("reweight needs adaptive weights, iterative")
  n <- length(y); p <- ncol(X); q <- ncol(Z); K <- max(groups)
  sds <- c(apply(X, 2, sd), apply(Z, 2, sd))
  grp <- c(groups, groups + K); d <- as.numeric(table(factor(grp, levels = seq_len(2 * K))))
  taus <- as.matrix(taus)
  budget <- if (ncol(taus) == 1) rep(1L, 2 * K) else rep(1:2, each = K)
  t0 <- proc.time()[["elapsed"]]
  if ((weights == "adaptive" || approx == "iterative") && is.null(ridge)) ridge <- zinb_ridge(X, Z, y, sds)
  # Scaling inside the penalty: column SDs ("sd"); for the iterative version with "info", c_j = sqrt(S_jj / n) from the
  # profiled information at the ridge estimate, fixed across iterations and tau (PILOT_SPEC.md, Section 9).
  pen_scale <- sds
  if (approx == "iterative" && scaling == "info") {
    Q0 <- grrso_quadratic(ridge$par, pd_info(-.zinb_hessian(ridge$par, X, Z, y))$info, p, q, n,
                          score = .zinb_score(ridge$par, X, Z, y), scaling = "info")
    pen_scale <- Q0$scale
  }
  w <- if (weights == "adaptive") {
    eta_r <- (ridge$par * c(0, pen_scale[seq_len(p)], 0, 0, pen_scale[p + seq_len(q)]))[c(1 + seq_len(p), p + 3 + seq_len(q))]
    wg <- 1 / (vapply(seq_len(2 * K), function(g) sqrt(sum(eta_r[grp == g]^2)), 0) + 1e-4)
    if (is.null(reweight)) wg / median(wg) else { c0 <- 1 / median(wg^reweight); c0 * wg^reweight }
  } else rep(1, 2 * K)
  if (is.null(reweight)) c0 <- 1
  path <- vector("list", nrow(taus))
  if (approx == "lsa") {
    if (is.null(mle)) mle <- zinb_mle(X, Z, y)
    ev <- eigen(mle$info, symmetric = TRUE, only.values = TRUE)$values
    if (!all(is.finite(mle$par)) || !all(is.finite(ev)) || min(ev) <= 0)
      return(list(ok = FALSE, error = "information at the MLE not positive definite or not finite"))
    Q <- grrso_quadratic(mle$par, mle$info, p, q, n, scaling = scaling, sds = sds)
    u <- NULL
    for (i in seq_len(nrow(taus))) {
      fit <- grrso_core(Q$XtX, Q$Xty, Q$yty, grp, d, w, budget, taus[i, ], start = u, line = line)
      path[[i]] <- list(par = grrso_full_par(Q, fit$coef), support = fit$support, converged = fit$converged)
      u <- fit$u
    }
  } else {
    par <- ridge$par; u <- NULL
    for (i in seq_len(nrow(taus))) {
      fit <- grrso_iter_fit(X, Z, y, pen_scale, grp, d, w, budget, taus[i, ], start = par, u0 = u, line = line,
                            safeguard = safeguard, reweight = reweight, c0 = c0)
      if (!fit$ok) return(list(ok = FALSE, error = sprintf("non-finite estimate at tau %d", i)))
      path[[i]] <- list(par = fit$par, support = fit$support, converged = fit$converged, outer = fit$outer, shifted = fit$shifted,
                        halved = fit$halved, stuck = fit$stuck)
      par <- fit$par; u <- fit$u
    }
  }
  secs_path <- proc.time()[["elapsed"]] - t0
  keys <- vapply(path, function(z) paste(z$support, collapse = ","), "")
  iC <- 1 + seq_len(p); iZ <- p + 3 + seq_len(q)
  bic_pen <- vapply(path, function(z) {
    ll <- zinb_loglik(z$par, X, Z, y); if (!is.finite(ll)) return(Inf)
    -2 * ll + log(n) * sum(z$par[c(iC, iZ)] != 0) }, 0)
  ip <- which.min(bic_pen)
  out <- list(ok = TRUE, keys = keys, bic_pen = bic_pen, K = K, w = w, secs_path = secs_path,
              path_par = vapply(path, function(z) z$par, numeric(p + q + 3)),
              n_converged = sum(vapply(path, function(z) isTRUE(z$converged), TRUE)), n_tau = length(path),
              pen = list(index = ip, par = path[[ip]]$par, key = keys[ip]), ridge_lambda = if (!is.null(ridge)) ridge$lambda else NA,
              shifted = if (approx == "iterative") sum(vapply(path, function(z) isTRUE(z$shifted), TRUE)) else NA,
              outer_median = if (approx == "iterative") median(vapply(path, `[[`, 0, "outer")) else NA,
              halved = if (approx == "iterative") sum(vapply(path, `[[`, 0L, "halved")) else NA,
              stuck = if (approx == "iterative") sum(vapply(path, `[[`, 0L, "stuck")) else NA)
  if (refit) {
    t1 <- proc.time()[["elapsed"]]
    uk <- unique(keys)
    ref <- refit_supports(uk, X, Z, y, groups, start_par = if (!is.null(mle)) mle$par else ridge$par)
    ch <- choose_refit(ref)
    out$failed_refits <- sum(!vapply(ref, function(z) isTRUE(z$ok), TRUE)); out$n_supports <- length(uk)
    out$refit <- if (is.null(ch)) NULL else list(index = match(ch$key, keys), par = ch$par, key = ch$key, bic = ch$bic)
    out$secs_refit <- proc.time()[["elapsed"]] - t1
  }
  out
}
