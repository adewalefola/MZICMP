# Zero-inflated negative binomial (ZINB) log-likelihood, score and Hessian, and maximum likelihood.
#
# Parameter vector (the order used by GRAZIM): par = (beta0, beta, a, gamma0, gamma), with a = log(alpha) = -log(theta),
# theta the NB size, mu = exp(beta0 + x'beta) and pi = plogis(gamma0 + z'gamma) the structural-zero probability:
#   y = 0: log(pi + (1 - pi) f0),  f0 = (theta / (theta + mu))^theta
#   y > 0: log(1 - pi) + lgamma(y + theta) - lgamma(theta) - lgamma(y + 1) + theta log(theta / (theta + mu))
#          + y log(mu / (theta + mu))
# The score is analytic; the Hessian is the central difference of the score (checked against numDeriv and GRAZIM in
# code/scripts/check_zinb.R).

zinb_split <- function(par, p, q) {
  list(b0 = par[1], b = par[1 + seq_len(p)], a = par[p + 2], g0 = par[p + 3], g = par[p + 3 + seq_len(q)])
}

zinb_parts <- function(par, X, Z, y) {
  s <- zinb_split(par, ncol(X), ncol(Z))
  eta_c <- s$b0 + drop(X %*% s$b); eta_z <- s$g0 + drop(Z %*% s$g)
  list(mu = exp(eta_c), theta = exp(-s$a), eta_z = eta_z, pi = plogis(eta_z),
       log_pi = plogis(eta_z, log.p = TRUE), log_1mpi = plogis(-eta_z, log.p = TRUE))
}

zinb_loglik <- function(par, X, Z, y) {
  u <- zinb_parts(par, X, Z, y); th <- u$theta; mu <- u$mu
  log_f0 <- th * (log(th) - log(th + mu))
  z0 <- y == 0
  a1 <- u$log_pi[z0]; a2 <- u$log_1mpi[z0] + log_f0[z0]
  m <- pmax(a1, a2)
  l0 <- m + log(exp(a1 - m) + exp(a2 - m))
  yp <- y[!z0]; mup <- mu[!z0]
  l1 <- u$log_1mpi[!z0] + lgamma(yp + th) - lgamma(th) - lgamma(yp + 1) + th * (log(th) - log(th + mup)) +
    yp * (log(mup) - log(th + mup))
  sum(l0) + sum(l1)
}

zinb_score <- function(par, X, Z, y) {
  u <- zinb_parts(par, X, Z, y); th <- u$theta; mu <- u$mu; pi <- u$pi
  z0 <- y == 0
  d_c <- numeric(length(y)); d_z <- numeric(length(y)); d_th <- numeric(length(y))
  # y > 0
  yp <- y[!z0]; mup <- mu[!z0]
  d_c[!z0] <- th * (yp - mup) / (th + mup)
  d_z[!z0] <- -pi[!z0]
  d_th[!z0] <- digamma(yp + th) - digamma(th) + log(th / (th + mup)) + (mup - yp) / (th + mup)
  # y = 0: weight r = (1 - pi) f0 / (pi + (1 - pi) f0), computed on the log scale
  mu0 <- mu[z0]
  log_f0 <- th * (log(th) - log(th + mu0))
  r <- plogis(u$log_1mpi[z0] + log_f0 - u$log_pi[z0])
  d_c[z0] <- -r * th * mu0 / (th + mu0)
  d_z[z0] <- (1 - r) - pi[z0]
  d_th[z0] <- r * (log(th / (th + mu0)) + mu0 / (th + mu0))
  c(sum(d_c), drop(crossprod(X, d_c)), -th * sum(d_th), sum(d_z), drop(crossprod(Z, d_z)))
}

zinb_hessian <- function(par, X, Z, y, h = 1e-5) {
  k <- length(par); H <- matrix(0, k, k)
  for (j in seq_len(k)) {
    e <- numeric(k); e[j] <- h * max(1, abs(par[j]))
    H[, j] <- (zinb_score(par + e, X, Z, y) - zinb_score(par - e, X, Z, y)) / (2 * e[j])
  }
  (H + t(H)) / 2
}

# Engine switch: options(zinb.engine = "cpp") uses the C++ score and Hessian of code/src/grrso_fast.cpp (loaded by
# code/R/fast.R); the default is the R code above.
.zinb_score <- function(par, X, Z, y) if (identical(getOption("zinb.engine"), "cpp")) drop(zinb_score_cpp(par, X, Z, y)) else zinb_score(par, X, Z, y)
.zinb_hessian <- function(par, X, Z, y) if (identical(getOption("zinb.engine"), "cpp")) zinb_hessian_cpp(par, X, Z, y) else zinb_hessian(par, X, Z, y)

# Maximum likelihood by Newton-Raphson with step halving, from `start` (default: pscl::zeroinfl). X or Z may have zero
# columns (intercept-only part). Returns par, loglik, the observed information and convergence information.
zinb_mle <- function(X, Z, y, start = NULL, tol = 1e-8, max_iter = 200) {
  p <- ncol(X); q <- ncol(Z)
  if (is.null(start)) start <- zinb_start(X, Z, y)
  par <- start; ll <- zinb_loglik(par, X, Z, y); conv <- FALSE; it <- 0
  while (it < max_iter) {
    it <- it + 1
    g <- .zinb_score(par, X, Z, y)
    H <- -.zinb_hessian(par, X, Z, y)
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step)) || sum(step * g) <= 0) step <- g / max(1, sqrt(sum(g^2)))  # ascent fallback
    s <- 1; new <- par + step; nll <- zinb_loglik(new, X, Z, y)
    while ((!is.finite(nll) || nll < ll - 1e-12) && s > 1e-10) { s <- s / 2; new <- par + s * step; nll <- zinb_loglik(new, X, Z, y) }
    if (!is.finite(nll) || nll < ll - 1e-12) break
    done <- abs(nll - ll) < tol * (1 + abs(ll)) && max(abs(new - par)) < 1e-6
    par <- new; ll <- nll
    if (done) { conv <- TRUE; break }
  }
  g <- .zinb_score(par, X, Z, y)
  list(par = par, loglik = ll, info = -.zinb_hessian(par, X, Z, y), converged = conv && max(abs(g)) < 1e-4,
       max_score = max(abs(g)), iter = it)
}

zinb_start <- function(X, Z, y) {
  d <- data.frame(y = y)
  fx <- if (ncol(X)) { d <- cbind(d, setNames(as.data.frame(X), paste0("x", seq_len(ncol(X))))); paste0("x", seq_len(ncol(X)), collapse = " + ") } else "1"
  fz <- if (ncol(Z)) { d <- cbind(d, setNames(as.data.frame(Z), paste0("z", seq_len(ncol(Z))))); paste0("z", seq_len(ncol(Z)), collapse = " + ") } else "1"
  fit <- suppressWarnings(pscl::zeroinfl(as.formula(paste("y ~", fx, "|", fz)), data = d, dist = "negbin", link = "logit"))
  unname(c(fit$coefficients$count, -log(fit$theta), fit$coefficients$zero))
}
