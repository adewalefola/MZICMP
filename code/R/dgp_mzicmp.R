# Data for the MZICMP feasibility study (notes/MZICMP_SPEC.md, Section 4). Needs code/R/mzicmp.R and MASS.
# X: the steps of datagen.sim1.func (from_professor/2026-11-08_sim1_WhatsApp/sim1_final.R) that build X, copied in the
# same order so that the same seedval gives the same X (check C8). y: MZICMP draws from a separate seed.

MZ_GROUPS <- rep(1:5, each = 8)
MZ_BETA <- 0.5 * c(-1, -0.5, -0.25, -0.1, 0.1, 0.25, 0.5, 0.75, rep(0.2, 8), rep(0, 24))      # Amendment 1: half the Simulation I slopes
MZ_GAMMA <- 0.5 * c(0.4, 0.3, 0.2, 0.1, 0.1, 0.2, 0.3, 0.4, rep(0.2, 8), rep(0, 24))      # Amendment 1
MZ_BETA0 <- 1
MZ_SETTINGS <- rbind(
  expand.grid(gamma0 = c(-1, 0), rho = c(0, 0.8), nu = c(0.5, 2))[, c("nu", "rho", "gamma0")],
  data.frame(nu = c(0.5, 2), rho = 0.8, gamma0 = -1))
MZ_SETTINGS$n <- c(rep(200, 8), rep(1000, 2)); MZ_SETTINGS$s <- seq_len(nrow(MZ_SETTINGS))
mz_seed_x <- function(s, r) 2026111200 + 10000 * s + r
mz_seed_y <- function(s, r) mz_seed_x(s, r) + 5000

mz_X <- function(n_total, rho, seedval, grpsize = rep(8, 5)) {
  set.seed(seedval)
  n <- n_total; p <- sum(grpsize); ngrp <- length(grpsize)
  R <- matrix(rnorm(n * p), n, p)
  V <- matrix(0, ngrp, ngrp)
  for (i in 1:ngrp) for (j in 1:ngrp) V[i, j] <- rho^(abs(i - j))
  Zl <- MASS::mvrnorm(n, mu = rep(0, ngrp), Sigma = V)
  X <- matrix(0, n, p)
  for (g in 1:ngrp) for (j in 1:grpsize[g]) X[, (g - 1) * grpsize[g] + j] <- (Zl[, g] + R[, (g - 1) * grpsize[g] + j]) / sqrt(2)
  X <- scale(X)
  colnames(X) <- paste("X", seq_len(ncol(X)), sep = "")
  X
}

mz_generate <- function(s, r) {
  st <- MZ_SETTINGS[s, ]; n <- st$n
  X <- mz_X(2 * n, st$rho, mz_seed_x(s, r))
  ev <- MZ_BETA0 + drop(X %*% MZ_BETA); ez <- st$gamma0 + drop(X %*% MZ_GAMMA)
  set.seed(mz_seed_y(s, r))
  dr <- rmzicmp(ev, ez, st$nu)
  tr <- seq_len(n); te <- n + seq_len(n)
  list(s = s, r = r, n = n, nu = st$nu, rho = st$rho, gamma0 = st$gamma0, seed_x = mz_seed_x(s, r), seed_y = mz_seed_y(s, r),
       X = unname(X[tr, ]), y = dr$y[tr], Xt = unname(X[te, ]), yt = dr$y[te], v_test = exp(ev[te]),
       truth = c(MZ_BETA0, MZ_BETA, log(st$nu), st$gamma0, MZ_GAMMA), J_truth = dr$J,
       zero_share = mean(dr$y[tr] == 0), max_count = max(dr$y[tr]), mean_pi = mean(plogis(ez[tr])))
}
