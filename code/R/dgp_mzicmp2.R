# Data for the second MZICMP round (notes/MZICMP2_SPEC.md, Part C). The covariates, settings and test sets of the
# feasibility study (code/R/dgp_mzicmp.R: mz_X, MZ_SETTINGS, MZ_GROUPS), with the slopes at strength "original" (the
# Simulation I slopes) or "half" (the slopes of the feasibility study), drawn with the new sampler (rmzicmp2).
# Seeds: x seed 2026111300 + 100000 h + 10000 s + r (h = 0 original, 1 half), y seed = x seed + 5000.
MZ2_BETA_ORIG <- c(-1, -0.5, -0.25, -0.1, 0.1, 0.25, 0.5, 0.75, rep(0.2, 8), rep(0, 24))
MZ2_GAMMA_ORIG <- c(0.4, 0.3, 0.2, 0.1, 0.1, 0.2, 0.3, 0.4, rep(0.2, 8), rep(0, 24))
mz2_slopes <- function(strength) { f <- switch(strength, original = 1, half = 0.5); list(beta = f * MZ2_BETA_ORIG, gamma = f * MZ2_GAMMA_ORIG) }
mz2_seed_x <- function(s, r, strength) 2026111300 + 100000 * (strength == "half") + 10000 * s + r
mz2_seed_y <- function(s, r, strength) mz2_seed_x(s, r, strength) + 5000

mz2_generate <- function(s, r, strength = "original") {
  st <- MZ_SETTINGS[s, ]; n <- st$n; sl <- mz2_slopes(strength)
  X <- mz_X(2 * n, st$rho, mz2_seed_x(s, r, strength))
  ev <- MZ_BETA0 + drop(X %*% sl$beta); ez <- st$gamma0 + drop(X %*% sl$gamma)
  set.seed(mz2_seed_y(s, r, strength))
  dr <- rmzicmp2(ev, ez, st$nu)
  tr <- seq_len(n); te <- n + seq_len(n)
  list(s = s, r = r, n = n, strength = strength, nu = st$nu, rho = st$rho, gamma0 = st$gamma0,
       seed_x = mz2_seed_x(s, r, strength), seed_y = mz2_seed_y(s, r, strength),
       X = unname(X[tr, ]), y = dr$y[tr], Xt = unname(X[te, ]), yt = dr$y[te], v_test = exp(ev[te]),
       beta = sl$beta, gamma = sl$gamma, truth = c(MZ_BETA0, sl$beta, log(st$nu), st$gamma0, sl$gamma),
       zero_share = mean(dr$y[tr] == 0), max_count = max(dr$y[tr]), mean_pi = mean(plogis(ez[tr])),
       mu_max = max(exp(ev[tr]) / (1 - plogis(ez[tr]))))
}
