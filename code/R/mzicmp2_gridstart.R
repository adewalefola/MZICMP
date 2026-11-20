# Stage G2 of Part G (notes/MZICMP2_SPEC.md): the grid start of group BAR. Source after mzicmp2_free.R; nothing there is
# changed. The start of Part M (mzw_ridge, phi free) is computed first; only if it fails, the start is the best ridge fit
# at fixed phi over the grid -3, -2.75, ..., 3. At each grid value the ridge fit (mz2_fit_fixed, penalty xi on the
# slopes) is computed from three starts: the null start; the upward pass (from the last converged upward-pass fit below,
# else the null start); the downward pass (likewise from 3 down). The value at a grid point is the largest penalized
# log-likelihood among its converged fits; the start is the best grid point (ties to the smaller phi).
# MZG$info records, for the last call, whether the grid start was used, the Part M reason, and the choice.
MZG <- new.env()
MZG_GRID <- seq(-3, 3, by = 0.25)
mzg_grid_fits <- function(X, Z, y, lik, xi = 10, grid = MZG_GRID) {
  K <- length(grid); okf <- function(f) isTRUE(f$converged) && is.finite(f$value)
  fit <- function(ph, start) tryCatch(mz2_fit_fixed(X, Z, y, lik, ph, xi = xi, start = start), error = function(e) list(converged = FALSE, value = NA_real_))
  nul <- lapply(grid, function(ph) fit(ph, NULL))
  pass <- function(ord) { out <- vector("list", K); last <- NULL
    for (k in ord) { f <- if (is.null(last)) nul[[k]] else fit(grid[k], last$theta); out[[k]] <- f; if (okf(f)) last <- f }
    out }
  up <- pass(seq_len(K)); dn <- pass(rev(seq_len(K)))
  val <- function(f) if (okf(f)) f$value else -Inf
  V <- cbind(null = vapply(nul, val, 0), up = vapply(up, val, 0), down = vapply(dn, val, 0))
  list(grid = grid, null = nul, up = up, down = dn, values = V)
}
mzg_start <- function(X, Z, y, lik, xi = 10) {
  R <- mzw_ridge(X, Z, y, lik, xi)
  if (isTRUE(R$converged)) { MZG$info <- list(grid_used = FALSE, why_free = NA_character_); return(R) }
  GF <- mzg_grid_fits(X, Z, y, lik, xi); best <- apply(GF$values, 1, max)
  MZG$info <- list(grid_used = TRUE, why_free = R$why, values = GF$values)
  if (!any(is.finite(best))) return(list(converged = FALSE, why = "grid start: no converged ridge fit"))
  k <- which.max(best); j <- which.max(GF$values[k, ]); f <- GF[[c("null", "up", "down")[j]]][[k]]
  MZG$info$phi <- GF$grid[k]; MZG$info$at_end <- GF$grid[k] %in% range(GF$grid); MZG$info$pass <- colnames(GF$values)[j]
  list(converged = TRUE, par = f$par, phi = GF$grid[k], projected = FALSE)
}
