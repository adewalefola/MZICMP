# Part L of notes/MZICMP2_SPEC.md: the grid fallback for the ridge fit at fixed phi. Source after mzicmp2_gridstart.R;
# nothing there or earlier is changed. First the ridge fit of Part M at the fixed phi from the null start (mz2_fit_fixed,
# penalty xi on the slopes). Only if it does not converge: the ridge fits of Stage G2 (mzg_grid_fits: null start, upward
# pass, downward pass) on the grid -3, -2.75, ..., 3 with the fixed phi added; the fallback is the converged fit at that
# phi with the largest penalized log-likelihood (ties in the order null, upward, downward).
# MZL$info records, for the last call, whether the fallback was used, the values at phi and the pass chosen.
MZL <- new.env()
mzl_ridge_fixed <- function(X, Z, y, lik, phi, xi = 10) {
  f0 <- tryCatch(mz2_fit_fixed(X, Z, y, lik, phi, xi = xi), error = function(e) list(converged = FALSE))
  if (isTRUE(f0$converged)) { MZL$info <- list(used = FALSE); return(f0) }
  grid <- sort(unique(c(MZG_GRID, phi))); k <- which(grid == phi); stopifnot(length(k) == 1)
  GF <- mzg_grid_fits(X, Z, y, lik, xi, grid = grid); v <- GF$values[k, ]
  MZL$info <- list(used = TRUE, values = v, grid_size = length(grid), pass = NA_character_)
  if (!any(is.finite(v))) return(list(converged = FALSE))
  j <- which.max(v); MZL$info$pass <- names(v)[j]
  GF[[c("null", "up", "down")[j]]][[k]]
}
