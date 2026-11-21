# The user-facing fit of group BAR for MZICMP regression with nu estimated: the final procedure of Section 4 of the paper
# (notes/CSDA_PHASE1_SPEC.md, "The fitting function with the bound warning"). It runs the same steps as the job grBAR_R
# of code/scripts/run_mzicmp2_free.R with the grid start of code/R/mzicmp2_gridstart.R (as in Stage G3), and warns when
# tau-hat = log nu-hat ends at a bound of [-6, 3]. Source after code/R/mzicmp2_gridstart.R (and code/R/mzicmp2_hybrid.R
# for the hybrid evaluator); no existing function is changed.
#
# mzicmp_grbar(X, y, groups, hybrid = TRUE, region_file = "results/csda_p2_regions.csv")
#   X       n x p matrix of covariates; the same columns enter the mean part and the zero part.
#   y       counts.
#   groups  length-p vector of group labels 1..K for the columns of X (the same groups in both parts).
#   hybrid  TRUE: the hybrid CMP evaluator (Section 3), with the frozen region table in region_file; FALSE: the series.
# Returns a list: ok, why; par (full parameter vector: beta0, beta, tau, gamma0, gamma); tau, nu; groups (count and
# zero groups selected, labels 1..K each); key (as support_key); index and lambda chosen; bic; at_bound and which bound;
# start (tau of the start, and whether the grid start was used); path (lambda, converged, finite, bic, k, tau).
mzicmp_grbar <- function(X, y, groups, hybrid = TRUE, region_file = "results/csda_p2_regions.csv") {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X); K <- max(groups)
  stopifnot(length(y) == n, length(groups) == p, all(groups %in% seq_len(K)))
  old_M <- HYB$M; on.exit(HYB$M <- old_M, add = TRUE)
  if (hybrid) { if (is.null(HYB$M) || !identical(HYB$file, region_file)) hyb_load(region_file) } else HYB$M <- NULL
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp <- grbar_layout(groups)
  lams <- 10^seq(-2, log10(10 * n), length.out = 50)
  fail <- function(why, extra = list()) c(list(ok = FALSE, why = why, at_bound = NA), extra)
  MZG$info <- NULL
  R <- mzg_start(X, X, y, lik, 10)
  start <- list(tau = if (isTRUE(R$converged)) R$phi else NA_real_, projected = isTRUE(R$projected), grid_used = isTRUE(MZG$info$grid_used))
  if (!isTRUE(R$converged)) return(fail(R$why, list(start = start)))
  P <- mzw_bar_path(lik, grp, R$par, lams, n, p)
  path <- data.frame(lambda = vapply(P, `[[`, 0, "lambda"), converged = vapply(P, function(z) isTRUE(z$converged), TRUE),
                     finite = vapply(P, function(z) isTRUE(z$finite), TRUE), bic = vapply(P, function(z) as.numeric(z$bic), 0),
                     k = vapply(P, function(z) as.numeric(z$k), 0), tau = vapply(P, function(z) as.numeric(z$phi), 0))
  i <- mz2_choose(P)
  if (is.na(i)) return(fail("no converged fit on the grid", list(start = start, path = path)))
  par <- P[[i]]$par; tau <- par[p + 2]; key <- support_key(par[1 + seq_len(p)], par[p + 3 + seq_len(p)], groups)
  sel <- list(count = sort(unique(groups[par[1 + seq_len(p)] != 0])), zero = sort(unique(groups[par[p + 3 + seq_len(p)] != 0])))
  d <- abs(tau - c(-6, 3)); at_bound <- min(d) < 1e-3; which_bound <- if (at_bound) c("lower", "upper")[which.min(d)] else NA_character_
  if (at_bound)
    warning(sprintf(paste0("tau-hat = log nu-hat = %.4f is at the %s bound of [-6, 3] (groups selected: count {%s}, zero {%s}). ",
                           "Advice (Section 4.5): rerun the path with nu fixed at 1, refit this model and the new one without the ",
                           "penalty over a grid of tau from -6 to 3, and keep the one with the lower BIC."),
                    tau, which_bound, paste(sel$count, collapse = ","), paste(sel$zero, collapse = ",")), call. = FALSE)
  list(ok = TRUE, why = NA_character_, par = par, tau = tau, nu = exp(tau), groups = sel, key = key, index = i, lambda = lams[i],
       bic = P[[i]]$bic, at_bound = at_bound, which_bound = which_bound, start = start, path = path,
       evaluator = if (hybrid) paste("hybrid", HYB$hash) else "series")
}
