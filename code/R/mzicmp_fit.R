# The user-facing fit of group BAR for MZICMP regression with nu estimated: the final procedure of Section 4 of the paper
# (notes/CSDA_PHASE1_SPEC.md, "The fitting function with the bound warning" and Amendment F-1). It runs the same steps as
# the job grBAR_R of code/scripts/run_mzicmp2_free.R with the grid start of code/R/mzicmp2_gridstart.R (as in Stage G3),
# and warns when tau-hat = log nu-hat ends at a bound of [-6, 3]. Source after code/R/mzicmp2_gridstart.R (and
# code/R/mzicmp2_hybrid.R for the hybrid evaluator); no other function is changed.
#
# mzicmp_grbar(X, y, groups, Z = NULL, zgroups = NULL, keep = NULL, hybrid = TRUE, region_file = "results/csda_p2_regions.csv")
#   X        n x p matrix of covariates of the mean (count) part.
#   y        counts.
#   groups   length-p vector of group labels 1..K for the columns of X.
#   Z        n x q matrix of covariates of the zero part; NULL (default): the same columns as X.
#   zgroups  length-q vector of group labels 1..Kz for the columns of Z; NULL (default): groups (Z must then be NULL).
#   keep     list(count = labels of groups, zero = labels of zgroups) of groups that are never penalized and so always
#            stay in the model; NULL (default): none.
#   hybrid   TRUE: the hybrid CMP evaluator (Section 3), with the frozen region table in region_file; FALSE: the series.
# With the defaults the result is that of the version before Amendment F-1 (code/R/frozen/mzicmp_fit_v1.R).
# Returns a list: ok, why; par (full parameter vector: beta0, beta (p), tau, gamma0, gamma (q)); tau, nu; groups (count
# and zero groups selected, labels of groups and zgroups; kept groups always included); key (count labels, then K + the
# zero labels, as support_key); index and lambda chosen; bic (-2 loglik + log(n) k, k = nonzero slopes, kept ones
# included); at_bound and which bound; start (tau of the start, and whether the grid start was used); path (lambda,
# converged, finite, bic, k, tau); evaluator; keep, zgroups, q.
mzicmp_grbar <- function(X, y, groups, Z = NULL, zgroups = NULL, keep = NULL, hybrid = TRUE, region_file = "results/csda_p2_regions.csv") {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X); K <- max(groups)
  stopifnot(length(y) == n, length(groups) == p, all(groups %in% seq_len(K)))
  if (is.null(Z)) Z <- X else { Z <- as.matrix(Z); stopifnot(nrow(Z) == n, !is.null(zgroups)) }
  if (is.null(zgroups)) zgroups <- groups
  q <- ncol(Z); Kz <- max(zgroups)
  stopifnot(length(zgroups) == q, all(zgroups %in% seq_len(Kz)))
  keep <- list(count = sort(unique(as.integer(keep$count))), zero = sort(unique(as.integer(keep$zero))))
  stopifnot(all(keep$count %in% groups), all(keep$zero %in% zgroups))
  old_M <- HYB$M; on.exit(HYB$M <- old_M, add = TRUE)
  if (hybrid) { if (is.null(HYB$M) || !identical(HYB$file, region_file)) hyb_load(region_file) } else HYB$M <- NULL
  lik <- mz2_guard(mz2_lik(X, Z, y), X, Z)
  grp <- c(0, groups, 0, 0, K + zgroups)                                       # grbar_layout(groups) when Z = X
  kept <- which(c(FALSE, groups %in% keep$count, FALSE, FALSE, zgroups %in% keep$zero))
  grp[kept] <- 0                                                               # kept slopes: unpenalized, like the intercepts and tau
  lams <- 10^seq(-2, log10(10 * n), length.out = 50)
  fail <- function(why, extra = list()) c(list(ok = FALSE, why = why, at_bound = NA), extra)
  MZG$info <- NULL
  R <- mzg_start(X, Z, y, lik, 10)
  start <- list(tau = if (isTRUE(R$converged)) R$phi else NA_real_, projected = isTRUE(R$projected), grid_used = isTRUE(MZG$info$grid_used))
  if (!isTRUE(R$converged)) return(fail(R$why, list(start = start)))
  P <- mzw_bar_path(lik, grp, R$par, lams, n, p)
  if (length(kept))                                                            # Amendment F-1: kept slopes counted in k and the BIC
    P <- lapply(P, function(z) { if (isTRUE(z$finite)) { nk <- sum(z$par[kept] != 0); z$k <- z$k + nk; z$bic <- z$bic + log(n) * nk }; z })
  path <- data.frame(lambda = vapply(P, `[[`, 0, "lambda"), converged = vapply(P, function(z) isTRUE(z$converged), TRUE),
                     finite = vapply(P, function(z) isTRUE(z$finite), TRUE), bic = vapply(P, function(z) as.numeric(z$bic), 0),
                     k = vapply(P, function(z) as.numeric(z$k), 0), tau = vapply(P, function(z) as.numeric(z$phi), 0))
  i <- mz2_choose(P)
  if (is.na(i)) return(fail("no converged fit on the grid", list(start = start, path = path)))
  par <- P[[i]]$par; tau <- par[p + 2]
  sel <- list(count = sort(unique(groups[par[1 + seq_len(p)] != 0])), zero = sort(unique(zgroups[par[p + 3 + seq_len(q)] != 0])))
  key <- paste(c(sel$count, K + sel$zero), collapse = ",")
  d <- abs(tau - c(-6, 3)); at_bound <- min(d) < 1e-3; which_bound <- if (at_bound) c("lower", "upper")[which.min(d)] else NA_character_
  if (at_bound)
    warning(sprintf(paste0("tau-hat = log nu-hat = %.4f is at the %s bound of [-6, 3] (groups selected: count {%s}, zero {%s}); ",
                           "at_bound is TRUE in the result. Such fits are flagged, not changed (Section 4.5): at the lower bound the ",
                           "CMP component is close to its geometric limit, and with no group selected nu may absorb the overdispersion."),
                    tau, which_bound, paste(sel$count, collapse = ","), paste(sel$zero, collapse = ",")), call. = FALSE)
  list(ok = TRUE, why = NA_character_, par = par, tau = tau, nu = exp(tau), groups = sel, key = key, index = i, lambda = lams[i],
       bic = P[[i]]$bic, at_bound = at_bound, which_bound = which_bound, start = start, path = path,
       evaluator = if (hybrid) paste("hybrid", HYB$hash) else "series", keep = keep, zgroups = zgroups, q = q)
}
