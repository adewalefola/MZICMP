# Stage P2 hybrid evaluation (notes/CSDA_PHASE1_SPEC.md, Amendments P2-1 and P2-2). Source after mzicmp2.R: replaces
# cmp_solve_t2 and cmp_mom2 by versions with the same arguments and outputs that use the Gaunt expansion (method G,
# code/src/cmp_gaunt.cpp) for the observations whose exact (log mu, log nu) lies in a G cell of the frozen region
# table, and the existing series code for all others. The choice travels with t as the attribute "useG"; without it,
# cmp_mom2 uses the series. Data generation (rmzicmp2) keeps the series rate solve, so generated data are unchanged.
# Call hyb_load() to read the region table; before that, everything uses the series.
Rcpp::sourceCpp("code/src/cmp_gaunt.cpp", cacheDir = "code/src/.build")
if (!exists("cmp_solve_t2_series")) { cmp_solve_t2_series <- cmp_solve_t2; cmp_mom2_series <- cmp_mom2 }
environment(rmzicmp2) <- list2env(list(cmp_solve_t2 = cmp_solve_t2_series), parent = globalenv())

HYB <- new.env()
HYB$M <- NULL
hyb_load <- function(file = "results/csda_p2_regions.csv") {
  R <- read.csv(file, stringsAsFactors = FALSE)
  lm <- sort(unique(R$logmu)); ln <- sort(unique(R$lognu))
  stopifnot(isTRUE(all.equal(diff(lm), rep(0.25, length(lm) - 1))), isTRUE(all.equal(diff(ln), rep(0.25, length(ln) - 1))))
  M <- matrix(FALSE, length(lm), length(ln))
  M[cbind(round((R$logmu - lm[1]) / 0.25) + 1, round((R$lognu - ln[1]) / 0.25) + 1)] <- R$method == "G"
  above <- vapply(ln, function(b) R$above18_rule[abs(R$lognu - b) < 1e-9][1] == "G", TRUE)
  HYB$M <- M; HYB$lm0 <- lm[1]; HYB$ln0 <- ln[1]; HYB$above <- above; HYB$file <- file
  HYB$hash <- substr(digest_sha256(file), 1, 16)
  invisible(HYB$hash)
}
digest_sha256 <- function(file) { out <- system2("sha256sum", file, stdout = TRUE); strsplit(out, " ")[[1]][1] }

# TRUE where G is used for target mean mu at dispersion nu
hyb_useG <- function(mu, nu) {
  n <- length(mu); out <- rep(FALSE, n)
  if (is.null(HYB$M)) return(out)
  j <- round((log(nu) - HYB$ln0) / 0.25) + 1
  if (!is.finite(j) || j < 1 || j > ncol(HYB$M)) return(out)
  a <- log(mu); i <- round((a - HYB$lm0) / 0.25) + 1
  ins <- is.finite(i) & i >= 1 & i <= nrow(HYB$M); out[ins] <- HYB$M[cbind(i[ins], j)]
  abv <- is.finite(i) & i > nrow(HYB$M); out[abv] <- HYB$above[j]
  out
}

# Newton on log m with G's m and V (steps bounded by 2, as the series solve); ok = FALSE where it fails. Start from the
# leading terms of the expansion, m ~ z + (1 - nu) / (2 nu) with z = exp(t / nu) (cmp_t_start's formula for nu >= 0.05,
# used here for every nu: its geometric start for nu < 0.05 lies outside G's domain, mode >= 1).
hyb_solve_G <- function(mu, nu, t0 = NULL, tol = 1e-12, max_iter = 100) {
  ts <- nu * log(pmax(mu + (nu - 1) / (2 * nu), mu / 2)); t <- ts
  if (!is.null(t0) && length(t0) == length(mu)) { w <- is.finite(t0) & abs(t0 - ts) <= 2; t[w] <- t0[w] }
  n <- length(mu); done <- rep(FALSE, n); ok <- rep(TRUE, n)
  for (it in seq_len(max_iter)) {
    i <- which(!done & ok); if (!length(i)) break
    G <- cmp_gaunt_cpp(t[i], nu, numeric(0))
    bad <- G$err != 0 | !is.finite(G$m) | !(G$m > 0) | !is.finite(G$V) | !(G$V > 0)
    ok[i[bad]] <- FALSE; i <- i[!bad]; m <- G$m[!bad]; V <- G$V[!bad]
    e <- log(m) - log(mu[i]); conv <- abs(e) < tol; done[i[conv]] <- TRUE
    k <- !conv; t[i[k]] <- t[i[k]] + pmax(pmin(-e[k] * m[k] / V[k], 2), -2)
  }
  ok <- ok & done
  list(t = t, ok = ok)
}

cmp_solve_t2 <- function(mu, nu, y = numeric(0), tol = 1e-12, max_iter = 100, t0 = NULL) {
  if (any(!is.finite(mu)) || any(mu <= 0) || !is.finite(nu) || nu <= 0) stop("cmp_solve_t2: invalid mean or dispersion")
  n <- length(mu); g <- hyb_useG(mu, nu); t <- rep(NA_real_, n); has0 <- !is.null(t0) && length(t0) == n
  if (any(g)) { ig <- which(g); r <- hyb_solve_G(mu[ig], nu, if (has0) as.numeric(t0)[ig] else NULL, tol)
    t[ig[r$ok]] <- r$t[r$ok]; g[ig[!r$ok]] <- FALSE }
  if (any(!g)) { is <- which(!g); s <- cmp_solve_t2_series(mu[is], nu, numeric(0), tol, max_iter, if (has0) as.numeric(t0)[is] else NULL)
    t[is] <- s$t }
  attr(t, "useG") <- g
  list(t = t)
}

cmp_mom2 <- function(t, nu, y = numeric(0), third = TRUE) {
  g <- attr(t, "useG"); tt <- as.numeric(t); n <- length(tt); hy <- length(y) == n
  if (is.null(g) || length(g) != n || !any(g)) return(cmp_mom2_series(tt, nu, y, third))
  ig <- which(g); G <- cmp_gaunt_cpp(tt[ig], nu, if (hy) as.numeric(y[ig]) else numeric(0))
  if (any(G$err != 0)) stop("cmp_mom2 (hybrid): G failed at a solved point")
  is <- which(!g); S <- if (length(is)) cmp_mom2_series(tt[is], nu, if (hy) y[is] else numeric(0), third) else NULL
  F <- c("logZ", "m", "el", "V", "C", "W", "k3", "k21", "k12", "mode", "eg", "logS", "a", "b", "logBL", "logBR", "lfy", "dlgy", "err")
  out <- lapply(F, function(f) { v <- rep(NA_real_, n); if (!is.null(G[[f]])) v[ig] <- G[[f]]; if (length(is)) v[is] <- S[[f]]; v })
  names(out) <- F; out$err <- as.integer(ifelse(is.na(out$err), 0L, out$err))
  if (!hy) { out$lfy[] <- NA_real_; out$dlgy[] <- NA_real_ }
  out
}
