# Stage P3-1 (a) (notes/CSDA_PHASE1_SPEC.md, Stage P3): the reference evaluator for whole data sets. Source after
# mzicmp2.R and mzicmp2_hybrid.R. ref_use(TRUE) swaps the reference in for cmp_solve_t2 and cmp_mom2 (the functions the
# likelihood code calls), in the same way as the hybrid; ref_use(FALSE) puts back the hybrid versions (which act as the
# series when HYB$M is NULL). The reference: t by Newton on the MPFR mean and variance, started at the series t, until
# |log m - log mu| < 1e-14 (at most 5 steps); every moment, E(log Y!) (centred) and the log-density at y from MPFR
# (code/src/cmp_mpfr_ref2.cpp) at that t.
local({
  D <- Sys.getenv("MPFR_ROOT")                     # MPFR and GMP headers: the system ones unless MPFR_ROOT is set
  old <- Sys.getenv(c("PKG_CPPFLAGS", "PKG_LIBS"))
  if (nzchar(D)) Sys.setenv(PKG_CPPFLAGS = sprintf("-I%s/include -I%s/include/x86_64-linux-gnu", D, D),
                            PKG_LIBS = sprintf("-L%s/lib/x86_64-linux-gnu -lmpfr -lgmp", D)) else Sys.setenv(PKG_LIBS = "-lmpfr -lgmp")
  on.exit(do.call(Sys.setenv, as.list(old)))
  Rcpp::sourceCpp("code/src/cmp_mpfr_ref2.cpp", cacheDir = "code/src/.build")
})
REF <- new.env()
REF$solve_hyb <- cmp_solve_t2; REF$mom_hyb <- cmp_mom2

ref_solve_t <- function(mu, nu, y = numeric(0), tol = 1e-12, max_iter = 100, t0 = NULL) {
  HM <- HYB$M; HYB$M <- NULL; on.exit(HYB$M <- HM)
  t <- as.numeric(REF$solve_hyb(mu, nu, t0 = t0)$t)                  # the series t (HYB$M NULL)
  for (i in seq_along(t)) for (k in 1:5) {
    R <- cmp_mpfr_ref2(t[i], nu, numeric(0))$ref; e <- log(R[["m"]]) - log(mu[i])
    if (abs(e) < 1e-14) break
    t[i] <- t[i] - e * R[["m"]] / R[["V"]] }
  list(t = t)
}

ref_mom <- function(t, nu, y = numeric(0), third = TRUE) {
  tt <- as.numeric(t); n <- length(tt); hy <- length(y) == n
  F <- c("logZ", "m", "el", "V", "C", "W", "k3", "k21", "k12", "mode", "eg", "logS", "a", "b", "logBL", "logBR", "lfy", "dlgy")
  out <- setNames(lapply(F, function(f) rep(NA_real_, n)), F)
  for (i in seq_len(n)) {
    z <- cmp_mpfr_ref2(tt[i], nu, if (hy) as.numeric(y[i]) else numeric(0)); R <- z$ref
    for (f in c("logZ", "m", "el", "V", "C", "W", "k3", "k21", "k12", "logS")) out[[f]][i] <- R[[f]]
    out$mode[i] <- R[["mode"]]; out$eg[i] <- z$eg
    if (hy) { out$lfy[i] <- z$lfy; out$dlgy[i] <- z$dlgy } }
  out$err <- rep(0L, n)
  out
}

ref_use <- function(on) {
  if (on) { assign("cmp_solve_t2", ref_solve_t, envir = globalenv()); assign("cmp_mom2", ref_mom, envir = globalenv()) }
  else { assign("cmp_solve_t2", REF$solve_hyb, envir = globalenv()); assign("cmp_mom2", REF$mom_hyb, envir = globalenv()) }
  invisible(on)
}
