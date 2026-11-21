# Tests of Amendment F-1 (notes/CSDA_PHASE1_SPEC.md): the options Z, zgroups and keep of mzicmp_grbar
# (code/R/mzicmp_fit.R), on the Stage G3 data sets s1 r1 and s2 r46 (seed base 2028100000, slopes halved).
#   T1 defaults give results identical to the previous version (code/R/frozen/mzicmp_fit_v1.R), series and H'.
#   T2 explicit Z = X, zgroups = groups, empty keep: identical to the defaults.
#   T3 zero part with its columns in reverse order: same choice, estimates within 1e-6 (tau) and 1e-5.
#   T4 every group kept, X = groups 1-2 (16 columns), Z = group 1 (8 columns): each converged path fit equals the
#      unpenalized ML fit of (X, Z) by mz2_newton (step limit of Amendment B-3) within 1e-5; k = 24.
#   T5 one kept group in each part (smallest labels not selected by the default fit of T1): kept groups selected and
#      nonzero, reported BIC = -2 loglik + log(n) k within 1e-8; score of the kept coefficients before the cutoff reported.
# Usage, from 04_GroupedRSO_ZINB/: OPENBLAS_NUM_THREADS=1 Rscript code/scripts/test_mzicmp_fit2.R [cores=10]
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(MASS); library(parallel) })
args <- commandArgs(trailingOnly = TRUE); cores <- 10
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "cores") cores <- as.integer(kv[2]) }
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R", "mzicmp2.R",
            "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R", "mzicmp2_hybrid.R",
            "mzicmp_fit.R")) source(file.path("code/R", f))
OLD <- new.env(); sys.source("code/R/frozen/mzicmp_fit_v1.R", envir = OLD)
REG <- "results/csda_p2_regions.csv"
gen <- mz2_generate
environment(gen) <- list2env(list(mz2_seed_x = function(s, r, strength) 2028100000 + 10000 * s + r,
                                  mz2_seed_y = function(s, r, strength) 2028100000 + 10000 * s + r + 5000), parent = globalenv())
D1 <- gen(1, 1, "half"); D2 <- gen(2, 46, "half"); G <- MZ_GROUPS; p <- ncol(D1$X)
quiet <- function(expr) { w <- NULL; v <- withCallingHandlers(expr, warning = function(m) { w <<- conditionMessage(m); invokeRestart("muffleWarning") })
  v$warned <- !is.null(w); v }
timed <- function(expr) { t0 <- proc.time()[["elapsed"]]; v <- expr; v$secs <- proc.time()[["elapsed"]] - t0; v }
FIELDS <- c("ok", "par", "tau", "groups", "key", "index", "lambda", "bic", "at_bound", "path", "warned")
same <- function(a, b) all(vapply(FIELDS, function(f) identical(a[[f]], b[[f]]), TRUE))

# Phase 1: T1 (8 fits), T2, T3, T4 (with its reference), in parallel.
jobs <- list()
for (s in 1:2) for (h in c(FALSE, TRUE)) {
  d <- if (s == 1) D1 else D2
  jobs[[sprintf("T1_new_s%d_%s", s, if (h) "H" else "S")]] <- local({ d <- d; h <- h; function() timed(quiet(mzicmp_grbar(d$X, d$y, G, hybrid = h))) })
  jobs[[sprintf("T1_old_s%d_%s", s, if (h) "H" else "S")]] <- local({ d <- d; h <- h; function() timed(quiet(OLD$mzicmp_grbar(d$X, d$y, G, hybrid = h))) })
}
jobs$T2 <- function() timed(quiet(mzicmp_grbar(D1$X, D1$y, G, Z = D1$X, zgroups = G, keep = list(count = integer(0), zero = integer(0)))))
jobs$T3 <- function() timed(quiet(mzicmp_grbar(D1$X, D1$y, G, Z = D1$X[, p:1], zgroups = G[p:1])))
c4 <- which(G %in% 1:2); z4 <- which(G == 1); X4 <- D1$X[, c4, drop = FALSE]; Z4 <- D1$X[, z4, drop = FALSE]
jobs$T4 <- function() timed(quiet(mzicmp_grbar(X4, D1$y, G[c4], Z = Z4, zgroups = rep(1L, length(z4)), keep = list(count = 1:2, zero = 1))))
jobs$T4_ref <- function() {
  hyb_load(REG); p4 <- ncol(X4); q4 <- ncol(Z4)
  lik <- mz2_guard(mz2_lik(X4, Z4, D1$y), X4, Z4); A <- mz2_eta_map(X4, Z4)
  A83 <- rbind(cbind(A[, seq_len(p4 + 1)], 0, A[, (p4 + 2):ncol(A)]), c(rep(0, p4 + 1), 1, rep(0, q4 + 1)))
  timed(mz2_newton(mz_null_start(D1$y, p4, q4), lik$ll, lik$score, lik$hess, A83, max_iter = 500)) }
cat(format(Sys.time()), "phase 1:", length(jobs), "jobs on", cores, "cores\n")
R1 <- mclapply(jobs, function(f) tryCatch(f(), error = function(e) list(ok = FALSE, why = paste("error:", conditionMessage(e)))), mc.cores = cores, mc.preschedule = FALSE)
names(R1) <- names(jobs)

# T1
t1 <- do.call(rbind, lapply(c("s1_S", "s1_H", "s2_S", "s2_H"), function(cs) { a <- R1[[paste0("T1_new_", cs)]]; b <- R1[[paste0("T1_old_", cs)]]
  data.frame(case = cs, identical = same(a, b), key = a$key, index = a$index, tau = a$tau, warned = a$warned, secs_new = a$secs, secs_old = b$secs) }))
t1$pass <- t1$identical & t1$warned == grepl("^s2", t1$case)
cat("\nT1 defaults vs the previous version\n"); print(t1, digits = 6)
# T2
pass2 <- same(R1$T2, R1$T1_new_s1_H); cat("\nT2 explicit arguments identical to the defaults:", pass2, "\n")
# T3
a <- R1$T1_new_s1_H; b <- R1$T3
if (isTRUE(b$ok)) {
  bp <- b$par; bp[p + 3 + seq_len(p)] <- rev(b$par[p + 3 + seq_len(p)])
  d3 <- c(tau = abs(a$tau - b$tau), coef = max(abs(a$par - bp)))
  pass3 <- identical(a$groups, b$groups) && a$key == b$key && a$index == b$index && d3[["tau"]] <= 1e-6 && d3[["coef"]] <= 1e-5
} else { d3 <- c(tau = NA, coef = NA); pass3 <- FALSE }
cat("\nT3 reversed zero part: groups", identical(a$groups, b$groups), "key", b$key, "index", b$index, "vs", a$index,
    sprintf("d_tau %.2e d_coef %.2e", d3[["tau"]], d3[["coef"]]), "pass", pass3, "\n")
# T4
f4 <- R1$T4; r4 <- R1$T4_ref; ref_ok <- isTRUE(r4$converged) && r4$par[ncol(X4) + 2] >= -6 && r4$par[ncol(X4) + 2] <= 3
if (isTRUE(f4$ok) && ref_ok) {
  # mzicmp_grbar does not return the parameter vectors of the path: the chosen fit is compared in every coefficient,
  # and every converged path fit in tau and BIC (recorded in the spec before the run)
  d4 <- max(abs(f4$par - r4$par)); conv <- f4$path$converged & f4$path$finite
  k_ok <- all(f4$path$k[conv] == 24); bic_ref <- -2 * r4$value + log(length(D1$y)) * 24
  d4b <- max(abs(f4$path$bic[conv] - bic_ref)); d4t <- max(abs(f4$path$tau[conv] - r4$par[ncol(X4) + 2]))
  pass4 <- any(conv) && d4 <= 1e-5 && d4t <= 1e-5 && d4b <= 1e-6 && k_ok && identical(f4$groups, list(count = 1:2, zero = 1L))
} else { d4 <- NA; d4b <- NA; d4t <- NA; conv <- FALSE; pass4 <- FALSE }
cat("\nT4 all kept: fit ok", isTRUE(f4$ok), "reference converged inside", ref_ok, "converged path fits", sum(conv), "of 50",
    sprintf("; max |chosen - ref| %.2e, path: max |tau - ref| %.2e, max |BIC - ref| %.2e", d4, d4t, d4b), "; groups", deparse(f4$groups),
    "; times", round(f4$secs), "s and", round(r4$secs), "s; pass", pass4, "\n")

# Phase 2: T5
sel <- R1$T1_new_s1_H$groups; K <- max(G)
kc <- min(setdiff(seq_len(K), sel$count)); kz <- min(setdiff(seq_len(K), sel$zero))
cat("\n", format(Sys.time()), "phase 2: T5 keeps count group", kc, "and zero group", kz, "\n")
f5 <- timed(quiet(mzicmp_grbar(D1$X, D1$y, G, keep = list(count = kc, zero = kz))))
pass5 <- FALSE
if (isTRUE(f5$ok)) {
  hyb_load(REG); lik <- mz2_guard(mz2_lik(D1$X, D1$X, D1$y), D1$X, D1$X); n <- length(D1$y)
  slopes <- c(1 + seq_len(p), p + 3 + seq_len(p)); k5 <- sum(f5$par[slopes] != 0)
  d5 <- abs(f5$bic - (-2 * lik$ll(f5$par) + log(n) * k5))
  nz <- c(count = sqrt(sum(f5$par[1 + which(G == kc)]^2)), zero = sqrt(sum(f5$par[p + 3 + which(G == kz)]^2)))
  pass5 <- kc %in% f5$groups$count && kz %in% f5$groups$zero && all(nz > 0) && d5 <= 1e-8
  # score of the kept coefficients before the cutoff: the chosen lambda rerun from the same start
  grp <- grbar_layout(G); kept <- c(1 + which(G == kc), p + 3 + which(G == kz)); grp[kept] <- 0
  MZG$info <- NULL; R <- mzg_start(D1$X, D1$X, D1$y, lik, 10)
  raw <- mzw_grbar_one(lik, grp, R$par, f5$lambda, p + 2)
  sc <- lik$score(raw$par)[kept]
  th <- raw$par; nr <- vapply(seq_len(max(grp)), function(g) sqrt(sum(th[grp == g]^2)), 0); th[grp > 0 & nr[pmax(grp, 1)] < 0.05] <- 0
  cat("T5: the rerun reproduces the chosen fit:", identical(th, f5$par), "\n")
  cat("T5: ok, groups", deparse(f5$groups), "index", f5$index, sprintf("tau %.4f", f5$tau), "k", k5,
      sprintf("|BIC - recomputed| %.2e; kept group norms %.3f (count) %.3f (zero)", d5, nz[["count"]], nz[["zero"]]),
      "\n    rerun of the chosen lambda converged", raw$converged, sprintf("; max |score| of the kept coefficients before the cutoff %.2e", max(abs(sc))),
      "; warning", f5$warned, sprintf("; %.0f s", f5$secs), "\n")
} else cat("T5: failed:", f5$why, "\n")
cat("\nResults: T1", all(t1$pass), "T2", pass2, "T3", pass3, "T4", pass4, "T5", pass5, "\n")
cat("Test:", if (all(t1$pass) && pass2 && pass3 && pass4 && pass5) "PASS" else "FAIL", "\n")
saveRDS(list(R1 = R1, T5 = f5), file.path(Sys.getenv("TEST_OUT", tempdir()), "test_mzicmp_fit2.rds"))
