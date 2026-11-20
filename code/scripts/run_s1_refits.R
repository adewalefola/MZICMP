# Stage S1 (notes/CSDA_PHASE1_SPEC.md): unpenalized refits at a common nu of every eligible support on the saved Part P
# paths (results/raw/mzicmp2_pathcorr: grBAR_free, gALasso_bar, gLasso_bar), on the Part P data sets (Part M, seed base
# 2027100000, slopes halved; settings 3, 4, 7, 8, r = 1-100; setting 9, r = 1-50). For each data set and each common
# phi (primary: group BAR's chosen phi-hat; oracle: log true nu), every support of the union of eligible supports is
# refitted by mz2_fit_fixed (xi = 0) on its columns, with the guarded likelihood, from three starts (S1 the sub-vector
# of the unpenalized full-model fit at that phi, if converged and max |par| < 50; S2 the sub-vector of the ridge fit,
# xi = 10, if converged; S3 the null start); the refit is the converged fit with the highest log-likelihood.
# One task per data set, each in its own process; the parent stops a task after 3 hours (tools::pskill, Stage P3-0).
# Usage, from the repository root: Rscript code/scripts/run_s1_refits.R evaluator=hybrid|series [workers=20] [test=<dir>]
#   test=<dir>: the code test of Stage S1 (setting 3, r = 101, and setting 9, r = 51, with the supports of the r = 1
#   paths of the same settings), written to <dir>.
# Output: results/raw/csda_s1_refits/s<s>_r<r>.rds; log results/raw/csda_s1_refits.log
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(MASS); library(parallel) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R", "mzicmp2.R", "dgp_mzicmp2.R",
            "mzicmp2_methods.R", "mzicmp2_hybrid.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); evaluator <- NA_character_; workers <- 20; test <- NA_character_
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "evaluator") evaluator <- kv[2]; if (kv[1] == "workers") workers <- as.integer(kv[2])
  if (kv[1] == "test") test <- kv[2] }
stopifnot(evaluator %in% c("hybrid", "series"))
HASH <- hyb_load("results/csda_p2_regions.csv"); stopifnot(HASH == "ec4c52a7ae451675"); MSAVED <- HYB$M; HYB$M <- NULL
genM <- mz2_generate
environment(genM) <- list2env(list(mz2_seed_x = function(s, r, strength) 2027100000 + 10000 * s + r,
                                   mz2_seed_y = function(s, r, strength) 2027100000 + 10000 * s + r + 5000), parent = globalenv())
PATHS <- "results/raw/mzicmp2_pathcorr"; JOBS <- c("grBAR_free", "gALasso_bar", "gLasso_bar")
OUT <- if (is.na(test)) "results/raw/csda_s1_refits" else test; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LIMIT <- 3 * 3600

eligible <- function(v) { P <- v$path; if (is.null(P)) return(character(0)); unique(P$key[P$converged & P$finite & is.finite(P$bic)]) }
sub_theta <- function(th, cx, cz, p, q) c(th[1], th[1 + cx], th[p + 2], th[p + 2 + cz])   # theta = (b0, beta, g0, gamma), no phi
one_support <- function(key, X, y, phi, full, ridge, p) {
  kg <- key_groups(key, 5); cx <- which(MZ_GROUPS %in% kg$count); cz <- which(MZ_GROUPS %in% kg$zero)
  Xc <- X[, cx, drop = FALSE]; Zc <- X[, cz, drop = FALSE]; lik <- mz2_guard(mz2_lik(Xc, Zc, y), Xc, Zc)
  starts <- list(S1 = if (isTRUE(full$converged) && all(is.finite(full$theta)) && max(abs(full$theta)) < 50) sub_theta(full$theta, cx, cz, p, p) else NULL,
                 S2 = if (isTRUE(ridge$converged) && all(is.finite(ridge$theta))) sub_theta(ridge$theta, cx, cz, p, p) else NULL,
                 S3 = mz_null_start(y, length(cx), length(cz))[-(length(cx) + 2)])
  res <- lapply(starts, function(st) { if (is.null(st)) return(list(used = FALSE, converged = FALSE, ll = NA_real_))
    f <- tryCatch(mz2_fit_fixed(Xc, Zc, y, lik, phi, start = st), error = function(e) NULL)
    if (is.null(f)) return(list(used = TRUE, converged = FALSE, ll = NA_real_))
    ll <- if (isTRUE(f$converged)) tryCatch(mz2_loglik(f$par, Xc, Zc, y), error = function(e) NA_real_) else NA_real_
    list(used = TRUE, converged = isTRUE(f$converged) && is.finite(ll), ll = ll) })
  ll <- vapply(res, function(z) if (z$converged) z$ll else -Inf, 0); best <- which.max(ll)
  out <- data.frame(key = key, k = 8 * (length(kg$count) + length(kg$zero)), stringsAsFactors = FALSE)
  for (s in names(res)) { out[[paste0("used_", s)]] <- res[[s]]$used; out[[paste0("conv_", s)]] <- res[[s]]$converged; out[[paste0("ll_", s)]] <- res[[s]]$ll }
  out$refit <- is.finite(ll[best]); out$start <- if (out$refit) names(res)[best] else NA_character_
  out$ll <- if (out$refit) ll[[best]] else NA_real_; out$bic <- -2 * out$ll + log(length(y)) * out$k
  out
}
task <- function(tk) {
  HYB$M <- if (evaluator == "hybrid") MSAVED else NULL                     # child process only
  t0 <- proc.time()[["elapsed"]]
  V <- setNames(lapply(JOBS, function(j) readRDS(file.path(PATHS, sprintf("s%d_r%04d_%s.rds", tk$s, tk$path_r, j)))), JOBS)
  base <- list(s = tk$s, r = tk$r, path_r = tk$path_r, evaluator = evaluator, region_hash = HASH,
               paths = lapply(V, function(v) list(ok = isTRUE(v$ok), why = v$why, key = v$key, index = v$index, phi = v$phi, eligible = eligible(v),
                                                  path = v$path[c("key", "k", "bic", "converged", "finite")])))
  if (!isTRUE(V$grBAR_free$ok) || !is.finite(V$grBAR_free$phi)) return(c(base, list(ok = FALSE, why = "group BAR did not finish", secs = proc.time()[["elapsed"]] - t0)))
  d <- genM(tk$s, tk$r, "half"); X <- d$X; y <- d$y; p <- ncol(X)
  keys <- sort(unique(unlist(lapply(V, eligible))))
  phis <- c(primary = V$grBAR_free$phi, oracle = log(MZ_SETTINGS$nu[tk$s]))
  lik_full <- mz2_guard(mz2_lik(X, X, y), X, X)
  S <- do.call(rbind, lapply(names(phis), function(nm) { phi <- phis[[nm]]
    full <- tryCatch(mz2_fit_fixed(X, X, y, lik_full, phi), error = function(e) list(converged = FALSE))
    ridge <- tryCatch(mz2_fit_fixed(X, X, y, lik_full, phi, xi = 10), error = function(e) list(converged = FALSE))
    z <- do.call(rbind, lapply(keys, function(kk) one_support(kk, X, y, phi, full, ridge, p)))
    cbind(data.frame(nu_kind = nm, phi_c = phi, full_converged = isTRUE(full$converged), ridge_converged = isTRUE(ridge$converged), stringsAsFactors = FALSE), z) }))
  c(base, list(ok = TRUE, why = NA_character_, n = length(y), true_nu = MZ_SETTINGS$nu[tk$s], supports = S, secs = proc.time()[["elapsed"]] - t0))
}

tasks <- if (is.na(test)) rbind(data.frame(s = rep(c(3, 4, 7, 8), each = 100), r = rep(1:100, 4)), data.frame(s = 9, r = 1:50)) else
  data.frame(s = c(3, 9), r = c(101, 51))
tasks$path_r <- if (is.na(test)) tasks$r else 1
fname <- function(tk) file.path(OUT, sprintf("s%d_r%04d.rds", tk$s, tk$r))
todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), function(i) fname(tasks[i, ]), "")))
LOG <- function(...) { cat(format(Sys.time()), ..., "\n"); flush(stdout()) }
LOG("Stage S1 refits:", nrow(tasks), "data sets,", length(todo), "to run,", workers, "workers, evaluator", evaluator, "; region table", HASH)
running <- list(); queue <- todo; last_load <- 0
while (length(queue) || length(running)) {
  while (length(queue) && length(running) < workers) { k <- queue[1]; queue <- queue[-1]
    running[[as.character(k)]] <- list(job = mcparallel(task(tasks[k, ]), silent = TRUE), start = proc.time()[["elapsed"]]) }
  Sys.sleep(2)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); tk <- tasks[k, ]; out <- mccollect(z$job, wait = FALSE)
    if (!is.null(out)) { v <- out[[1]]
      if (!is.list(v)) v <- list(s = tk$s, r = tk$r, path_r = tk$path_r, evaluator = evaluator, region_hash = HASH, ok = FALSE, why = paste("error:", as.character(v)),
                                 secs = proc.time()[["elapsed"]] - z$start)
      saveRDS(v, fname(tk)); running[[key]] <- NULL
      LOG(sprintf("s%d r%d", tk$s, tk$r), if (isTRUE(v$ok)) "ok" else v$why, sprintf("(%.0f s)", v$secs)) }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      saveRDS(list(s = tk$s, r = tk$r, path_r = tk$path_r, evaluator = evaluator, region_hash = HASH, ok = FALSE, why = "time limit", secs = LIMIT), fname(tk))
      running[[key]] <- NULL; LOG(sprintf("s%d r%d", tk$s, tk$r), "time limit") } }
  if (proc.time()[["elapsed"]] - last_load > 600) { LOG("load average", readLines("/proc/loadavg")); last_load <- proc.time()[["elapsed"]] }
}
LOG("finished")
