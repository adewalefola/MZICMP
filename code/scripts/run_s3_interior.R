# Stage S3 (notes/CSDA_PHASE1_SPEC.md): for every Stage G3 data set flagged with phi-hat at a bound (seed base
# 2028100000, slopes halved; the 12 of Stage S2), group BAR (grBAR_R) over its 50 lambda values at a fixed phi, from the
# ridge start at that phi (mzl_ridge_fixed), with H', as grBAR_true of Stage G3 (code/scripts/run_p4_fits.R, job_fun);
# then the chosen support's unpenalized profile in phi on the grid -6 to 3 (step 0.25), as in code/scripts/run_s2_bound.R.
# Fixed phi: 0 (primary), -2, -1, 1. One task per data set and phi, each in its own process; the parent stops a task
# after 1 hour (tools::pskill).
# Usage, from the repository root: Rscript code/scripts/run_s3_interior.R [workers=24] [test=<dir>]
#   test=<dir>: the code test (the first flagged data set, phi = 0), written to <dir>.
# Output: results/raw/csda_s3_interior/s<s>_r<r>_phi<phi>.rds; log results/raw/csda_s3_interior.log
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(parallel); library(MASS) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R",
            "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R",
            "mzicmp2_hybrid.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); workers <- 24; test <- NA_character_
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "workers") workers <- as.integer(kv[2]); if (kv[1] == "test") test <- kv[2] }
HASH <- hyb_load("results/csda_p2_regions.csv"); stopifnot(HASH == "ec4c52a7ae451675"); MSAVED <- HYB$M; HYB$M <- NULL
genB <- mz2_generate
environment(genB) <- list2env(list(mz2_seed_x = function(s, r, strength) 2028100000 + 10000 * s + r,
                                   mz2_seed_y = function(s, r, strength) 2028100000 + 10000 * s + r + 5000), parent = globalenv())
defs <- function(file, names) { env <- new.env(parent = globalenv())
  for (e in parse(file)) { t <- paste(deparse(e), collapse = " "); nm <- sub("^`?([A-Za-z_.0-9]+)`? <- .*$", "\\1", t)
    if (grepl("^[A-Za-z_.0-9]+ <- ", t) && nm %in% names) eval(e, envir = env) }
  stopifnot(all(names %in% ls(env))); env }
envV <- defs("code/scripts/run_mzicmp2_validate.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_method"))
envV$GROUPS <- MZ_GROUPS; envV$K <- 5; envV$ACTIVE <- c(1, 2)
G3 <- "results/raw/mzicmp2_g3fresh"; OUT <- if (is.na(test)) "results/raw/csda_s3_interior" else test; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LIMIT <- 3600; PHIS <- c(seq(0, -6, by = -0.25), seq(0.25, 3, by = 0.25)); FIXED <- c(0, -2, -1, 1)

profile_phi <- function(Xc, Zc, y, phis) {                    # as in code/scripts/run_s2_bound.R
  p <- ncol(Xc); q <- ncol(Zc); lik <- mz2_guard(mz2_lik(Xc, Zc, y), Xc, Zc); th_null <- mz_null_start(y, p, q)[-(p + 2)]; done <- list()
  out <- data.frame(phi = phis, ll = NA_real_, converged = FALSE)
  for (i in seq_along(phis)) { okp <- which(vapply(done, is.list, TRUE))
    th0 <- if (length(okp)) done[[okp[which.min(abs(phis[okp] - phis[i]))]]]$theta else th_null
    f <- tryCatch(mz2_fit_fixed(Xc, Zc, y, lik, phis[i], start = th0), error = function(e) NULL)
    if ((is.null(f) || !f$converged) && !identical(th0, th_null)) f <- tryCatch(mz2_fit_fixed(Xc, Zc, y, lik, phis[i]), error = function(e) NULL)
    if (!is.null(f) && f$converged) { out$ll[i] <- mz2_loglik(f$par, Xc, Zc, y); out$converged[i] <- TRUE; done[[i]] <- f } else done[[i]] <- NA }
  out[order(out$phi), ]
}
task <- function(tk) {
  HYB$M <- MSAVED                                                            # child process only
  t0 <- proc.time()[["elapsed"]]
  d <- genB(tk$s, tk$r, "half"); X <- d$X; y <- d$y; p <- ncol(X); n <- d$n
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp_r <- grbar_layout(MZ_GROUPS)[-(p + 2)]; LAMS <- 10^seq(-2, log10(10 * n), length.out = 50)
  ridge <- tryCatch(mzl_ridge_fixed(X, X, y, lik, tk$phi, xi = 10), error = function(e) list(converged = FALSE))
  v <- envV$run_method("grBAR_R", tk$phi, lik, X, y, grp_r, LAMS, n, ridge)
  base <- list(s = tk$s, r = tk$r, phi_fixed = tk$phi, region_hash = HASH, n = n, ok = isTRUE(v$ok), why = v$why, index = v$index, key = v$key,
               path = v$path, ridge_fallback = if (!is.null(MZL$info$used)) MZL$info$used else NA)
  if (!isTRUE(v$ok)) return(c(base, list(secs = proc.time()[["elapsed"]] - t0)))
  kc <- key_groups(v$key, 5); Xc <- X[, MZ_GROUPS %in% kc$count, drop = FALSE]; Zc <- X[, MZ_GROUPS %in% kc$zero, drop = FALSE]
  pr <- profile_phi(Xc, Zc, y, PHIS); k <- ncol(Xc) + ncol(Zc)
  c(base, list(k = k, profile = cbind(pr, bic = -2 * pr$ll + log(n) * k), secs = proc.time()[["elapsed"]] - t0))
}

f <- list.files(G3, "^s\\d+_r\\d+_grBAR_free\\.rds$")
info <- do.call(rbind, lapply(f, function(x) { v <- readRDS(file.path(G3, x)); data.frame(s = v$s, r = v$r, ok = isTRUE(v$ok), phi = if (is.null(v$phi)) NA_real_ else v$phi) }))
flag <- info[info$ok & is.finite(info$phi) & (info$phi <= -6 + 1e-6 | info$phi >= 3 - 1e-6), c("s", "r")]
flag <- flag[order(flag$s, flag$r), ]; stopifnot(nrow(flag) == 12)
tasks <- if (is.na(test)) do.call(rbind, lapply(FIXED, function(ph) cbind(flag, phi = ph))) else cbind(flag[1, ], phi = 0)
rownames(tasks) <- NULL
fname <- function(tk) file.path(OUT, sprintf("s%d_r%04d_phi%+.0f.rds", tk$s, tk$r, tk$phi))
todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), function(i) fname(tasks[i, ]), "")))
LOG <- function(...) { cat(format(Sys.time()), ..., "\n"); flush(stdout()) }
LOG("Stage S3 reruns at a fixed interior phi:", nrow(tasks), "runs,", length(todo), "to run,", workers, "workers; region table", HASH)
running <- list(); queue <- todo
while (length(queue) || length(running)) {
  while (length(queue) && length(running) < workers) { k <- queue[1]; queue <- queue[-1]
    running[[as.character(k)]] <- list(job = mcparallel(task(tasks[k, ]), silent = TRUE), start = proc.time()[["elapsed"]]) }
  Sys.sleep(2)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); tk <- tasks[k, ]; out <- mccollect(z$job, wait = FALSE)
    if (!is.null(out)) { v <- out[[1]]
      if (!is.list(v)) v <- list(s = tk$s, r = tk$r, phi_fixed = tk$phi, ok = FALSE, why = paste("error:", as.character(v)), region_hash = HASH, secs = proc.time()[["elapsed"]] - z$start)
      saveRDS(v, fname(tk)); running[[key]] <- NULL
      LOG(sprintf("s%d r%d phi %+.0f", tk$s, tk$r, tk$phi), if (isTRUE(v$ok)) paste("ok, groups {", v$key, "}") else v$why, sprintf("(%.0f s)", v$secs)) }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      saveRDS(list(s = tk$s, r = tk$r, phi_fixed = tk$phi, ok = FALSE, why = "time limit", region_hash = HASH, secs = LIMIT), fname(tk))
      running[[key]] <- NULL; LOG(sprintf("s%d r%d phi %+.0f", tk$s, tk$r, tk$phi), "time limit") } }
}
LOG("finished")
