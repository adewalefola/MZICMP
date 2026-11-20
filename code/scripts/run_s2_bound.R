# Stage S2 (notes/CSDA_PHASE1_SPEC.md): for every Stage G3 data set where grBAR_free ended with phi-hat at a bound
# (results/raw/mzicmp2_g3fresh; seed base 2028100000, slopes halved), the unpenalized profile log-likelihood in phi on
# the grid -6 to 3 (step 0.25) of the empty support, the true support (count groups 1, 2; zero groups 6, 7) and the
# chosen support when it is neither, with H'. Each grid fit is warm-started from the nearest converged grid point and,
# if that fails, from the default start (as profile_tau in code/scripts/check_p3_boundary.R). One task per data set,
# each in its own process; the parent stops a task after 1 hour (tools::pskill).
# Usage, from the repository root: Rscript code/scripts/run_s2_bound.R [workers=12] [test=<dir>]
#   test=<dir>: the code test (s1 r1, not at a bound), written to <dir>.
# Output: results/raw/csda_s2_bound/s<s>_r<r>.rds; log results/raw/csda_s2_bound.log
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(MASS); library(parallel) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R", "mzicmp2.R", "dgp_mzicmp2.R",
            "mzicmp2_methods.R", "mzicmp2_hybrid.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); workers <- 12; test <- NA_character_
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "workers") workers <- as.integer(kv[2]); if (kv[1] == "test") test <- kv[2] }
HASH <- hyb_load("results/csda_p2_regions.csv"); stopifnot(HASH == "ec4c52a7ae451675"); MSAVED <- HYB$M; HYB$M <- NULL
genB <- mz2_generate
environment(genB) <- list2env(list(mz2_seed_x = function(s, r, strength) 2028100000 + 10000 * s + r,
                                   mz2_seed_y = function(s, r, strength) 2028100000 + 10000 * s + r + 5000), parent = globalenv())
G3 <- "results/raw/mzicmp2_g3fresh"; OUT <- if (is.na(test)) "results/raw/csda_s2_bound" else test; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LIMIT <- 3600; PHIS <- c(seq(0, -6, by = -0.25), seq(0.25, 3, by = 0.25))

profile_phi <- function(Xc, Zc, y, phis) {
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
  g <- readRDS(file.path(G3, sprintf("s%d_r%04d_grBAR_free.rds", tk$s, tk$r)))
  d <- genB(tk$s, tk$r, "half"); X <- d$X; y <- d$y; n <- length(y)
  kc <- key_groups(g$key, 5); empty <- list(count = integer(0), zero = integer(0)); tru <- list(count = c(1, 2), zero = c(1, 2))
  same <- function(a, b) identical(sort(as.integer(a$count)), sort(as.integer(b$count))) && identical(sort(as.integer(a$zero)), sort(as.integer(b$zero)))
  models <- list(empty = empty, true = tru); if (!same(kc, empty) && !same(kc, tru)) models$chosen <- kc
  prof <- do.call(rbind, lapply(names(models), function(m) { Xc <- X[, MZ_GROUPS %in% models[[m]]$count, drop = FALSE]; Zc <- X[, MZ_GROUPS %in% models[[m]]$zero, drop = FALSE]
    pr <- profile_phi(Xc, Zc, y, PHIS); k <- ncol(Xc) + ncol(Zc)
    cbind(data.frame(model = m, k = k, stringsAsFactors = FALSE), pr, bic = -2 * pr$ll + log(n) * k) }))
  list(s = tk$s, r = tk$r, ok = TRUE, why = NA_character_, region_hash = HASH, n = n, zeros = mean(y == 0), true_nu = MZ_SETTINGS$nu[tk$s],
       g3 = list(phi = g$phi, key = g$key, index = g$index, grid_used = g$grid_used, bic = g$path$bic[g$index], k = g$path$k[g$index]),
       chosen_is = if (same(kc, empty)) "empty" else if (same(kc, tru)) "true" else "other", profile = prof, secs = proc.time()[["elapsed"]] - t0)
}

if (is.na(test)) {
  f <- list.files(G3, "^s\\d+_r\\d+_grBAR_free\\.rds$")
  info <- do.call(rbind, lapply(f, function(x) { v <- readRDS(file.path(G3, x)); data.frame(s = v$s, r = v$r, ok = isTRUE(v$ok), phi = if (is.null(v$phi)) NA_real_ else v$phi) }))
  tasks <- info[info$ok & is.finite(info$phi) & (info$phi <= -6 + 1e-6 | info$phi >= 3 - 1e-6), c("s", "r")]
} else tasks <- data.frame(s = 1, r = 1)
tasks <- tasks[order(tasks$s, tasks$r), ]; rownames(tasks) <- NULL
fname <- function(tk) file.path(OUT, sprintf("s%d_r%04d.rds", tk$s, tk$r))
todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), function(i) fname(tasks[i, ]), "")))
LOG <- function(...) { cat(format(Sys.time()), ..., "\n"); flush(stdout()) }
LOG("Stage S2 profiles:", nrow(tasks), "data sets,", length(todo), "to run,", workers, "workers; region table", HASH)
running <- list(); queue <- todo
while (length(queue) || length(running)) {
  while (length(queue) && length(running) < workers) { k <- queue[1]; queue <- queue[-1]
    running[[as.character(k)]] <- list(job = mcparallel(task(tasks[k, ]), silent = TRUE), start = proc.time()[["elapsed"]]) }
  Sys.sleep(2)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); tk <- tasks[k, ]; out <- mccollect(z$job, wait = FALSE)
    if (!is.null(out)) { v <- out[[1]]
      if (!is.list(v)) v <- list(s = tk$s, r = tk$r, ok = FALSE, why = paste("error:", as.character(v)), region_hash = HASH, secs = proc.time()[["elapsed"]] - z$start)
      saveRDS(v, fname(tk)); running[[key]] <- NULL
      LOG(sprintf("s%d r%d", tk$s, tk$r), if (isTRUE(v$ok)) "ok" else v$why, sprintf("(%.0f s)", v$secs)) }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      saveRDS(list(s = tk$s, r = tk$r, ok = FALSE, why = "time limit", region_hash = HASH, secs = LIMIT), fname(tk))
      running[[key]] <- NULL; LOG(sprintf("s%d r%d", tk$s, tk$r), "time limit") } }
}
LOG("finished")
