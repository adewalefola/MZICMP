# Part V of notes/MZICMP2_SPEC.md: validation of nu from a reduced model. All ten settings, both strengths,
# r = 601..610 (200 data sets). Per data set: V1 (profile of the true-groups model, O and CR), V2 (group-lasso first
# pass at phi = 0, then the profile of its selected model), V3 (gLasso, gALasso_R, grBAR_R at phi = log nu and at
# V2's phi_hat by O and by CR). Each part is saved as soon as it ends, in results/raw/mzicmp2_validate/<data set>/;
# a data set runs in its own process and is stopped after 3 hours (unfinished parts: "time limit"). Finished data
# sets (done.rds) are skipped, finished parts of an unfinished data set are reused: re-run to resume.
# Usage, from the repository root: Rscript code/scripts/run_mzicmp2_validate.R [workers=30] [r=601:610] [outdir=...]
#   (r and outdir only for the dry test of the summary on data sets not used by Part V)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(parallel); library(MASS) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R",
            "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_methods.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); workers <- 30; RR <- 601:610; outdir <- "results/raw/mzicmp2_validate"; S_SET <- 1:10
for (a in args) { kv <- strsplit(a, "=")[[1]]
  if (kv[1] == "workers") workers <- as.integer(kv[2])
  if (kv[1] == "r") RR <- eval(parse(text = kv[2]))
  if (kv[1] == "s") S_SET <- eval(parse(text = kv[2]))
  if (kv[1] == "outdir") outdir <- kv[2] }
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
LIMIT <- 3 * 3600
tasks <- expand.grid(r = RR, strength = c("original", "half"), s = S_SET, stringsAsFactors = FALSE)
tasks <- tasks[order(-(MZ_SETTINGS$n[tasks$s]), tasks$s, tasks$strength, tasks$r), ]     # n = 1000 first
GROUPS <- MZ_GROUPS; K <- 5; ACTIVE <- c(1, 2)
V3_METHODS <- c("gLasso", "gALasso_R", "grBAR_R")

sel_measures <- function(sel) {
  tru <- seq_len(K) %in% ACTIVE; pr <- seq_len(K) %in% sel
  TP <- sum(pr & tru); FP <- sum(pr & !tru); TN <- sum(!pr & !tru); FN <- sum(!pr & tru)
  den <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  c(sens = TP / (TP + FN), spec = TN / (TN + FP), mcc = if (den > 0) (TP * TN - FP * FN) / den else 0)
}
evaluate <- function(key) {
  kg <- key_groups(key, K); mc <- sel_measures(kg$count); mz <- sel_measures(kg$zero)
  c(count_sens = mc[["sens"]], count_spec = mc[["spec"]], count_mcc = mc[["mcc"]], zero_sens = mz[["sens"]],
    zero_spec = mz[["spec"]], zero_mcc = mz[["mcc"]], mcc = (mc[["mcc"]] + mz[["mcc"]]) / 2)
}
FAILED <- c(count_sens = 0, count_spec = 1, count_mcc = 0, zero_sens = 0, zero_spec = 1, zero_mcc = 0, mcc = 0)
path_summary <- function(P) list(
  lambda = vapply(P, `[[`, 0, "lambda"), converged = vapply(P, function(z) isTRUE(z$converged), TRUE),
  finite = vapply(P, function(z) isTRUE(z$finite), TRUE), bic = vapply(P, function(z) as.numeric(z$bic), 0),
  k = vapply(P, function(z) as.numeric(z$k), 0), secs = vapply(P, function(z) if (is.null(z$secs)) NA_real_ else z$secs, 0))
prof_summary <- function(P) lapply(P[c("O", "CR")], function(z) z[setdiff(names(z), "par")])
reduced_profile <- function(X, y, sel) {
  Xc <- X[, GROUPS %in% sel$count, drop = FALSE]; Zc <- X[, GROUPS %in% sel$zero, drop = FALSE]
  P <- mz2_reduced_profile(Xc, Zc, y); c(prof_summary(P), list(fits = P$fits, failed = P$failed, p = P$p, q = P$q))
}

# One method at fixed phi (B.3 with R the ridge fit at that phi).
run_method <- function(m, phi, lik, X, y, grp_r, LAMS, n, ridge) {
  t0 <- proc.time()[["elapsed"]]; p <- ncol(X); likr <- mz2_fix_phi(lik, phi, p)
  fail <- function(why) list(ok = FALSE, why = why, measures = FAILED, secs = proc.time()[["elapsed"]] - t0)
  if (m != "gLasso" && !isTRUE(ridge$converged)) return(fail("ridge fit at fixed phi not converged"))
  th_s <- ridge$theta
  if (m == "grBAR_R") P <- mz2_bar_path(likr, grp_r, th_s, LAMS, n) else {
    w <- if (m == "gLasso") rep(sqrt(8), max(grp_r)) else {
      nr <- vapply(seq_len(max(grp_r)), function(g) sqrt(sum(th_s[grp_r == g]^2)), 0)
      if (any(!is.finite(nr)) || any(nr <= 0)) return(fail("start group norm not finite and positive")); sqrt(8) / nr }
    nf <- mz2_null_fixed(lik, y, p, phi); if (!isTRUE(nf$converged)) return(fail("null fit at fixed phi not converged"))
    P <- mz2_glasso_path(likr, grp_r, nf$par[-(p + 2)], w, n)
  }
  i <- mz2_choose(P); ps <- path_summary(P)
  if (is.na(i)) { r <- fail("no converged fit on the grid"); r$path <- ps; return(r) }
  full <- mz2_full(P[[i]]$par, phi, p); key <- support_key(full[1 + seq_len(p)], full[p + 3 + seq_len(p)], GROUPS)
  list(ok = TRUE, why = NA, index = i, edge = i %in% c(1, length(P)), key = key, k = P[[i]]$k, measures = evaluate(key),
       path = ps, secs = proc.time()[["elapsed"]] - t0)
}

run_parts <- function(s, r, strength, dir) {
  d <- mz2_generate(s, r, strength); X <- d$X; y <- d$y; p <- ncol(X); n <- d$n
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp_r <- grbar_layout(GROUPS)[-(p + 2)]; LAMS <- 10^seq(-2, log10(10 * n), length.out = 50)   # B-4
  part <- function(name, expr) { f <- file.path(dir, paste0(name, ".rds")); if (file.exists(f)) return(readRDS(f))
    t0 <- proc.time()[["elapsed"]]; v <- tryCatch(expr, error = function(e) list(ok = FALSE, why = paste("error:", conditionMessage(e))))
    v$secs_part <- proc.time()[["elapsed"]] - t0; saveRDS(v, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); v }
  part("V1", reduced_profile(X, y, list(count = ACTIVE, zero = ACTIVE)))
  v2 <- part("V2", {
    nf <- mz2_null_fixed(lik, y, p, 0)
    if (!isTRUE(nf$converged)) list(ok = FALSE, why = "null fit at phi = 0 not converged") else {
      likr0 <- mz2_fix_phi(lik, 0, p); P <- mz2_glasso_path(likr0, grp_r, nf$par[-(p + 2)], rep(sqrt(8), max(grp_r)), n)
      i <- mz2_choose(P)
      if (is.na(i)) list(ok = FALSE, why = "no converged fit on the grid", path = path_summary(P)) else {
        full <- mz2_full(P[[i]]$par, 0, p); key <- support_key(full[1 + seq_len(p)], full[p + 3 + seq_len(p)], GROUPS)
        sel <- key_groups(key, K)
        c(list(ok = TRUE, why = NA, index = i, key = key, sel = sel, measures = evaluate(key), path = path_summary(P)),
          list(profile = reduced_profile(X, y, sel)))
      }
    }
  })
  phis <- list(true = log(d$nu))
  for (v in c("O", "CR")) phis[[v]] <- if (isTRUE(v2$ok) && isTRUE(v2$profile[[v]]$ok)) v2$profile[[v]]$phi else NA
  for (at in c("true", "O", "CR")) part(paste0("V3_", at), {
    phi <- phis[[at]]
    if (!is.finite(phi)) list(ok = FALSE, why = "V2 profile not available", phi = NA) else {
      ridge <- tryCatch(mz2_fit_fixed(X, X, y, lik, phi, xi = 10), error = function(e) list(converged = FALSE))
      list(ok = TRUE, phi = phi, ridge = list(converged = isTRUE(ridge$converged), iter = ridge$iter, limited = ridge$limited),
           methods = setNames(lapply(V3_METHODS, function(m) tryCatch(run_method(m, phi, lik, X, y, grp_r, LAMS, n, ridge),
             error = function(e) list(ok = FALSE, why = paste("error:", conditionMessage(e)), measures = FAILED))), V3_METHODS))
    }
  })
  invisible(TRUE)
}

info <- function(s, r, strength) { d <- mz2_generate(s, r, strength)
  d[c("s", "r", "n", "strength", "nu", "rho", "gamma0", "seed_x", "seed_y", "zero_share", "max_count", "mean_pi", "mu_max")] }
PARTS <- c("V1", "V2", "V3_true", "V3_O", "V3_CR")
todo <- which(!file.exists(file.path(outdir, sprintf("s%d_r%04d_%s", tasks$s, tasks$r, tasks$strength), "done.rds")))
cat(format(Sys.time()), "Part V:", nrow(tasks), "data sets,", length(todo), "to run,", workers, "workers ->", outdir, "\n")
running <- list(); queue <- todo
finish <- function(k, status) {
  tk <- tasks[k, ]; dir <- file.path(outdir, sprintf("s%d_r%04d_%s", tk$s, tk$r, tk$strength))
  have <- file.exists(file.path(dir, paste0(PARTS, ".rds")))
  saveRDS(c(info(tk$s, tk$r, tk$strength), list(status = status, parts_done = PARTS[have], parts_missing = PARTS[!have],
                                                  secs = proc.time()[["elapsed"]] - running[[as.character(k)]]$start)), file.path(dir, "done.rds"))
  cat(format(Sys.time()), sprintf("s%d r%d %s: %s (%.0f s)%s\n", tk$s, tk$r, tk$strength, status,
      proc.time()[["elapsed"]] - running[[as.character(k)]]$start, if (any(!have)) paste(" missing:", paste(PARTS[!have], collapse = " ")) else ""))
  running[[as.character(k)]] <<- NULL
}
while (length(queue) || length(running)) {
  while (length(queue) && length(running) < workers) {
    k <- queue[1]; queue <- queue[-1]; tk <- tasks[k, ]
    dir <- file.path(outdir, sprintf("s%d_r%04d_%s", tk$s, tk$r, tk$strength)); dir.create(dir, showWarnings = FALSE)
    running[[as.character(k)]] <- list(job = mcparallel(run_parts(tk$s, tk$r, tk$strength, dir), silent = TRUE), start = proc.time()[["elapsed"]])
  }
  Sys.sleep(5)
  for (key in names(running)) {
    z <- running[[key]]; r <- mccollect(z$job, wait = FALSE)
    if (!is.null(r)) finish(as.integer(key), if (inherits(r[[1]], "try-error")) paste("error:", as.character(r[[1]])) else "done")
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE); finish(as.integer(key), "time limit") }
  }
}
cat(format(Sys.time()), "finished\n")
