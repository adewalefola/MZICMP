# Part W of notes/MZICMP2_SPEC.md: nu estimated inside the penalized fit, on the 200 Part V data sets (r = 601..610,
# both strengths, all ten settings). Each (data set, method) runs in its own process, stopped after 2 hours (saved as
# "time limit"). Finished jobs are skipped: re-run to resume.
# Usage, from the repository root: Rscript code/scripts/run_mzicmp2_free.R [workers=30] [r=601:610] [s=1:10] [outdir=...] [keep=1]
#   (keep=1 also saves every fit of the path, for the checks W1-W3 on development data sets)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(parallel); library(MASS) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R",
            "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); workers <- 30; RR <- 601:610; S_SET <- 1:10; outdir <- "results/raw/mzicmp2_free"; keep <- FALSE
for (a in args) { kv <- strsplit(a, "=")[[1]]
  if (kv[1] == "workers") workers <- as.integer(kv[2]); if (kv[1] == "r") RR <- eval(parse(text = kv[2]))
  if (kv[1] == "s") S_SET <- eval(parse(text = kv[2])); if (kv[1] == "outdir") outdir <- kv[2]; if (kv[1] == "keep") keep <- kv[2] == "1" }
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
LIMIT <- 2 * 3600; GROUPS <- MZ_GROUPS; K <- 5; ACTIVE <- c(1, 2); METHODS <- c("grBAR_R", "gALasso_R", "gLasso")
tasks <- expand.grid(method = METHODS, r = RR, strength = c("original", "half"), s = S_SET, stringsAsFactors = FALSE)
tasks <- tasks[order(-(MZ_SETTINGS$n[tasks$s]), tasks$s, tasks$strength, tasks$r, match(tasks$method, METHODS)), ]
file_of <- function(k) file.path(outdir, sprintf("s%d_r%04d_%s_%s.rds", tasks$s[k], tasks$r[k], tasks$strength[k], tasks$method[k]))

sel_measures <- function(sel) { tru <- seq_len(K) %in% ACTIVE; pr <- seq_len(K) %in% sel
  TP <- sum(pr & tru); FP <- sum(pr & !tru); TN <- sum(!pr & !tru); FN <- sum(!pr & tru); den <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  c(sens = TP / (TP + FN), spec = TN / (TN + FP), mcc = if (den > 0) (TP * TN - FP * FN) / den else 0) }
evaluate <- function(key) { kg <- key_groups(key, K); mc <- sel_measures(kg$count); mz <- sel_measures(kg$zero)
  c(count_sens = mc[["sens"]], count_spec = mc[["spec"]], count_mcc = mc[["mcc"]], zero_sens = mz[["sens"]],
    zero_spec = mz[["spec"]], zero_mcc = mz[["mcc"]], mcc = (mc[["mcc"]] + mz[["mcc"]]) / 2) }
FAILED <- c(count_sens = 0, count_spec = 1, count_mcc = 0, zero_sens = 0, zero_spec = 1, zero_mcc = 0, mcc = 0)
path_summary <- function(P) list(lambda = vapply(P, `[[`, 0, "lambda"), converged = vapply(P, function(z) isTRUE(z$converged), TRUE),
  finite = vapply(P, function(z) isTRUE(z$finite), TRUE), bic = vapply(P, function(z) as.numeric(z$bic), 0), k = vapply(P, function(z) as.numeric(z$k), 0),
  phi = vapply(P, function(z) as.numeric(z$phi), 0), secs = vapply(P, function(z) if (is.null(z$secs)) NA_real_ else z$secs, 0))

run_job <- function(s, r, strength, method) {
  t0 <- proc.time()[["elapsed"]]; d <- mz2_generate(s, r, strength); X <- d$X; y <- d$y; p <- ncol(X); n <- d$n
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp <- grbar_layout(GROUPS); LAMS <- 10^seq(-2, log10(10 * n), length.out = 50)
  info <- list(s = s, r = r, n = n, strength = strength, method = method, nu = d$nu)
  fail <- function(why, extra = list()) c(info, list(ok = FALSE, why = why, phi = NA_real_, bound = NA, measures = FAILED, secs = proc.time()[["elapsed"]] - t0), extra)
  R <- NULL
  if (method != "gLasso") { R <- mzw_ridge(X, X, y, lik, 10); if (!isTRUE(R$converged)) return(fail(R$why)) }
  if (method == "grBAR_R") P <- mzw_bar_path(lik, grp, R$par, LAMS, n, p) else {
    w <- if (method == "gLasso") rep(sqrt(8), max(grp)) else {
      nr <- vapply(seq_len(max(grp)), function(g) sqrt(sum(R$par[grp == g]^2)), 0)
      if (any(!is.finite(nr)) || any(nr <= 0)) return(fail("start group norm not finite and positive")); sqrt(8) / nr }
    nf <- mz2_null_fixed(lik, y, p, 0); if (!isTRUE(nf$converged)) return(fail("null fit at phi = 0 not converged"))
    P <- mzw_glasso_path(lik, grp, nf$par, w, n, p) }
  i <- mz2_choose(P); ps <- path_summary(P); extra <- list(path = ps, start = if (is.null(R)) NULL else R[c("phi", "projected")])
  if (keep) extra$fits <- P
  if (is.na(i)) return(fail("no converged fit on the grid", extra))
  par <- P[[i]]$par; key <- support_key(par[1 + seq_len(p)], par[p + 3 + seq_len(p)], GROUPS); phi <- par[p + 2]
  c(info, list(ok = TRUE, why = NA, phi = phi, bound = min(abs(phi - c(-6, 3))) < 1e-3, index = i, edge = i %in% c(1, length(P)),
               key = key, k = P[[i]]$k, measures = evaluate(key), secs = proc.time()[["elapsed"]] - t0), extra)
}

todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), file_of, "")))
cat(format(Sys.time()), "Part W:", nrow(tasks), "jobs,", length(todo), "to run,", workers, "workers ->", outdir, "\n")
running <- list(); queue <- todo
save_res <- function(k, v) { f <- file_of(k); saveRDS(v, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f) }
while (length(queue) || length(running)) {
  while (length(queue) && length(running) < workers) { k <- queue[1]; queue <- queue[-1]; tk <- tasks[k, ]
    running[[as.character(k)]] <- list(job = mcparallel(run_job(tk$s, tk$r, tk$strength, tk$method), silent = TRUE), start = proc.time()[["elapsed"]]) }
  Sys.sleep(5)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); tk <- tasks[k, ]; res <- mccollect(z$job, wait = FALSE)
    if (!is.null(res)) { v <- res[[1]]
      if (inherits(v, "try-error")) v <- list(s = tk$s, r = tk$r, strength = tk$strength, method = tk$method, ok = FALSE, why = paste("error:", as.character(v)), phi = NA_real_, bound = NA)
      v$status <- "done"; save_res(k, v); running[[key]] <- NULL
      cat(format(Sys.time()), sprintf("s%d r%d %s %s: %s phi %s (%.0f s)\n", tk$s, tk$r, tk$strength, tk$method, if (isTRUE(v$ok)) "ok" else v$why,
          if (is.null(v$phi) || is.na(v$phi)) "NA" else sprintf("%.3f", v$phi), proc.time()[["elapsed"]] - z$start)) }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      save_res(k, list(s = tk$s, r = tk$r, n = MZ_SETTINGS$n[tk$s], strength = tk$strength, method = tk$method, ok = FALSE, why = "time limit",
                       phi = NA_real_, bound = NA, status = "time limit", secs = LIMIT))
      running[[key]] <- NULL; cat(format(Sys.time()), sprintf("s%d r%d %s %s: time limit\n", tk$s, tk$r, tk$strength, tk$method)) } }
}
cat(format(Sys.time()), "finished\n")
