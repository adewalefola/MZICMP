# Stage P2 original-slope rerun (notes/CSDA_PHASE1_SPEC.md, Amendment P2-3): on the 49 Part V data sets at n = 200
# with the original slopes that stopped at the 3-hour limit, gLasso, gALasso_R and grBAR_R at the true phi = log nu,
# as V3 at log nu in Part V, with the code as it now stands (ridge start mzl_ridge_fixed, Part L) and the hybrid
# evaluation (frozen region table). Each fit runs in its own process and is stopped after 3 hours.
# Usage, from the repository root: Rscript code/scripts/run_p2_original.R [workers=24]
# Output: results/raw/csda_p2_original/<data set>_<method>.rds (time, status, chosen groups, ridge fallback, hash)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(parallel); library(MASS) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R",
            "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R",
            "mzicmp2_hybrid.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); workers <- 24
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "workers") workers <- as.integer(kv[2]) }
REG <- "results/csda_p2_regions.csv"; HASH <- hyb_load(REG); stopifnot(HASH == "ec4c52a7ae451675")
LIMIT <- 3 * 3600
defs <- function(file, names) { env <- new.env(parent = globalenv())
  for (e in parse(file)) { t <- paste(deparse(e), collapse = " "); nm <- sub("^`?([A-Za-z_.0-9]+)`? <- .*$", "\\1", t)
    if (grepl("^[A-Za-z_.0-9]+ <- ", t) && nm %in% names) eval(e, envir = env) }
  stopifnot(all(names %in% ls(env))); env }
envV <- defs("code/scripts/run_mzicmp2_validate.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_method"))
envV$GROUPS <- MZ_GROUPS; envV$K <- 5; envV$ACTIVE <- c(1, 2)
# the 49 data sets: Part V, n = 200, original slopes, status "time limit"
PV <- "results/raw/mzicmp2_validate"
ds <- do.call(rbind, lapply(list.dirs(PV, recursive = FALSE), function(d) { v <- readRDS(file.path(d, "done.rds"))
  data.frame(dir = basename(d), s = v$s, r = v$r, n = v$n, strength = v$strength, status = v$status, stringsAsFactors = FALSE) }))
ds <- ds[ds$n == 200 & ds$strength == "original" & ds$status == "time limit", ]
stopifnot(nrow(ds) == 49)
job_fun <- function(tk) {
  d <- mz2_generate(tk$s, tk$r, "original"); X <- d$X; y <- d$y; p <- ncol(X); n <- d$n; phi <- log(d$nu)
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp_r <- grbar_layout(MZ_GROUPS)[-(p + 2)]; LAMS <- 10^seq(-2, log10(10 * n), length.out = 50)
  t0 <- proc.time()[["elapsed"]]
  ridge <- tryCatch(mzl_ridge_fixed(X, X, y, lik, phi, xi = 10), error = function(e) list(converged = FALSE))
  fb <- if (!is.null(MZL$info$used)) MZL$info$used else NA; t_ridge <- proc.time()[["elapsed"]] - t0
  v <- envV$run_method(tk$method, phi, lik, X, y, grp_r, LAMS, n, ridge)
  c(v, list(phi = phi, fallback = fb, ridge_converged = isTRUE(ridge$converged), secs_ridge = t_ridge))
}
run_one <- function(tk) {
  t0 <- proc.time()[["elapsed"]]
  v <- tryCatch(job_fun(tk), error = function(e) list(ok = FALSE, why = paste("error:", conditionMessage(e))))
  list(id = tk$id, s = tk$s, r = tk$r, method = tk$method, secs = proc.time()[["elapsed"]] - t0, ok = isTRUE(v$ok),
       why = if (isTRUE(v$ok)) NA_character_ else as.character(v$why), key = if (isTRUE(v$ok)) v$key else NA_character_,
       index = if (!is.null(v$index)) v$index else NA, edge = if (!is.null(v$edge)) v$edge else NA,
       secs_method = if (!is.null(v$secs)) v$secs else NA_real_, secs_ridge = if (!is.null(v$secs_ridge)) v$secs_ridge else NA_real_,
       fallback = if (!is.null(v$fallback)) v$fallback else NA, ridge_converged = if (!is.null(v$ridge_converged)) v$ridge_converged else NA,
       phi = if (!is.null(v$phi)) v$phi else NA_real_, region_hash = HASH)
}
tasks <- merge(ds[, c("dir", "s", "r")], data.frame(method = c("grBAR_R", "gALasso_R", "gLasso"), stringsAsFactors = FALSE))
tasks$id <- sprintf("%s_%s", tasks$dir, tasks$method)
ord_s <- c(4, 2, 3, 1, 8, 6, 7, 5)
tasks <- tasks[order(match(tasks$method, c("grBAR_R", "gALasso_R", "gLasso")), match(tasks$s, ord_s), tasks$r), ]
OUT <- "results/raw/csda_p2_original"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
fn <- function(k) file.path(OUT, paste0(tasks$id[k], ".rds"))
todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), fn, "")))
cat(format(Sys.time()), "Stage P2 original slopes:", nrow(tasks), "fits,", length(todo), "to run,", workers, "workers; region table", HASH, "\n")
running <- list(); queue <- todo
while (length(queue) || length(running)) {
  while (length(queue) && length(running) < workers) { k <- queue[1]; queue <- queue[-1]
    running[[as.character(k)]] <- list(job = mcparallel(run_one(tasks[k, ]), silent = TRUE), start = proc.time()[["elapsed"]]) }
  Sys.sleep(2)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); res <- mccollect(z$job, wait = FALSE)
    if (!is.null(res)) { v <- res[[1]]
      if (inherits(v, "try-error")) v <- list(id = tasks$id[k], s = tasks$s[k], r = tasks$r[k], method = tasks$method[k], ok = FALSE,
                                              why = paste("error:", as.character(v)), secs = proc.time()[["elapsed"]] - z$start, region_hash = HASH)
      saveRDS(v, fn(k)); running[[key]] <- NULL
      cat(format(Sys.time()), tasks$id[k], if (isTRUE(v$ok)) "ok" else v$why, sprintf("(%.0f s)\n", if (is.null(v$secs)) NA else v$secs)) }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      saveRDS(list(id = tasks$id[k], s = tasks$s[k], r = tasks$r[k], method = tasks$method[k], ok = FALSE, why = "time limit", secs = LIMIT,
                   region_hash = HASH), fn(k)); running[[key]] <- NULL
      cat(format(Sys.time()), tasks$id[k], "time limit\n") } }
}
cat(format(Sys.time()), "finished\n")
