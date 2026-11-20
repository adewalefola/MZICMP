# Stage P2 rerun for speed (notes/CSDA_PHASE1_SPEC.md, Amendment P2-2 and its addendum): the 40 typical fits of Stage
# P1 (set a: Part M data, r = 1 in each of the ten settings; grBAR_free, gLasso_bar, gALasso_bar, grBAR_true), each run
# twice without profiler or counters, on the series and with the hybrid (frozen region table), in one shared queue.
# Jobs as in run_csda_p1_profile.R (set a). Each job runs in its own process; the parent stops a job after 3 hours.
# Usage, from the repository root: Rscript code/scripts/run_p2_speed.R [workers=16]
# Output: results/raw/csda_p2_speed/<id>_<mode>.rds (time, status, chosen groups, region-table hash)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(parallel); library(MASS) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R",
            "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R",
            "mzicmp2_hybrid.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); workers <- 16
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "workers") workers <- as.integer(kv[2]) }
REG <- "results/csda_p2_regions.csv"; HASH <- hyb_load(REG); MSAVED <- HYB$M
STRENGTH <- "half"; LIMIT <- 3 * 3600
genM <- mz2_generate
environment(genM) <- list2env(list(mz2_seed_x = function(s, r, strength) 2027100000 + 10000 * s + r,
                                   mz2_seed_y = function(s, r, strength) 2027100000 + 10000 * s + r + 5000), parent = globalenv())
defs <- function(file, names) { env <- new.env(parent = globalenv())
  for (e in parse(file)) { t <- paste(deparse(e), collapse = " "); nm <- sub("^`?([A-Za-z_.0-9]+)`? <- .*$", "\\1", t)
    if (grepl("^[A-Za-z_.0-9]+ <- ", t) && nm %in% names) eval(e, envir = env) }
  stopifnot(all(names %in% ls(env))); env }
envW <- defs("code/scripts/run_mzicmp2_free.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_job"))
envW$GROUPS <- MZ_GROUPS; envW$K <- 5; envW$ACTIVE <- c(1, 2); envW$keep <- FALSE; envW$mz2_generate <- genM; envW$mzw_ridge <- mzg_start
envV <- defs("code/scripts/run_mzicmp2_validate.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_method"))
envV$GROUPS <- MZ_GROUPS; envV$K <- 5; envV$ACTIVE <- c(1, 2)
METHOD <- c(gLasso_bar = "gLasso", gALasso_bar = "gALasso_R", grBAR_true = "grBAR_R")
GL <- "results/raw/mzicmp2_main_gl"
fixed_job <- function(s, r, m, phi) {
  d <- genM(s, r, STRENGTH); X <- d$X; y <- d$y; p <- ncol(X); n <- d$n
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp_r <- grbar_layout(MZ_GROUPS)[-(p + 2)]; LAMS <- 10^seq(-2, log10(10 * n), length.out = 50)
  ridge <- tryCatch(mzl_ridge_fixed(X, X, y, lik, phi, xi = 10), error = function(e) list(converged = FALSE))
  envV$run_method(m, phi, lik, X, y, grp_r, LAMS, n, ridge)
}
job_fun <- function(tk) {
  if (tk$job == "grBAR_free") return(envW$run_job(tk$s, tk$r, STRENGTH, "grBAR_R"))
  phi <- if (tk$job == "grBAR_true") log(MZ_SETTINGS$nu[tk$s]) else readRDS(file.path(GL, sprintf("s%d_r%04d_grBAR_free.rds", tk$s, tk$r)))$phi
  fixed_job(tk$s, tk$r, METHOD[[tk$job]], phi)
}
run_one <- function(tk) {
  HYB$M <- if (tk$mode == "hybrid") MSAVED else NULL                 # child process only
  t0 <- proc.time()[["elapsed"]]
  v <- tryCatch(job_fun(tk), error = function(e) list(ok = FALSE, why = paste("error:", conditionMessage(e))))
  list(id = tk$id, mode = tk$mode, s = tk$s, r = tk$r, job = tk$job, secs = proc.time()[["elapsed"]] - t0, ok = isTRUE(v$ok),
       why = if (isTRUE(v$ok)) NA_character_ else as.character(v$why), key = if (isTRUE(v$ok)) v$key else NA_character_,
       phi = if (!is.null(v$phi)) v$phi else NA_real_, region_hash = HASH)
}
a <- merge(data.frame(s = 1:10, r = 1), data.frame(job = c("grBAR_free", "gLasso_bar", "gALasso_bar", "grBAR_true"), stringsAsFactors = FALSE))
a$id <- sprintf("a_s%d_r%04d_%s", a$s, a$r, a$job)
p1 <- vapply(a$id, function(i) { f <- file.path("results/raw/csda_p1_profile", paste0(i, ".rds")); if (file.exists(f)) readRDS(f)$secs else NA_real_ }, 0)
a <- a[order(-p1), ]                                                  # longest first
tasks <- do.call(rbind, lapply(seq_len(nrow(a)), function(i) rbind(cbind(a[i, ], mode = "series"), cbind(a[i, ], mode = "hybrid"))))
OUT <- "results/raw/csda_p2_speed"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
fn <- function(k) file.path(OUT, sprintf("%s_%s.rds", tasks$id[k], tasks$mode[k]))
todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), fn, "")))
cat(format(Sys.time()), "Stage P2 speed:", nrow(tasks), "jobs,", length(todo), "to run,", workers, "workers; region table", HASH, "\n")
running <- list(); queue <- todo
while (length(queue) || length(running)) {
  while (length(queue) && length(running) < workers) { k <- queue[1]; queue <- queue[-1]
    running[[as.character(k)]] <- list(job = mcparallel(run_one(tasks[k, ]), silent = TRUE), start = proc.time()[["elapsed"]]) }
  Sys.sleep(2)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); res <- mccollect(z$job, wait = FALSE)
    if (!is.null(res)) { v <- res[[1]]; if (inherits(v, "try-error")) v <- list(id = tasks$id[k], mode = tasks$mode[k], ok = FALSE, why = paste("error:", as.character(v)))
      saveRDS(v, fn(k)); running[[key]] <- NULL
      cat(format(Sys.time()), tasks$id[k], tasks$mode[k], if (isTRUE(v$ok)) "ok" else v$why, sprintf("(%.0f s)\n", if (is.null(v$secs)) NA else v$secs)) }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      saveRDS(list(id = tasks$id[k], mode = tasks$mode[k], ok = FALSE, why = "time limit", secs = LIMIT), fn(k)); running[[key]] <- NULL
      cat(format(Sys.time()), tasks$id[k], tasks$mode[k], "time limit\n") } }
}
cat(format(Sys.time()), "finished\n")
