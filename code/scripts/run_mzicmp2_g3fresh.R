# Stage G3 of notes/CSDA_PHASE1_SPEC.md: the grid start on fresh data. The main-study methods as they now stand:
# grBAR_free with the grid start of Stage G2 (the job of run_mzicmp2_free.R with mzw_ridge replaced by mzg_start, as in
# Part R without kappa); gLasso_bar and gALasso_bar at grBAR_free's nu and grBAR_true at log nu (fixed_job of
# run_mzicmp2_main.R with the ridge fit replaced by mzl_ridge_fixed of Part L, as in run_mzicmp2_lfallback.R).
# grBAR_true is run only on the data sets where grBAR_free used the grid start.
# Seeds: x seed BASE + 10000 s + r, y seed = x seed + 5000; BASE = 2028100000 (fresh, used nowhere before) for the run,
# 2027100000 (Part M) for check G3-0.
# Usage, from the repository root: Rscript code/scripts/run_mzicmp2_g3fresh.R [workers=20] [mode=run|G30]
#   G30: with the Part M seeds, the four jobs on (5, 9), (7, 85) and (1, 5) reproduce results/raw/mzicmp2_main_gl
#        exactly (status, groups, measures; phi_hat for grBAR_free) -> results/check_mzicmp2_g3fresh_G30.csv
# Output (run): results/raw/mzicmp2_g3fresh/s<s>_r<r>_<job>.rds
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(parallel); library(MASS) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R",
            "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); workers <- 20; mode <- "run"
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "workers") workers <- as.integer(kv[2]); if (kv[1] == "mode") mode <- kv[2] }
LIMIT <- 3 * 3600; STRENGTH <- "half"; WHY <- "ridge fit at fixed phi not converged"
BASE <- if (mode == "G30") 2027100000 else 2028100000

gen <- mz2_generate
environment(gen) <- list2env(list(mz2_seed_x = function(s, r, strength) BASE + 10000 * s + r,
                                  mz2_seed_y = function(s, r, strength) BASE + 10000 * s + r + 5000), parent = globalenv())
defs <- function(file, names) { env <- new.env(parent = globalenv())
  for (e in parse(file)) { t <- paste(deparse(e), collapse = " "); nm <- sub("^`?([A-Za-z_.0-9]+)`? <- .*$", "\\1", t)
    if (grepl("^[A-Za-z_.0-9]+ <- ", t) && nm %in% names) eval(e, envir = env) }
  stopifnot(all(names %in% ls(env))); env }
envW <- defs("code/scripts/run_mzicmp2_free.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_job"))
envW$GROUPS <- MZ_GROUPS; envW$K <- 5; envW$ACTIVE <- c(1, 2); envW$keep <- FALSE; envW$mz2_generate <- gen
envW$mzw_ridge <- mzg_start
envV <- defs("code/scripts/run_mzicmp2_validate.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_method"))
envV$GROUPS <- MZ_GROUPS; envV$K <- 5; envV$ACTIVE <- c(1, 2)
METHOD <- c(gLasso_bar = "gLasso", gALasso_bar = "gALasso_R", grBAR_true = "grBAR_R")

outdir <- if (mode == "G30") "results/raw/mzicmp2_g3fresh_check" else "results/raw/mzicmp2_g3fresh"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
file_of <- function(s, r, job) file.path(outdir, sprintf("s%d_r%04d_%s.rds", s, r, job))

fixed_job <- function(s, r, m, phi) {                    # as run_mzicmp2_lfallback.R
  t0 <- proc.time()[["elapsed"]]; d <- gen(s, r, STRENGTH); X <- d$X; y <- d$y; p <- ncol(X); n <- d$n
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp_r <- grbar_layout(MZ_GROUPS)[-(p + 2)]; LAMS <- 10^seq(-2, log10(10 * n), length.out = 50)
  MZL$info <- NULL
  ridge <- tryCatch(mzl_ridge_fixed(X, X, y, lik, phi, xi = 10), error = function(e) list(converged = FALSE))
  v <- tryCatch(envV$run_method(m, phi, lik, X, y, grp_r, LAMS, n, ridge), error = function(e) list(ok = FALSE, why = paste("error:", conditionMessage(e)), measures = envV$FAILED))
  info <- MZL$info; used <- isTRUE(info$used)
  if (used && !isTRUE(v$ok) && identical(v$why, WHY)) v$why <- paste(WHY, "(also with the grid fallback)")
  c(list(s = s, r = r, n = n, nu = d$nu, phi = phi), v[setdiff(names(v), "secs")],
    list(fallback_used = used, fallback_pass = if (used) info$pass else NA_character_, secs = proc.time()[["elapsed"]] - t0))
}
run_one <- function(s, r, job) {
  if (job == "grBAR_free") { MZG$info <- NULL; v <- envW$run_job(s, r, STRENGTH, "grBAR_R")
    v$grid_used <- if (is.null(MZG$info)) NA else MZG$info$grid_used; return(v) }
  if (job == "grBAR_true") return(fixed_job(s, r, METHOD[[job]], log(MZ_SETTINGS$nu[s])))
  w <- readRDS(file_of(s, r, "grBAR_free"))
  if (!isTRUE(w$ok)) return(list(s = s, r = r, ok = FALSE, why = "no group BAR estimate", measures = envV$FAILED, secs = 0))
  fixed_job(s, r, METHOD[[job]], w$phi)
}

if (mode == "G30") {
  sets <- data.frame(s = c(5, 7, 1), r = c(9, 85, 5)); jobs <- c("grBAR_free", "gLasso_bar", "gALasso_bar", "grBAR_true")
  for (i in seq_len(nrow(sets))) saveRDS(run_one(sets$s[i], sets$r[i], "grBAR_free"), file_of(sets$s[i], sets$r[i], "grBAR_free"))
  cs <- merge(sets, data.frame(job = jobs[-1], stringsAsFactors = FALSE))
  res <- mclapply(seq_len(nrow(cs)), function(i) run_one(cs$s[i], cs$r[i], cs$job[i]), mc.cores = nrow(cs), mc.preschedule = FALSE)
  for (i in seq_len(nrow(cs))) saveRDS(res[[i]], file_of(cs$s[i], cs$r[i], cs$job[i]))
  all_cs <- merge(sets, data.frame(job = jobs, stringsAsFactors = FALSE))
  rows <- do.call(rbind, lapply(seq_len(nrow(all_cs)), function(i) { s <- all_cs$s[i]; r <- all_cs$r[i]; job <- all_cs$job[i]
    a <- readRDS(file_of(s, r, job)); b <- readRDS(file.path("results/raw/mzicmp2_main_gl", sprintf("s%d_r%04d_%s.rds", s, r, job)))
    data.frame(s = s, r = r, job = job, grid_used = if (job == "grBAR_free") isTRUE(a$grid_used) else NA,
               ok_same = identical(isTRUE(a$ok), isTRUE(b$ok)), key_same = identical(a$key, b$key), measures_same = identical(a$measures, b$measures),
               phi_same = if (job == "grBAR_free") identical(a$phi, b$phi) else NA, stringsAsFactors = FALSE) }))
  print(rows, row.names = FALSE); write.csv(rows, "results/check_mzicmp2_g3fresh_G30.csv", row.names = FALSE)
  okc <- all(rows$ok_same, rows$key_same, rows$measures_same, rows$phi_same, na.rm = TRUE)
  g <- rows[rows$job == "grBAR_free", ]; expect <- c(`5_9` = FALSE, `7_85` = FALSE, `1_5` = TRUE)[paste(g$s, g$r, sep = "_")]
  cat("G3-0:", if (okc && identical(unname(g$grid_used), unname(expect))) "PASS" else "FAIL", "\n")
  quit(save = "no")
}

sets <- expand.grid(r = 1:100, s = 1:8)
base_tasks <- merge(sets, data.frame(job = c("grBAR_free", "gLasso_bar", "gALasso_bar"), stringsAsFactors = FALSE))
base_tasks <- base_tasks[order(base_tasks$s, base_tasks$r, match(base_tasks$job, c("grBAR_free", "gLasso_bar", "gALasso_bar"))), ]
true_task <- function(s, r) { f <- file_of(s, r, "grBAR_free"); file.exists(f) && isTRUE(readRDS(f)$grid_used) }
tasks <- base_tasks
for (i in seq_len(nrow(sets))) if (true_task(sets$s[i], sets$r[i])) tasks <- rbind(tasks, data.frame(r = sets$r[i], s = sets$s[i], job = "grBAR_true"))
todo <- which(!file.exists(file_of(tasks$s, tasks$r, tasks$job)))
cat(format(Sys.time()), "Stage G3:", nrow(tasks), "jobs so far,", length(todo), "to run,", workers, "workers ->", outdir, "\n")
ready <- function(tk) tk$job %in% c("grBAR_free", "grBAR_true") || file.exists(file_of(tk$s, tk$r, "grBAR_free"))
save_res <- function(f, v) { saveRDS(v, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f) }
running <- list(); queue <- todo
while (length(queue) || length(running)) {
  i <- 1
  while (i <= length(queue) && length(running) < workers) { k <- queue[i]; tk <- tasks[k, ]
    if (ready(tk)) { queue <- queue[-i]
      running[[as.character(k)]] <- list(job = mcparallel(run_one(tk$s, tk$r, tk$job), silent = TRUE), start = proc.time()[["elapsed"]]) } else i <- i + 1 }
  Sys.sleep(5)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); tk <- tasks[k, ]; res <- mccollect(z$job, wait = FALSE); f <- file_of(tk$s, tk$r, tk$job)
    done <- FALSE
    if (!is.null(res)) { v <- res[[1]]
      if (inherits(v, "try-error")) v <- list(s = tk$s, r = tk$r, ok = FALSE, why = paste("error:", as.character(v)))
      v$job <- tk$job; v$status <- "done"; save_res(f, v); running[[key]] <- NULL; done <- TRUE
      cat(format(Sys.time()), sprintf("s%d r%d %s: %s (%.0f s)\n", tk$s, tk$r, tk$job, if (isTRUE(v$ok)) "ok" else v$why, proc.time()[["elapsed"]] - z$start)) }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      v <- list(s = tk$s, r = tk$r, job = tk$job, ok = FALSE, why = "time limit", status = "time limit"); save_res(f, v); running[[key]] <- NULL; done <- TRUE
      cat(format(Sys.time()), sprintf("s%d r%d %s: time limit\n", tk$s, tk$r, tk$job)) }
    # grBAR_true is added where grBAR_free used the grid start (a time-limited grBAR_free has no grid flag and adds nothing)
    if (done && tk$job == "grBAR_free" && isTRUE(v$grid_used)) {
      tasks <- rbind(tasks, data.frame(r = tk$r, s = tk$s, job = "grBAR_true")); queue <- c(nrow(tasks), queue) } }
}
cat(format(Sys.time()), "finished\n")
