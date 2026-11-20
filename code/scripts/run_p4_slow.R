# Addendum to Amendment P4-1 (notes/CSDA_PHASE1_SPEC.md): the 19 slow fits of P3-5 rerun with H', hybrid only. This file
# is code/scripts/run_p3_fits.R with only these changes: set=slow only, the hybrid mode only, the output folder
# results/raw/csda_p4_slow and the log title. Usage, from the repository root:
#   Rscript code/scripts/run_p4_slow.R set=slow workers=19 > results/raw/csda_p4_slow.log 2>&1
# Stage P3-3, P3-4 and P3-5 (notes/CSDA_PHASE1_SPEC.md, Stage P3): fits run on the series and with the hybrid (frozen
# region table), saving everything the comparison of the two modes needs: the chosen lambda, the chosen groups, every
# coefficient and phi at every lambda, and the BIC, k and convergence along the path. The estimators are not changed:
# the path functions are only wrapped to keep their output.
#   set=main (P3-3 and P3-4, one queue, 20 workers, 3-hour limit per run):
#     gen M: Part M data (seed base 2027100000, slopes halved), settings 1-10, r = 1-5; grBAR_free, grBAR_true, and
#            gLasso_bar and gALasso_bar at the main study's saved grBAR_free phi-hat (results/raw/mzicmp2_main_gl).
#     gen F: new data (seed base 2029100000, never used), settings 1-10, r = 1-5; the same four fits, the lassos at the
#            grBAR_free phi-hat of the same mode (each mode end to end).
#   set=slow (P3-5, 24 workers, 12-hour limit per run, no other Stage P3 job at the same time): the 19 slow fits of
#     Stage P1, set b (Part M data; grBAR_true, gLasso_bar, gALasso_bar; ridge start mzl_ridge_fixed) and set c (Part V
#     data, original slopes; grBAR_R at log nu; ridge start mz2_fit_fixed), longest first, the two modes together.
#   set=bound (P3-6, 6 workers, 3-hour limit): the three Stage G3 data sets s2 r46, r61, r76 (seed base 2028100000,
#     slopes halved) where grBAR_free ended at phi-hat = -6 with no group selected; grBAR_free and grBAR_true.
# Jobs are as in run_csda_p1_profile.R and run_p2_speed.R. Each run is its own process; the parent stops a run at its
# limit (tools::pskill, SIGKILL; Stage P3-0).
# Usage, from the repository root: Rscript code/scripts/run_p3_fits.R set=main|slow|bound [workers=20|24|6]
# Output: results/raw/csda_p3_fits/<set>_<gen>_s<s>_r<r>_<job>_<mode>.rds; log results/raw/csda_p3_fits_<set>.log
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(parallel); library(MASS) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R",
            "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R",
            "mzicmp2_hybrid.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); set <- NA_character_; workers <- NA_integer_; test <- NA_character_
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "set") set <- kv[2]; if (kv[1] == "workers") workers <- as.integer(kv[2])
  if (kv[1] == "test") test <- kv[2] }   # test=<dir>: set=main on a data set outside the check (gen F, s = 1, r = 99), outputs to <dir>
stopifnot(set == "slow")
if (is.na(workers)) workers <- c(main = 20, slow = 24, bound = 6)[[set]]
LIMIT <- if (set == "slow") 12 * 3600 else 3 * 3600
HASH <- hyb_load("results/csda_p2_regions.csv"); stopifnot(HASH == "ec4c52a7ae451675"); MSAVED <- HYB$M
gen_base <- function(base) { g <- mz2_generate
  environment(g) <- list2env(list(mz2_seed_x = function(s, r, strength) base + 10000 * s + r,
                                  mz2_seed_y = function(s, r, strength) base + 10000 * s + r + 5000), parent = globalenv()); g }
GEN <- list(M = gen_base(2027100000), F = gen_base(2029100000), B = gen_base(2028100000), V = mz2_generate)
defs <- function(file, names) { env <- new.env(parent = globalenv())
  for (e in parse(file)) { t <- paste(deparse(e), collapse = " "); nm <- sub("^`?([A-Za-z_.0-9]+)`? <- .*$", "\\1", t)
    if (grepl("^[A-Za-z_.0-9]+ <- ", t) && nm %in% names) eval(e, envir = env) }
  stopifnot(all(names %in% ls(env))); env }
envW <- defs("code/scripts/run_mzicmp2_free.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_job"))
envW$GROUPS <- MZ_GROUPS; envW$K <- 5; envW$ACTIVE <- c(1, 2); envW$keep <- TRUE; envW$mzw_ridge <- mzg_start
envV <- defs("code/scripts/run_mzicmp2_validate.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_method"))
envV$GROUPS <- MZ_GROUPS; envV$K <- 5; envV$ACTIVE <- c(1, 2)
METHOD <- c(gLasso_bar = "gLasso", gALasso_bar = "gALasso_R", grBAR_true = "grBAR_R", grBAR_c = "grBAR_R")
GL <- "results/raw/mzicmp2_main_gl"; OUT <- if (is.na(test)) "results/raw/csda_p4_slow" else test; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# keep the path output of the fixed-phi methods (wrappers only; the functions themselves are unchanged)
CAP <- new.env(); orig_bar <- mz2_bar_path; orig_gl <- mz2_glasso_path
assign("mz2_bar_path", function(...) { P <- orig_bar(...); CAP$P <- P; P }, envir = globalenv())
assign("mz2_glasso_path", function(...) { P <- orig_gl(...); CAP$P <- P; P }, envir = globalenv())
as_mat <- function(L) { k <- max(c(0, vapply(L, function(v) if (is.numeric(v)) length(v) else 0L, 0L))); if (k == 0) return(NULL)
  do.call(rbind, lapply(L, function(v) if (is.numeric(v) && length(v) == k) v else rep(NA_real_, k))) }

fname <- function(tk) file.path(OUT, sprintf("%s_%s_s%d_r%04d_%s_%s.rds", tk$set, tk$gen, tk$s, tk$r, tk$job, tk$mode))
phi_for <- function(tk) {
  if (tk$job %in% c("grBAR_true", "grBAR_c")) return(log(MZ_SETTINGS$nu[tk$s]))
  if (tk$gen == "M") return(readRDS(file.path(GL, sprintf("s%d_r%04d_grBAR_free.rds", tk$s, tk$r)))$phi)
  v <- readRDS(tk$dep); if (isTRUE(v$ok)) v$phi else NA_real_
}
job_fun <- function(tk) {
  gen <- GEN[[tk$gen]]
  if (tk$job == "grBAR_free") { envW$mz2_generate <- gen; v <- envW$run_job(tk$s, tk$r, tk$strength, "grBAR_R")
    pars <- if (!is.null(v$fits)) as_mat(lapply(v$fits, `[[`, "par")) else NULL; v$fits <- NULL
    return(c(v, list(pars = pars, chosen = if (isTRUE(v$ok) && !is.null(pars)) pars[v$index, ] else NULL))) }
  phi <- phi_for(tk); if (!is.finite(phi)) return(list(ok = FALSE, why = "not run: no phi-hat from grBAR_free"))
  d <- gen(tk$s, tk$r, tk$strength); X <- d$X; y <- d$y; p <- ncol(X); n <- d$n
  lik <- mz2_guard(mz2_lik(X, X, y), X, X); grp_r <- grbar_layout(MZ_GROUPS)[-(p + 2)]; LAMS <- 10^seq(-2, log10(10 * n), length.out = 50)
  ridge <- if (tk$fallback) tryCatch(mzl_ridge_fixed(X, X, y, lik, phi, xi = 10), error = function(e) list(converged = FALSE)) else
    tryCatch(mz2_fit_fixed(X, X, y, lik, phi, xi = 10), error = function(e) list(converged = FALSE))
  fb <- if (tk$fallback && !is.null(MZL$info$used)) MZL$info$used else NA
  CAP$P <- NULL; v <- envV$run_method(METHOD[[tk$job]], phi, lik, X, y, grp_r, LAMS, n, ridge)
  pars <- if (!is.null(CAP$P)) as_mat(lapply(CAP$P, function(z) if (is.numeric(z$par) && all(is.finite(z$par))) mz2_full(z$par, phi, p) else NULL)) else NULL
  c(v, list(phi = phi, pars = pars, chosen = if (isTRUE(v$ok) && !is.null(pars)) pars[v$index, ] else NULL, ridge_fallback = fb))
}
run_one <- function(tk) {
  HYB$M <- if (tk$mode == "hybrid") MSAVED else NULL                 # child process only
  t0 <- proc.time()[["elapsed"]]
  v <- tryCatch(job_fun(tk), error = function(e) list(ok = FALSE, why = paste("error:", conditionMessage(e))))
  c(list(id = tk$id, set = tk$set, gen = tk$gen, s = tk$s, r = tk$r, strength = tk$strength, job = tk$job, mode = tk$mode,
         secs = proc.time()[["elapsed"]] - t0, region_hash = HASH),
    v[setdiff(names(v), c("id", "set", "gen", "s", "r", "strength", "job", "mode", "secs", "region_hash"))])
}

# ---- tasks ----
mk <- function(gen, s, r, strength, job, fallback, set) data.frame(set = set, gen = gen, s = s, r = r, strength = strength, job = job,
                                                                      fallback = fallback, stringsAsFactors = FALSE)
if (set == "main") {
  G <- if (is.na(test)) expand.grid(s = 1:10, r = 1:5) else data.frame(s = 1, r = 99)
  base <- do.call(rbind, lapply(c("F", "M"), function(g) do.call(rbind, lapply(c("grBAR_free", "grBAR_true", "gLasso_bar", "gALasso_bar"), function(j)
    mk(g, G$s, G$r, "half", j, TRUE, "main")))))
  base$ord <- match(base$job, c("grBAR_free", "grBAR_true", "gLasso_bar", "gALasso_bar")) * 10 + (base$gen == "M")
  base <- base[order(base$ord, -base$s, base$r), ]; base$ord <- NULL
  if (!is.na(test)) base <- base[base$gen == "F" & base$job %in% c("grBAR_free", "gLasso_bar"), ]
} else if (set == "bound") {
  base <- rbind(mk("B", 2, c(46, 61, 76), "half", "grBAR_free", TRUE, "bound"), mk("B", 2, c(46, 61, 76), "half", "grBAR_true", TRUE, "bound"))
} else {
  b <- data.frame(job = c(rep("grBAR_true", 7), rep("grBAR_true", 3), "gLasso_bar", "gLasso_bar", "gLasso_bar", "gALasso_bar"),
                  s = c(rep(2, 7), rep(4, 3), 2, 2, 4, 2), r = c(24, 56, 61, 63, 67, 68, 84, 5, 63, 71, 36, 64, 50, 64), stringsAsFactors = FALSE)
  base <- rbind(mk("M", b$s, b$r, "half", b$job, TRUE, "slow"),
                mk("V", c(1, 1, 1, 2, 2), c(604, 606, 608, 603, 604), "original", "grBAR_c", FALSE, "slow"))
  p1 <- vapply(seq_len(nrow(base)), function(i) { tk <- base[i, ]
    f <- if (tk$gen == "V") sprintf("c_s%d_r%04d_grBAR_true_original.rds", tk$s, tk$r) else sprintf("b_s%d_r%04d_%s.rds", tk$s, tk$r, tk$job)
    readRDS(file.path("results/raw/csda_p1_profile", f))$secs }, 0)
  stopifnot(nrow(base) == 19, all(is.finite(p1))); base$p1_secs <- p1; base <- base[order(-base$p1_secs), ]; base$p1_secs <- NULL
}
tasks <- do.call(rbind, lapply(seq_len(nrow(base)), function(i) cbind(base[i, ], mode = "hybrid")))
tasks$id <- sprintf("%s_%s_s%d_r%04d_%s", tasks$set, tasks$gen, tasks$s, tasks$r, tasks$job)
tasks$dep <- ifelse(tasks$gen == "F" & tasks$job %in% c("gLasso_bar", "gALasso_bar"),
                    file.path(OUT, sprintf("%s_F_s%d_r%04d_grBAR_free_%s.rds", tasks$set, tasks$s, tasks$r, tasks$mode)), NA_character_)
rownames(tasks) <- NULL
todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), function(k) fname(tasks[k, ]), "")))
LOG <- function(...) cat(format(Sys.time()), ..., "\n")
LOG("Addendum to Amendment P4-1, slow fits with H', set", set, ":", nrow(tasks), "runs,", length(todo), "to run,", workers, "workers, limit", LIMIT, "s; region table", HASH)
running <- list(); queue <- todo; last_load <- -Inf
save_res <- function(k, v) { f <- fname(tasks[k, ]); saveRDS(v, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f) }
while (length(queue) || length(running)) {
  if (proc.time()[["elapsed"]] - last_load > 600) { LOG("load average", paste(readLines("/proc/loadavg"), collapse = " ")); last_load <- proc.time()[["elapsed"]] }
  while (length(running) < workers) {
    ready <- queue[is.na(tasks$dep[queue]) | file.exists(tasks$dep[queue])]; if (!length(ready)) break
    k <- ready[1]; queue <- setdiff(queue, k)
    running[[as.character(k)]] <- list(job = mcparallel(run_one(tasks[k, ]), silent = TRUE), start = proc.time()[["elapsed"]]) }
  Sys.sleep(2)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); res <- mccollect(z$job, wait = FALSE)
    if (!is.null(res)) { v <- res[[1]]
      if (inherits(v, "try-error") || !is.list(v)) v <- list(id = tasks$id[k], set = tasks$set[k], gen = tasks$gen[k], s = tasks$s[k], r = tasks$r[k],
          job = tasks$job[k], mode = tasks$mode[k], ok = FALSE, why = paste("error:", as.character(v)), secs = proc.time()[["elapsed"]] - z$start, region_hash = HASH)
      save_res(k, v); running[[key]] <- NULL
      LOG(tasks$id[k], tasks$mode[k], if (isTRUE(v$ok)) "ok" else v$why, sprintf("(%.0f s)", if (is.null(v$secs)) NA else v$secs)) }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      save_res(k, list(id = tasks$id[k], set = tasks$set[k], gen = tasks$gen[k], s = tasks$s[k], r = tasks$r[k], job = tasks$job[k], mode = tasks$mode[k],
                       ok = FALSE, why = "time limit", secs = LIMIT, region_hash = HASH)); running[[key]] <- NULL
      LOG(tasks$id[k], tasks$mode[k], "time limit") } }
}
LOG("finished")
