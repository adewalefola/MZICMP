# Amendment P4-1 (notes/CSDA_PHASE1_SPEC.md): fits with the amended code (H' and the amended series), for the reruns of
# P3-3 and of the fresh check on new data. This file is code/scripts/run_p3_fits.R with only these changes: the sets,
# the new data's generator and the output folder; jobs, limits and the parent-side stop are those of Stage P3.
#   set=main (P3-3 rerun; 20 workers, 3-hour limit): the 400 Stage P3 main fits (gen M and F, settings 1-10, r = 1-5;
#     grBAR_free, grBAR_true, gLasso_bar, gALasso_bar), hybrid only; compared with the Stage P3 series runs.
#   set=fresh (fresh check; 20 workers, 3-hour limit): gen N, new data (seed base 2030100000, never used), settings 1-10,
#     r = 1-5, the same four fits, series and hybrid (the lassos at the grBAR_free phi-hat of the same mode).
# Usage, from the repository root: Rscript code/scripts/run_p4_fits.R set=main|fresh [workers=20]
# Output: results/raw/csda_p4_fits/<set>_<gen>_s<s>_r<r>_<job>_<mode>.rds; log results/raw/csda_p4_fits_<set>.log
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(parallel); library(MASS) })
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R",
            "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R",
            "mzicmp2_hybrid.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); set <- NA_character_; workers <- NA_integer_; test <- NA_character_
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "set") set <- kv[2]; if (kv[1] == "workers") workers <- as.integer(kv[2])
  if (kv[1] == "test") test <- kv[2] }   # test=<dir>: gen N, s = 1, r = 99 (outside the check), grBAR_free and gLasso_bar only, outputs to <dir>
stopifnot(set %in% c("main", "fresh"))
if (is.na(workers)) workers <- 20
LIMIT <- 3 * 3600
HASH <- hyb_load("results/csda_p2_regions.csv"); stopifnot(HASH == "ec4c52a7ae451675"); MSAVED <- HYB$M
gen_base <- function(base) { g <- mz2_generate
  environment(g) <- list2env(list(mz2_seed_x = function(s, r, strength) base + 10000 * s + r,
                                  mz2_seed_y = function(s, r, strength) base + 10000 * s + r + 5000), parent = globalenv()); g }
GEN <- list(M = gen_base(2027100000), F = gen_base(2029100000), N = gen_base(2030100000))
defs <- function(file, names) { env <- new.env(parent = globalenv())
  for (e in parse(file)) { t <- paste(deparse(e), collapse = " "); nm <- sub("^`?([A-Za-z_.0-9]+)`? <- .*$", "\\1", t)
    if (grepl("^[A-Za-z_.0-9]+ <- ", t) && nm %in% names) eval(e, envir = env) }
  stopifnot(all(names %in% ls(env))); env }
envW <- defs("code/scripts/run_mzicmp2_free.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_job"))
envW$GROUPS <- MZ_GROUPS; envW$K <- 5; envW$ACTIVE <- c(1, 2); envW$keep <- TRUE; envW$mzw_ridge <- mzg_start
envV <- defs("code/scripts/run_mzicmp2_validate.R", c("sel_measures", "evaluate", "FAILED", "path_summary", "run_method"))
envV$GROUPS <- MZ_GROUPS; envV$K <- 5; envV$ACTIVE <- c(1, 2)
METHOD <- c(gLasso_bar = "gLasso", gALasso_bar = "gALasso_R", grBAR_true = "grBAR_R", grBAR_c = "grBAR_R")
GL <- "results/raw/mzicmp2_main_gl"; OUT <- if (is.na(test)) "results/raw/csda_p4_fits" else test; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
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
G <- if (is.na(test)) expand.grid(s = 1:10, r = 1:5) else data.frame(s = 1, r = 99)
gens <- if (set == "main") c("F", "M") else "N"; if (!is.na(test)) gens <- "N"
base <- do.call(rbind, lapply(gens, function(g) do.call(rbind, lapply(c("grBAR_free", "grBAR_true", "gLasso_bar", "gALasso_bar"), function(j)
  mk(g, G$s, G$r, "half", j, TRUE, set)))))
base$ord <- match(base$job, c("grBAR_free", "grBAR_true", "gLasso_bar", "gALasso_bar")) * 10 + (base$gen == "M")
base <- base[order(base$ord, -base$s, base$r), ]; base$ord <- NULL
if (!is.na(test)) base <- base[base$job %in% c("grBAR_free", "gLasso_bar"), ]
modes <- if (set == "main") "hybrid" else c("series", "hybrid")
tasks <- do.call(rbind, lapply(seq_len(nrow(base)), function(i) do.call(rbind, lapply(modes, function(md) cbind(base[i, ], mode = md)))))
tasks$id <- sprintf("%s_%s_s%d_r%04d_%s", tasks$set, tasks$gen, tasks$s, tasks$r, tasks$job)
tasks$dep <- ifelse(tasks$gen %in% c("F", "N") & tasks$job %in% c("gLasso_bar", "gALasso_bar"),
                    file.path(OUT, sprintf("%s_%s_s%d_r%04d_grBAR_free_%s.rds", tasks$set, tasks$gen, tasks$s, tasks$r, tasks$mode)), NA_character_)   # gen, not F (fixed during the fresh run)
rownames(tasks) <- NULL
todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), function(k) fname(tasks[k, ]), "")))
LOG <- function(...) cat(format(Sys.time()), ..., "\n")
LOG("Amendment P4-1 fits, set", set, ":", nrow(tasks), "runs,", length(todo), "to run,", workers, "workers, limit", LIMIT, "s; region table", HASH)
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
