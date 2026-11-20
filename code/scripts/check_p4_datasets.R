# Amendment P4-1 (notes/CSDA_PHASE1_SPEC.md): the rerun of the Stage P3 data-set checks with the amended code (H').
# This file is code/scripts/check_p3_datasets.R with only these changes: the fits read (part=fits: the chosen fits of
# the reruns, results/raw/csda_p4_fits, main gen M and F with H', and the fresh check's hybrid fits on new data, gen N),
# P3-1 (a) at the fits of gens F and N (data not used to build the hybrid), and the output names. Cases, measures,
# thresholds, the shift of the Addendum and the 2-hour limit are those of Stage P3.
# Usage, from the repository root: Rscript code/scripts/check_p4_datasets.R part=cases|fits [workers=12]
# Output: results/csda_p4_datasets_<part>.md|.csv
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(MASS); library(parallel); library(COMPoissonReg) })
for (f in c("zicmp.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp2.R", "dgp_mzicmp2.R", "mzicmp2_hybrid.R", "p3_reference.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); part <- NA_character_; workers <- 12; test <- NA_character_
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "part") part <- kv[2]; if (kv[1] == "workers") workers <- as.integer(kv[2])
  if (kv[1] == "test") test <- kv[2] }   # test=<dir>: part=cases on data outside the check (r = 50), outputs to <dir>
RES <- if (is.na(test)) "results" else test; FORCE_R <- FALSE
stopifnot(part %in% c("cases", "fits"))
HASH <- hyb_load("results/csda_p2_regions.csv"); stopifnot(HASH == "ec4c52a7ae451675"); MS <- HYB$M
gen_base <- function(base) { g <- mz2_generate
  environment(g) <- list2env(list(mz2_seed_x = function(s, r, strength) base + 10000 * s + r,
                                  mz2_seed_y = function(s, r, strength) base + 10000 * s + r + 5000), parent = globalenv()); g }
GEN <- list(M = gen_base(2027100000), F = gen_base(2029100000), N = gen_base(2030100000))
ctl <- get.control(truncate.tol = 1e-15, hybrid.tol = 1e-15, ymax = 1e7)
LIMIT <- 2 * 3600

evaluate <- function(mode, par, X, y) {
  ref_use(mode == "R"); HYB$M <- if (mode == "H") MS else NULL
  on.exit({ ref_use(FALSE); HYB$M <- NULL })
  u <- mz2_parts(par, X, X, y)
  list(ll = mz2_loglik_parts(u, y), sc = mz2_score_parts(u, X, X, y), H = mz2_hessian_parts(u, X, X, y), t = as.numeric(u$t), pi = u$pi, nu = u$nu,
       nG = if (mode == "H") sum(attr(u$t, "useG")) else NA)
}
cmpf <- function(A, B) c(ll = abs(A$ll - B$ll) / abs(B$ll), score = max(abs(A$sc - B$sc)) / max(abs(B$sc)), info = max(abs(A$H - B$H)) / max(abs(B$H)))
# Addendum to Stage P3: where I_S is not positive definite, mu I is added as the solvers do (mu = 1e-6, 1e-5, ... times the
# largest diagonal entry, up to 1e6 times it); returns delta and mu relative to the largest diagonal entry
delta <- function(H, S) { I <- -S$H; if (any(!is.finite(I))) return(c(NA_real_, NA_real_)); dm <- max(abs(diag(I))); mu <- 0
  ch <- tryCatch(chol(I), error = function(e) NULL)
  while (is.null(ch)) { mu <- if (mu == 0) 1e-6 * dm else 10 * mu; if (mu > 1e6 * dm) return(c(NA_real_, NA_real_))
    ch <- tryCatch(chol(I + diag(mu, nrow(I))), error = function(e) NULL) }
  c(max(abs(backsolve(ch, forwardsolve(t(ch), H$sc - S$sc)))), mu / dm) }
dz <- function(y, H) { v <- vapply(seq_along(y), function(i) tryCatch(dzicmp(y[i], exp(H$t[i]), H$nu, H$pi[i], log = TRUE, control = ctl),
                                                                      error = function(e) NA_real_, warning = function(w) NA_real_), 0)
  if (all(is.finite(v))) sum(v) else NA_real_ }

task_case <- function(tk) {
  d <- GEN$M(tk$s, tk$r, "half"); X <- d$X; y <- d$y; p <- ncol(X); par <- d$truth
  if (tk$shift == "b0+2") par[1] <- par[1] + 2; if (tk$shift == "b0+5") par[1] <- par[1] + 5
  if (tk$shift == "phi=-6") par[p + 2] <- -6; if (tk$shift == "phi=3") par[p + 2] <- 3
  S <- evaluate("S", par, X, y); H <- evaluate("H", par, X, y)
  dl <- delta(H, S)
  out <- data.frame(s = tk$s, r = tk$r, case = tk$shift, n = length(y), nG = H$nG, delta = dl[1], shift = dl[2], ll_HS = abs(H$ll - S$ll), status = "ok",
                    stringsAsFactors = FALSE)
  ll_cr <- dz(y, H); out$cr_eval <- is.finite(ll_cr); out$d_cr <- abs(H$ll - ll_cr); out$cr_thr <- length(y) * 1e-8
  needR <- FORCE_R || tk$r <= 2 || (is.finite(out$d_cr) && out$d_cr > out$cr_thr)
  out$ref_eval <- FALSE; for (k in c("HR_ll", "HR_score", "HR_info", "SR_ll", "SR_score", "SR_info")) out[[k]] <- NA_real_
  if (needR) { R <- evaluate("R", par, X, y); a <- cmpf(H, R); b <- cmpf(S, R); out$ref_eval <- TRUE
    out$HR_ll <- a[["ll"]]; out$HR_score <- a[["score"]]; out$HR_info <- a[["info"]]; out$SR_ll <- b[["ll"]]; out$SR_score <- b[["score"]]; out$SR_info <- b[["info"]] }
  out
}
task_fit <- function(tk) {
  v <- readRDS(tk$file); d <- GEN[[v$gen]](v$s, v$r, v$strength); X <- d$X; y <- d$y; par <- v$chosen
  S <- evaluate("S", par, X, y); H <- evaluate("H", par, X, y)
  dl <- delta(H, S)
  out <- data.frame(id = v$id, gen = v$gen, s = v$s, r = v$r, job = v$job, n = length(y), nG = H$nG, delta = dl[1], shift = dl[2], ll_HS = abs(H$ll - S$ll),
                    status = "ok", ref_eval = FALSE, HR_ll = NA_real_, HR_score = NA_real_, HR_info = NA_real_, SR_ll = NA_real_, SR_score = NA_real_,
                    SR_info = NA_real_, stringsAsFactors = FALSE)
  if (v$gen %in% c("F", "N")) { R <- evaluate("R", par, X, y); a <- cmpf(H, R); b <- cmpf(S, R); out$ref_eval <- TRUE
    out$HR_ll <- a[["ll"]]; out$HR_score <- a[["score"]]; out$HR_info <- a[["info"]]; out$SR_ll <- b[["ll"]]; out$SR_score <- b[["score"]]; out$SR_info <- b[["info"]] }
  out
}

if (part == "cases") {
  tasks <- expand.grid(s = 1:10, r = 1:10, shift = c("truth", "b0+2", "b0+5", "phi=-6", "phi=3"), stringsAsFactors = FALSE)
  tasks <- tasks[order(-(tasks$r <= 2), -tasks$s), ]; fun <- task_case
  if (!is.na(test)) { tasks <- expand.grid(s = c(1, 9), r = 50, shift = c("truth", "b0+5", "phi=-6"), stringsAsFactors = FALSE)
    FORCE_R <- TRUE }
} else {
  f <- c(list.files("results/raw/csda_p4_fits", "^main_[MF]_.*_hybrid\\.rds$", full.names = TRUE), list.files("results/raw/csda_p4_fits", "^fresh_N_.*_hybrid\\.rds$", full.names = TRUE))
  keep <- vapply(f, function(x) { v <- readRDS(x); isTRUE(v$ok) && is.numeric(v$chosen) && all(is.finite(v$chosen)) }, TRUE)
  tasks <- data.frame(file = f[keep], gen = sub("^(main|fresh)_([MFN])_.*$", "\\2", basename(f[keep])), stringsAsFactors = FALSE)
  tasks <- tasks[order(!tasks$gen %in% c("F", "N")), ]; fun <- task_fit
  cat(format(Sys.time()), "fits:", length(f), "hybrid fit files,", nrow(tasks), "with a finite chosen fit\n")
}
LOG <- function(...) cat(format(Sys.time()), ..., "\n")
LOG("Stage P3 data-set checks, part", part, ":", nrow(tasks), "tasks,", workers, "workers; region table", HASH)
res <- vector("list", nrow(tasks)); running <- list(); queue <- seq_len(nrow(tasks))
fail_row <- function(k, why) { tk <- tasks[k, , drop = FALSE]; d <- as.data.frame(tk, stringsAsFactors = FALSE); d$status <- why; d }
while (length(queue) || length(running)) {
  while (length(queue) && length(running) < workers) { k <- queue[1]; queue <- queue[-1]
    running[[as.character(k)]] <- list(job = mcparallel(fun(tasks[k, , drop = FALSE]), silent = TRUE), start = proc.time()[["elapsed"]]) }
  Sys.sleep(1)
  for (key in names(running)) { z <- running[[key]]; k <- as.integer(key); out <- mccollect(z$job, wait = FALSE)
    if (!is.null(out)) { v <- out[[1]]; res[[k]] <- if (is.data.frame(v)) v else fail_row(k, paste("error:", as.character(v))); running[[key]] <- NULL }
    else if (proc.time()[["elapsed"]] - z$start > LIMIT) { tools::pskill(z$job$pid, tools::SIGKILL); mccollect(z$job, wait = TRUE)
      res[[k]] <- fail_row(k, "time limit (2 h)"); running[[key]] <- NULL; LOG("task", k, "stopped at the 2-hour limit") } }
}
bindfill <- function(L) { nm <- unique(unlist(lapply(L, names)))
  do.call(rbind, lapply(L, function(d) { for (k in setdiff(nm, names(d))) d[[k]] <- NA; d[, nm] })) }
D <- bindfill(res)
write.csv(D, file.path(RES, sprintf("csda_p4_datasets_%s.csv", part)), row.names = FALSE)
f1 <- function(v) { v <- v[is.finite(v)]; if (length(v)) formatC(max(v), format = "e", digits = 1) else "-" }
ok <- D[D$status == "ok", ]
# P3-2 (b)
pd <- is.finite(ok$delta); passB <- all(ok$delta[pd] <= 1e-9) && nrow(ok) == nrow(D)
# P3-1 (a)
ra <- ok[ok$ref_eval %in% TRUE, ]
passRa <- function(x) nrow(x) > 0 && all(x$HR_ll <= 1e-10 & x$HR_score <= 1e-10 & x$HR_info <= 1e-10)
md <- c(sprintf("# Stage P3 data-set checks, part %s (notes/CSDA_PHASE1_SPEC.md, Stage P3)", part), "",
  sprintf("Region table hash %s. Tasks: %d; finished: %d; not finished: %d.", HASH, nrow(D), nrow(ok), nrow(D) - nrow(ok)), "",
  "## P3-2 (b): what the optimiser sees", "",
  sprintf("Cases evaluated: %d of %d (information positive definite as it is: %d; shifted as the solvers do: %d, largest mu %s of the largest diagonal entry; no shift found: %d). Largest |delta| = %s (threshold 1e-9): %s. Largest |ll_H - ll_S| = %s.",
          sum(pd), nrow(ok), sum(ok$shift %in% 0), sum(ok$shift > 0, na.rm = TRUE), f1(ok$shift), sum(!pd), f1(ok$delta), if (passB) "PASS" else "FAIL", f1(ok$ll_HS)), "")
if (part == "cases") {
  grpR <- D[D$r <= 2, ]; raR <- ra[ra$r <= 2, ]
  evalShare <- sum(grpR$status == "ok" & grpR$ref_eval %in% TRUE) / nrow(grpR)
  crv <- ok[ok$cr_eval %in% TRUE, ]; over <- crv[crv$d_cr > crv$cr_thr, ]
  failC <- over[!(over$ref_eval %in% TRUE) | !(over$HR_ll <= 1e-10), ]
  md <- c(md, "| case | cases | largest |delta| | shifted | not evaluated |", "|---|---|---|---|---|",
    vapply(unique(ok$case), function(cs) { x <- ok[ok$case == cs, ]; sprintf("| %s | %d | %s | %d | %d |", cs, nrow(x), f1(x$delta), sum(x$shift > 0, na.rm = TRUE), sum(!is.finite(x$delta))) }, ""), "",
    "## P3-1 (a): against the reference (cases with r = 1, 2)", "",
    sprintf("Evaluated: %d of %d (%.0f%%; at least 95%% required). Hybrid against the reference, largest: log-likelihood %s, score %s, information %s (threshold 1e-10). Series against the reference: %s, %s, %s. Verdict: %s.",
            nrow(raR), nrow(grpR), 100 * evalShare, f1(raR$HR_ll), f1(raR$HR_score), f1(raR$HR_info), f1(raR$SR_ll), f1(raR$SR_score), f1(raR$SR_info),
            if (evalShare >= 0.95 && passRa(raR)) "PASS" else "FAIL"), "",
    "| case | evaluated | hybrid: log-lik | score | information |", "|---|---|---|---|---|",
    vapply(unique(raR$case), function(cs) { x <- raR[raR$case == cs, ]; sprintf("| %s | %d | %s | %s | %s |", cs, nrow(x), f1(x$HR_ll), f1(x$HR_score), f1(x$HR_info)) }, ""), "",
    "## P3-1 (b): against COMPoissonReg::dzicmp (all 500 cases)", "",
    sprintf("Evaluable by COMPoissonReg: %d of %d (not evaluable: %d). Largest |ll_H - ll_COMPoissonReg| / (n x 1e-8) = %s. Beyond the threshold: %d; of these, the hybrid off the reference by more than 1e-10: %d. Verdict: %s.",
            nrow(crv), nrow(ok), nrow(ok) - nrow(crv), f1(crv$d_cr / crv$cr_thr), nrow(over), nrow(failC), if (nrow(failC) == 0) "PASS" else "FAIL"), "",
    "| case | evaluable | largest difference / threshold |", "|---|---|---|",
    vapply(unique(ok$case), function(cs) { x <- crv[crv$case == cs, ]; sprintf("| %s | %d of %d | %s |", cs, nrow(x), sum(ok$case == cs), f1(x$d_cr / x$cr_thr)) }, ""))
} else {
  F <- D[D$gen %in% c("F", "N"), ]; raF <- ra[ra$gen %in% c("F", "N"), ]; evalShare <- if (nrow(F)) sum(F$status == "ok" & F$ref_eval %in% TRUE) / nrow(F) else NA
  md <- c(md, "| data | job | fits | largest |delta| | shifted | not evaluated |", "|---|---|---|---|---|---|",
    unlist(lapply(c("M", "F", "N"), function(g) vapply(sort(unique(ok$job)), function(j) { x <- ok[ok$gen == g & ok$job == j, ]
      sprintf("| %s | %s | %d | %s | %d | %d |", g, j, nrow(x), f1(x$delta), sum(x$shift > 0, na.rm = TRUE), sum(!is.finite(x$delta))) }, ""))), "",
    "## P3-1 (a): against the reference (fits on data not used to build the hybrid: gens F and N)", "",
    sprintf("Evaluated: %d of %d (%.0f%%; at least 95%% required). Hybrid against the reference, largest: log-likelihood %s, score %s, information %s (threshold 1e-10). Series: %s, %s, %s. Verdict: %s.",
            nrow(raF), nrow(F), 100 * evalShare, f1(raF$HR_ll), f1(raF$HR_score), f1(raF$HR_info), f1(raF$SR_ll), f1(raF$SR_score), f1(raF$SR_info),
            if (isTRUE(evalShare >= 0.95) && passRa(raF)) "PASS" else "FAIL"))
}
if (nrow(ok) < nrow(D)) md <- c(md, "", "Not finished:", paste0("- task ", which(D$status != "ok"), ": ", D$status[D$status != "ok"]))
writeLines(md, file.path(RES, sprintf("csda_p4_datasets_%s.md", part))); LOG("wrote", file.path(RES, sprintf("csda_p4_datasets_%s.md", part))); cat(md, sep = "\n")
