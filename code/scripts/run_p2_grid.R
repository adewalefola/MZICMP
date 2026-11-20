# Stage P2 grid check (notes/CSDA_PHASE1_SPEC.md, Amendment P2-1). Points: the 93 x 37 cell centres (log mean -5..18,
# log nu -6..3, step 0.25), the 94 x 38 cell corners (centres -/+ 0.125), and extra points at log mean 19, 20, 22 on
# every nu row. At each point t is the series rate solve; the MPFR reference (R), the series (S) and the Gaunt
# expansion (G, K = 7) are evaluated at that (t, nu). Relative errors of logZ and logS (absolute when the reference is
# below 1), of the moments, and of t (|m - m_R| / V_R / max(|t|, 1)). Cost of S and G in microseconds per observation
# and evaluation (repeated calls until at least 0.02 s). One file per nu value (resumable).
# Usage, from the repository root: Rscript code/scripts/run_p2_grid.R [cores=12] [mode=run|repair]
#   repair: recompute, in the saved rows, only the points whose rate solve failed
suppressPackageStartupMessages({ library(MASS); library(parallel) })
for (f in c("zicmp.R", "mzicmp.R", "mzicmp2.R", "p2_reference.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); cores <- 12; mode <- "run"
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "cores") cores <- as.integer(kv[2]); if (kv[1] == "mode") mode <- kv[2] }
OUT <- "results/raw/csda_p2_grid"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
lmC <- seq(-5, 18, by = 0.25); lnC <- seq(-6, 3, by = 0.25)
pts <- rbind(expand.grid(logmu = lmC, lognu = lnC, kind = "centre", stringsAsFactors = FALSE),
             expand.grid(logmu = c(lmC - 0.125, 18.125), lognu = c(lnC - 0.125, 3.125), kind = "corner", stringsAsFactors = FALSE),
             expand.grid(logmu = c(19, 20, 22), lognu = lnC, kind = "beyond", stringsAsFactors = FALSE))
Q <- c("logZ", "logS", "m", "el", "V", "C", "W", "k3", "k21", "k12")
# start from the leading terms of the expansion (as code/R/mzicmp2_hybrid.R); corrected 2026-11-18: cmp_t_start's geometric
# start for nu < 0.05 lies outside G's domain (mode >= 1), so the first run left those points without a t
solve_G <- function(mu, nu) { t <- nu * log(max(mu + (nu - 1) / (2 * nu), mu / 2))
  for (it in 1:100) { G <- cmp_gaunt_cpp(t, nu, numeric(0)); if (G$err != 0 || !is.finite(G$m) || G$m <= 0) return(NA_real_)
    e <- log(G$m) - log(mu); if (abs(e) < 1e-14) return(t); t <- t - e * G$m / G$V }
  NA_real_ }
bindfill <- function(L) { nm <- unique(unlist(lapply(L, names)))
  do.call(rbind, lapply(L, function(d) { for (k in setdiff(nm, names(d))) d[[k]] <- NA; d[, nm] })) }
relerr <- function(a, r, absbelow1) { d <- abs(a - r); if (absbelow1 && abs(r) < 1) d else d / abs(r) }
cost <- function(fun, t, nu) { k <- 1; repeat { tv <- rep(t, k); s <- proc.time()[["elapsed"]]; fun(tv, nu, numeric(0)); e <- proc.time()[["elapsed"]] - s
  if (e >= 0.02 || k >= 2^16) return(1e6 * e / k); k <- k * 4 } }
one <- function(p) {
  mu <- exp(p$logmu); nu <- exp(p$lognu)
  base <- data.frame(logmu = p$logmu, lognu = p$lognu, kind = p$kind, stringsAsFactors = FALSE)
  t <- tryCatch({ z <- cmp_solve_t2(mu, nu); if (is.list(z)) z$t else z }, error = function(e) NA_real_); tsrc <- "series"
  if (!is.finite(t)) { t <- solve_G(mu, nu); tsrc <- "t from G" }      # Addendum to P2-1
  if (!is.finite(t)) return(cbind(base, t = NA_real_, status = "rate solve failed"))
  R <- tryCatch(cmp_mpfr_ref(t, nu), error = function(e) NULL)
  if (is.null(R)) return(cbind(base, t = t, status = "reference failed", tsrc = tsrc))
  S <- cmp_series_cpp(t, nu, numeric(0)); G <- cmp_gaunt_cpp(t, nu, numeric(0))
  eS <- sapply(Q, function(q) relerr(S[[q]], R[[q]], q %in% c("logZ", "logS")))
  eG <- sapply(Q, function(q) relerr(G[[q]], R[[q]], q %in% c("logZ", "logS")))
  tS <- abs(S$m - R[["m"]]) / R[["V"]] / max(abs(t), 1); tG <- abs(G$m - R[["m"]]) / R[["V"]] / max(abs(t), 1)
  if (S$err != 0) { for (q in Q) eS[[q]] <- NA_real_; tS <- NA_real_ }
  cS <- if (S$err == 0) cost(cmp_series_cpp, t, nu) else NA_real_; cG <- if (G$err == 0) cost(cmp_gaunt_cpp, t, nu) else NA_real_
  cbind(base, t = t, status = "ok", tsrc = tsrc, x = G$x, window_S = S$b - S$a + 1, window_R = R[["window"]], errS = S$err, errG = G$err,
        setNames(as.data.frame(t(eS)), paste0("S_", Q)), S_t = tS, setNames(as.data.frame(t(eG)), paste0("G_", Q)), G_t = tG,
        us_S = cS, us_G = cG)
}
if (mode == "repair") {
  fs <- list.files(OUT, "^nu_.*\\.rds$", full.names = TRUE)
  fix <- Filter(function(f) any(readRDS(f)$status %in% "rate solve failed"), fs)
  cat(format(Sys.time()), "repair:", length(fix), "rows with failed rate solves\n")
  invisible(mclapply(fix, function(f) { d <- readRDS(f); i <- which(d$status %in% "rate solve failed")
    new <- bindfill(c(list(d[-i, ]), lapply(i, function(k) one(d[k, c("logmu", "lognu", "kind")]))))
    new <- new[order(-new$logmu, new$kind), ]; saveRDS(new, f)
    cat(format(Sys.time()), basename(f), ":", length(i), "points recomputed:", paste(new$status[new$logmu %in% d$logmu[i] & new$kind %in% d$kind[i]], collapse = ", "), "\n") },
    mc.cores = cores, mc.preschedule = FALSE))
  cat(format(Sys.time()), "repair finished\n"); quit(save = "no")
}
rows <- split(pts, pts$lognu)
todo <- names(rows)[!file.exists(file.path(OUT, sprintf("nu_%+.3f.rds", as.numeric(names(rows)))))]
cat(format(Sys.time()), "Stage P2 grid:", nrow(pts), "points,", length(rows), "nu values,", length(todo), "to run,", cores, "cores\n")
invisible(mclapply(todo, function(k) { s <- proc.time()[["elapsed"]]; P <- rows[[k]]
  P <- P[order(-P$logmu), ]                                  # widest first
  res <- bindfill(lapply(seq_len(nrow(P)), function(i) one(P[i, ])))
  saveRDS(res, file.path(OUT, sprintf("nu_%+.3f.rds", as.numeric(k))))
  cat(format(Sys.time()), sprintf("log nu %+.3f: %d points in %.0f s\n", as.numeric(k), nrow(P), proc.time()[["elapsed"]] - s)) },
  mc.cores = cores, mc.preschedule = FALSE))
cat(format(Sys.time()), "finished\n")
