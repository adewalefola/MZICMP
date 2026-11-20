# Amendment P4-1 (notes/CSDA_PHASE1_SPEC.md): the rerun of Stage P3-2 (a) and of the grid part of P3-1 (b) with the
# amended hybrid H' (code/src after the change). This file is code/scripts/check_p3_grid.R with three changes only:
# (1) the tie-break uses the log-density formed in 200 bits (cmp_mpfr_ref2), as the spec wrote, where the Stage P3 run
# formed it in double precision from the 200-bit log Z (an error of that script, recorded in the Stage P3 results);
# (2) the outputs are named csda_p4_*; (3) the titles. Points, thresholds and the rule are those of Stage P3.
# P3-2 (a): every edge between a G cell and a series cell of the frozen region table (cells sharing a side; and the
#   edge at log mean 18.125 on any row whose row rule differs from its last cell), five points per edge (ends and
#   quarter points). At each point, t from the series rate solve; G and the series at that (t, nu); the jump |G - S| in
#   logZ and logS (relative, absolute when |S| < 1), in t (|m_G - m_S| / V_S / max(|t|, 1)) and in the eight moments
#   (relative). Thresholds: 2e-12 (logZ, logS, t), 2e-9 (moments).
# P3-1 (b), grid part: COMPoissonReg 0.8.2 (truncate.tol = hybrid.tol = 1e-15, ymax = 1e7) at lambda = exp(t_H), t_H the
#   hybrid's rate solve, at the 3,441 cell centres and the P3-2 (a) points: ncmp (log) against the hybrid's logZ,
#   relative to max(1, |logZ|), threshold 1e-10; dcmp (log) at y = 0, the mode and mean + sd x (-2, -1, 1, 2) (rounded,
#   inside [0, ymax]) against the hybrid's log f(y), absolute, threshold 1e-8. A COMPoissonReg error or warning (e.g. no
#   bound within ymax) or a non-finite value: counted as not evaluable. Where a difference exceeds its threshold, the
#   MPFR reference decides: the point fails only if the hybrid misses its own target there (logZ relative to
#   max(1, |logZ|) 1e-12; log f(y) 1e-12 x max(1, |log f(y)|)). ecmp and vcmp: reported only.
# Usage, from the repository root: Rscript code/scripts/check_p4_grid.R [cores=12]
# Output: results/csda_p4_switch.md|.csv (P3-2 a), results/csda_p4_cmpreg_grid.md|.csv (P3-1 b, grid part)
suppressPackageStartupMessages({ library(MASS); library(parallel); library(COMPoissonReg) })
for (f in c("zicmp.R", "mzicmp.R", "mzicmp2.R", "p2_reference.R", "mzicmp2_hybrid.R", "p3_reference.R")) source(file.path("code/R", f))
args <- commandArgs(trailingOnly = TRUE); cores <- 12; test <- FALSE; OUTD <- "results"
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "cores") cores <- as.integer(kv[2])
  if (kv[1] == "test") { test <- TRUE; OUTD <- kv[2] } }   # test=<dir>: a few points only, outputs to <dir>
HASH <- hyb_load("results/csda_p2_regions.csv"); stopifnot(HASH == "ec4c52a7ae451675"); MS <- HYB$M
M <- HYB$M; lm <- HYB$lm0 + 0.25 * (seq_len(nrow(M)) - 1); ln <- HYB$ln0 + 0.25 * (seq_len(ncol(M)) - 1)
Q <- c("logZ", "logS", "m", "el", "V", "C", "W", "k3", "k21", "k12")
q5 <- c(-0.125, -0.0625, 0, 0.0625, 0.125)

# ---- edges ----
E <- list()
for (j in seq_along(ln)) for (i in seq_len(nrow(M) - 1)) if (M[i, j] != M[i + 1, j])
  E[[length(E) + 1]] <- data.frame(edge = sprintf("mu %.3f | nu %.2f", lm[i] + 0.125, ln[j]), logmu = lm[i] + 0.125, lognu = ln[j] + q5)
for (j in seq_len(ncol(M) - 1)) for (i in seq_along(lm)) if (M[i, j] != M[i, j + 1])
  E[[length(E) + 1]] <- data.frame(edge = sprintf("nu %.3f | mu %.2f", ln[j] + 0.125, lm[i]), logmu = lm[i] + q5, lognu = ln[j] + 0.125)
for (j in seq_along(ln)) if (M[nrow(M), j] != HYB$above[j])
  E[[length(E) + 1]] <- data.frame(edge = sprintf("mu 18.125 | nu %.2f", ln[j]), logmu = 18.125, lognu = ln[j] + q5)
EP <- unique(do.call(rbind, E)); EP$edge <- NULL; EP <- unique(EP)
nedge <- length(E)
if (test) EP <- EP[c(1, 2, nrow(EP)), ]
cat(format(Sys.time()), "P3-2 (a):", nedge, "edges,", nrow(EP), "distinct points; region table", HASH, "\n")

rel <- function(a, r, absbelow1) { d <- abs(a - r); if (absbelow1 && abs(r) < 1) d else d / abs(r) }
jump_one <- function(k) {
  mu <- exp(EP$logmu[k]); nu <- exp(EP$lognu[k]); HYB$M <- NULL
  t <- tryCatch(cmp_solve_t2(mu, nu)$t, error = function(e) NA_real_); t <- as.numeric(t)
  base <- data.frame(logmu = EP$logmu[k], lognu = EP$lognu[k], t = t)
  if (!is.finite(t)) return(cbind(base, status = "series rate solve failed"))
  S <- cmp_series_cpp(t, nu, numeric(0)); G <- cmp_gaunt_cpp(t, nu, numeric(0))
  if (S$err != 0) return(cbind(base, status = "series failed"))
  if (G$err != 0) return(cbind(base, status = "G failed (the series is used there)"))
  j <- sapply(Q, function(q) rel(G[[q]], S[[q]], q %in% c("logZ", "logS")))
  cbind(base, status = "ok", x = G$x, setNames(as.data.frame(t(j)), paste0("J_", Q)), J_t = abs(G$m - S$m) / S$V / max(abs(t), 1))
}
J <- do.call(rbind, lapply(mclapply(seq_len(nrow(EP)), jump_one, mc.cores = cores, mc.preschedule = FALSE), function(d) {
  for (k in c("x", paste0("J_", c(Q, "t")))) if (is.null(d[[k]])) d[[k]] <- NA_real_; d }))
write.csv(J, file.path(OUTD, "csda_p4_switch.csv"), row.names = FALSE)
ok <- J[J$status == "ok", ]; thr <- c(logZ = 2e-12, logS = 2e-12, t = 2e-12, m = 2e-9, el = 2e-9, V = 2e-9, C = 2e-9, W = 2e-9, k3 = 2e-9, k21 = 2e-9, k12 = 2e-9)
lines <- vapply(names(thr), function(q) { v <- ok[[paste0("J_", q)]]; w <- which.max(v)
  sprintf("| %s | %.1e | %.0e | %s | log mean %.4f, log nu %.4f |", q, max(v), thr[[q]], if (max(v) <= thr[[q]]) "yes" else "NO", ok$logmu[w], ok$lognu[w]) }, "")
passA <- nrow(ok) == nrow(J) && all(vapply(names(thr), function(q) max(ok[[paste0("J_", q)]]) <= thr[[q]], TRUE))
md <- c("# Amendment P4-1, rerun of Stage P3-2 (a) with H': the jump at the switch (notes/CSDA_PHASE1_SPEC.md)", "",
  sprintf("Region table hash %s. Edges between a G cell and a series cell: %d; points: %d; evaluated by both: %d.", HASH, nedge, nrow(J), nrow(ok)), "",
  sprintf("Verdict: %s (every point evaluated by both methods and every jump within its threshold).", if (passA) "PASS" else "FAIL"), "",
  "| quantity | largest jump | threshold | within | where |", "|---|---|---|---|---|", lines, "",
  if (nrow(ok) < nrow(J)) c("Not evaluated by both:", paste0("- log mean ", J$logmu[J$status != "ok"], ", log nu ", J$lognu[J$status != "ok"], ": ", J$status[J$status != "ok"])) else "All points evaluated by both methods.")
writeLines(md, file.path(OUTD, "csda_p4_switch.md")); cat(md, sep = "\n")

# ---- COMPoissonReg at the cell centres and the edge points ----
ctl <- get.control(truncate.tol = 1e-15, hybrid.tol = 1e-15, ymax = 1e7)
P <- rbind(data.frame(logmu = rep(lm, length(ln)), lognu = rep(ln, each = length(lm)), kind = "centre"), cbind(EP, kind = "edge"))
if (test) P <- P[c(1, 500, 1700, 3000, 3441, nrow(P)), ]
cr <- function(e) tryCatch(e, error = function(e) NA_real_, warning = function(w) NA_real_)
cmp_one <- function(k) {
  mu <- exp(P$logmu[k]); nu <- exp(P$lognu[k]); HYB$M <- MS
  base <- data.frame(logmu = P$logmu[k], lognu = P$lognu[k], kind = P$kind[k])
  tt <- tryCatch(cmp_solve_t2(mu, nu)$t, error = function(e) NULL)
  if (is.null(tt) || !is.finite(tt)) return(cbind(base, status = "hybrid rate solve failed"))
  g <- attr(tt, "useG"); H <- cmp_mom2(tt, nu); t <- as.numeric(tt); sd <- sqrt(H$V)
  ys <- unique(pmin(pmax(round(c(0, H$mode, H$m + sd * c(-2, -1, 1, 2))), 0), 1e7))
  tv <- rep(t, length(ys)); attr(tv, "useG") <- rep(g, length(ys)); lf <- cmp_mom2(tv, nu, ys)$lfy
  lam <- exp(t)
  nz <- cr(ncmp(lam, nu, log = TRUE, control = ctl)); ez <- cr(ecmp(lam, nu, control = ctl)); vz <- cr(vcmp(lam, nu, control = ctl))
  dz <- vapply(ys, function(y) cr(dcmp(y, lam, nu, log = TRUE, control = ctl)), 0)
  dZ <- abs(H$logZ - nz) / max(1, abs(H$logZ)); dD <- abs(lf - dz)
  out <- cbind(base, status = "ok", G = g, t = t, logZ = H$logZ, d_logZ = dZ, d_dens = if (all(is.finite(dD))) max(dD) else NA_real_,
               d_mean = abs(H$m / ez - 1), d_var = abs(H$V / vz - 1), cr_eval = is.finite(nz) && all(is.finite(dz)),
               ref_needed = FALSE, ref_logZ = NA_real_, ref_dens = NA_real_)
  if (isTRUE(out$cr_eval) && (dZ > 1e-10 || max(dD) > 1e-8)) {
    R2 <- tryCatch(cmp_mpfr_ref2(t, nu, ys), error = function(e) NULL)
    if (!is.null(R2)) { R <- R2$ref; lfR <- R2$lfy                  # the log-density formed in 200 bits
      out$ref_needed <- TRUE; out$ref_logZ <- abs(H$logZ - R[["logZ"]]) / max(1, abs(R[["logZ"]]))
      out$ref_dens <- max(abs(lf - lfR) / pmax(1, abs(lfR))) } else out$status <- "reference failed"
  }
  out
}
C <- do.call(rbind, lapply(mclapply(seq_len(nrow(P)), cmp_one, mc.cores = cores, mc.preschedule = FALSE), function(d) {
  for (k in c("G", "t", "logZ", "d_logZ", "d_dens", "d_mean", "d_var", "cr_eval", "ref_needed", "ref_logZ", "ref_dens")) if (is.null(d[[k]])) d[[k]] <- NA; d }))
write.csv(C, file.path(OUTD, "csda_p4_cmpreg_grid.csv"), row.names = FALSE)
ev <- C[C$status == "ok" & C$cr_eval %in% TRUE, ]
over <- ev[ev$d_logZ > 1e-10 | ev$d_dens > 1e-8, ]
fail <- over[!(over$ref_logZ <= 1e-12 & over$ref_dens <= 1e-12) | is.na(over$ref_logZ), ]
f1 <- function(v) if (length(v) && any(is.finite(v))) formatC(max(v, na.rm = TRUE), format = "e", digits = 1) else "-"
md2 <- c("# Amendment P4-1, rerun of Stage P3-1 (b), grid part, with H': the hybrid against COMPoissonReg 0.8.2 (notes/CSDA_PHASE1_SPEC.md)", "",
  sprintf("Points: %d (cell centres %d, switch-edge points %d); hybrid evaluated: %d; COMPoissonReg evaluable: %d (not evaluable: %d, mostly where it cannot bound the sum within ymax = 1e7).",
          nrow(C), sum(C$kind == "centre"), sum(C$kind == "edge"), sum(C$status == "ok"), nrow(ev), sum(C$status == "ok") - nrow(ev)), "",
  sprintf("Verdict: %s. Points beyond a threshold (logZ 1e-10, log-density 1e-8): %d; of these, the hybrid off its own target against the MPFR reference: %d.",
          if (nrow(fail) == 0 && all(C$status == "ok")) "PASS" else "FAIL", nrow(over), nrow(fail)), "",
  "| points | evaluable | largest logZ difference | largest log-density difference | largest mean difference (reported only) | largest variance difference (reported only) |", "|---|---|---|---|---|---|",
  vapply(list(list("all", ev), list("G used", ev[ev$G %in% TRUE, ]), list("series used", ev[ev$G %in% FALSE, ]), list("switch edges", ev[ev$kind == "edge", ])), function(z)
    sprintf("| %s | %d | %s | %s | %s | %s |", z[[1]], nrow(z[[2]]), f1(z[[2]]$d_logZ), f1(z[[2]]$d_dens), f1(z[[2]]$d_mean), f1(z[[2]]$d_var)), ""), "",
  sprintf("Not evaluable by COMPoissonReg, by log nu row: %s.", { tb <- table(round(C$lognu[C$status == "ok" & !(C$cr_eval %in% TRUE)], 3)); if (length(tb)) paste(sprintf("%s: %d", names(tb), as.integer(tb)), collapse = ", ") else "none" }),
  if (nrow(over)) c("", "Points beyond a threshold (with the hybrid's error against the reference):",
    sprintf("- log mean %.4f, log nu %.4f (%s): logZ %.1e, log-density %.1e; reference: logZ %.1e, log-density %.1e", over$logmu, over$lognu,
            ifelse(over$G, "G", "series"), over$d_logZ, over$d_dens, over$ref_logZ, over$ref_dens)) else character(0),
  if (any(C$status != "ok")) c("", "Not evaluated:", paste0("- log mean ", C$logmu[C$status != "ok"], ", log nu ", C$lognu[C$status != "ok"], ": ", C$status[C$status != "ok"])) else character(0))
writeLines(md2, file.path(OUTD, "csda_p4_cmpreg_grid.md")); cat(md2, sep = "\n")
