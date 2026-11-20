# Summary of the Stage P2 grid check and the choice rule (notes/CSDA_PHASE1_SPEC.md, Amendment P2-1; plan Section 4).
# A point passes for G if G returned values and: logZ and logS errors <= 1e-12 (relative; absolute below 1), the t
# error <= 1e-12, and every moment (m, el, V, C, W, k3, k21, k12) <= 1e-9 relative. A cell is G-good if its centre
# and four corners pass; G is used in a cell only if the cell and all its neighbours (up to 8) are G-good.
# Above log mean 18, G is used on a nu row only if the cell at log mean 18 uses G and the extra points 19, 20, 22 of
# that row pass. The same targets are applied to the series (S) as a report on the incumbent.
# Usage, from the repository root: Rscript code/scripts/summarize_p2_grid.R
# Output: results/csda_p2_regions.csv (one row per cell), results/csda_p2_grid.md, results/csda_p2_grid_points.csv
Q12 <- c("logZ", "logS"); Q9 <- c("m", "el", "V", "C", "W", "k3", "k21", "k12")
f <- list.files("results/raw/csda_p2_grid", "^nu_.*\\.rds$", full.names = TRUE)
nm <- unique(unlist(lapply(f, function(x) names(readRDS(x)))))
D <- do.call(rbind, lapply(f, function(x) { d <- readRDS(x); for (k in setdiff(nm, names(d))) d[[k]] <- NA; d[, nm] }))
D$key <- sprintf("%.3f_%.3f", D$logmu, D$lognu)
pass <- function(pfx) { ok <- D$status %in% "ok"
  for (q in Q12) ok <- ok & is.finite(D[[paste0(pfx, "_", q)]]) & D[[paste0(pfx, "_", q)]] <= 1e-12
  ok <- ok & is.finite(D[[paste0(pfx, "_t")]]) & D[[paste0(pfx, "_t")]] <= 1e-12
  for (q in Q9) ok <- ok & is.finite(D[[paste0(pfx, "_", q)]]) & D[[paste0(pfx, "_", q)]] <= 1e-9
  ok }
D$G_pass <- pass("G"); D$S_pass <- pass("S")
write.csv(D, "results/csda_p2_grid_points.csv", row.names = FALSE)
lmC <- seq(-5, 18, by = 0.25); lnC <- seq(-6, 3, by = 0.25)
P <- setNames(D$G_pass, D$key); PS <- setNames(D$S_pass, D$key)
pt <- function(a, b) sprintf("%.3f_%.3f", a, b)
cellpts <- function(a, b) c(pt(a, b), pt(a - 0.125, b - 0.125), pt(a - 0.125, b + 0.125), pt(a + 0.125, b - 0.125), pt(a + 0.125, b + 0.125))
C <- expand.grid(logmu = lmC, lognu = lnC)
C$n_points <- vapply(seq_len(nrow(C)), function(i) sum(cellpts(C$logmu[i], C$lognu[i]) %in% names(P)), 0L)
C$G_good <- vapply(seq_len(nrow(C)), function(i) { k <- cellpts(C$logmu[i], C$lognu[i]); all(k %in% names(P)) && all(P[k]) }, TRUE)
C$S_good <- vapply(seq_len(nrow(C)), function(i) { k <- cellpts(C$logmu[i], C$lognu[i]); all(k %in% names(PS)) && all(PS[k]) }, TRUE)
gg <- setNames(C$G_good, pt(C$logmu, C$lognu))
C$method <- vapply(seq_len(nrow(C)), function(i) { a <- C$logmu[i]; b <- C$lognu[i]
  nb <- expand.grid(da = c(-0.25, 0, 0.25), db = c(-0.25, 0, 0.25)); k <- pt(a + nb$da, b + nb$db); k <- k[k %in% names(gg)]
  if (all(gg[k])) "G" else "S" }, "")
cen <- D[D$kind == "centre", c("logmu", "lognu", "x", "window_S", "us_S", "us_G")]
C <- merge(C, cen, by = c("logmu", "lognu"), all.x = TRUE); C <- C[order(C$lognu, C$logmu), ]
# beyond the grid
B <- D[D$kind == "beyond", ]
rowsB <- do.call(rbind, lapply(lnC, function(b) { e <- B[abs(B$lognu - b) < 1e-9, ]
  data.frame(lognu = b, cell18 = C$method[abs(C$logmu - 18) < 1e-9 & abs(C$lognu - b) < 1e-9], extra_pass = nrow(e) == 3 && all(e$G_pass),
             t_from_G = sum(e$tsrc %in% "t from G")) }))
rowsB$above18 <- ifelse(rowsB$cell18 == "G" & rowsB$extra_pass, "G", "S")
C$above18_rule <- rowsB$above18[match(C$lognu, rowsB$lognu)]
write.csv(C, "results/csda_p2_regions.csv", row.names = FALSE)
# summaries
f2 <- function(v) formatC(v, format = "e", digits = 1)
q <- function(v) { v <- v[is.finite(v)]; if (length(v)) sprintf("%.1f [%.1f, %.1f]", median(v), quantile(v, 0.25), quantile(v, 0.75)) else "-" }
nG <- sum(C$method == "G"); w4 <- !is.na(C$window_S) & C$window_S > 1e4; w5 <- !is.na(C$window_S) & C$window_S > 1e5
# per row: the G cells as a range of log mean (and whether contiguous)
per_row <- do.call(rbind, lapply(lnC, function(b) { r <- C[abs(C$lognu - b) < 1e-9, ]; g <- r$logmu[r$method == "G"]
  data.frame(lognu = b, G_from = if (length(g)) min(g) else NA, G_to = if (length(g)) max(g) else NA,
             contiguous = !length(g) || all(diff(sort(g)) == 0.25), cells = length(g)) }))
worstS <- sapply(c(Q12, "t", Q9), function(k) max(D[[paste0("S_", k)]], na.rm = TRUE))
md <- c("# Stage P2 grid check: accuracy of G and S, and the regions (notes/CSDA_PHASE1_SPEC.md, Amendment P2-1)", "",
  sprintf("Points: %d (status ok %d; t from G %d). Cells: %d, all with 5 points: %s.", nrow(D), sum(D$status == "ok"), sum(D$tsrc %in% "t from G"), nrow(C), all(C$n_points == 5)), "",
  sprintf("Points passing every target: G %d, S %d (of %d with S evaluated). Cells G-good: %d; cells using G after the neighbour rule: %d of %d.",
          sum(D$G_pass), sum(D$S_pass), sum(!is.na(D$S_logZ)), sum(C$G_good), nG, nrow(C)), "",
  sprintf("Largest S error over all points (logZ, logS, t, m, el, V, C, W, k3, k21, k12): %s.", paste(f2(worstS), collapse = ", ")), "",
  sprintf("Cells with series windows above 1e4 terms: %d, of which G is used in %d; above 1e5: %d, G in %d.", sum(w4), sum(w4 & C$method == "G"), sum(w5), sum(w5 & C$method == "G")), "",
  sprintf("Cost per observation and evaluation at the cell centres (microseconds; median [quartiles]): S %s; G %s; in the G cells, S %s against G %s.",
          q(C$us_S), q(C$us_G[is.finite(C$us_G)]), q(C$us_S[C$method == "G"]), q(C$us_G[C$method == "G"])), "",
  "## G cells by nu row", "", "| log nu | G from log mean | to | contiguous | cells | above 18 (rule) | extra points pass | t from G |", "|---|---|---|---|---|---|---|---|",
  sprintf("| %.2f | %s | %s | %s | %d | %s | %s | %d |", per_row$lognu, ifelse(is.na(per_row$G_from), "-", sprintf("%.2f", per_row$G_from)),
          ifelse(is.na(per_row$G_to), "-", sprintf("%.2f", per_row$G_to)), per_row$contiguous, per_row$cells, rowsB$above18, rowsB$extra_pass, rowsB$t_from_G))
writeLines(md, "results/csda_p2_grid.md"); cat("Wrote results/csda_p2_grid.md, csda_p2_regions.csv, csda_p2_grid_points.csv\n")
