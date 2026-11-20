# Summary of Stage S1 (notes/CSDA_PHASE1_SPEC.md), written before any analysis output is read. Descriptive; oracle
# description (the truth only describes the choices; the oracle run also uses the true nu as the common nu).
# For each data set, common nu (primary: group BAR's phi-hat; oracle: true nu) and method (grBAR_free, gALasso_bar,
# gLasso_bar): the penalized choice (saved Part P path) and the refit choice (smallest refit BIC among the eligible
# supports of that path that have a refit; ties to the smaller k, then the larger lambda). Part under study: the count
# part (true groups 1, 2; wrong 3-5) in settings 3, 4, 7, 8; the zero part (true 6, 7; wrong 8-10) in setting 9.
# Classes (Amendment P-1 of notes/MZICMP2_SPEC.md): "both chosen"; "passed over, clean fit on the path"; "both only with
# a wrong group"; "not on the path". For the refit choice a support is on the path only if eligible and refitted.
# Usage, from the repository root: Rscript code/scripts/summarize_s1_refits.R [in=<dir>] [out=<prefix>]
# Output: results/csda_s1_refits.md, .csv (data set x nu x method), _supports.csv (data set x nu x support)
args <- commandArgs(trailingOnly = TRUE); IN <- "results/raw/csda_s1_refits"; OUTP <- "results/csda_s1_refits"
for (a in args) { kv <- strsplit(a, "=")[[1]]; if (kv[1] == "in") IN <- kv[2]; if (kv[1] == "out") OUTP <- kv[2] }
JOBS <- c("grBAR_free", "gALasso_bar", "gLasso_bar"); LAB <- c(grBAR_free = "group BAR", gALasso_bar = "adaptive group lasso", gLasso_bar = "group lasso")
grp <- function(key) if (is.na(key) || !nzchar(key)) integer(0) else as.integer(strsplit(key, ",")[[1]])
mcc5 <- function(sel, act) { tru <- 1:5 %in% act; pr <- 1:5 %in% sel; TP <- sum(pr & tru); FP <- sum(pr & !tru); TN <- sum(!pr & !tru); FN <- sum(!pr & tru)
  den <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN)); if (den > 0) (TP * TN - FP * FN) / den else 0 }
part_of <- function(s) if (s == 9) list(name = "zero", true = c(6, 7), wrong = 8:10, other_wrong = 3:5) else list(name = "count", true = c(1, 2), wrong = 3:5, other_wrong = 8:10)
ntrue <- function(key, P) sum(P$true %in% grp(key))
is_clean <- function(key, P) ntrue(key, P) == 2 && !any(P$wrong %in% grp(key))
is_one <- function(key, P) ntrue(key, P) == 1 && !any(P$wrong %in% grp(key))
klass <- function(chosen, keys, P) {
  if (is.na(chosen)) return(NA_character_)
  if (ntrue(chosen, P) == 2) return("both chosen")
  if (any(vapply(keys, is_clean, TRUE, P = P))) return("passed over, clean fit on the path")
  if (any(vapply(keys, function(k) ntrue(k, P) == 2, TRUE))) return("both only with a wrong group")
  "not on the path" }
measures <- function(key, P) { g <- grp(key); if (is.na(key)) return(c(part_mcc = NA, count_mcc = NA, zero_mcc = NA, mcc = NA, n_true = NA, wrong_part = NA, wrong_other = NA, no_zero = NA))
  cm <- mcc5(g[g <= 5], 1:2); zm <- mcc5(g[g > 5] - 5, 1:2)
  c(part_mcc = if (P$name == "count") cm else zm, count_mcc = cm, zero_mcc = zm, mcc = (cm + zm) / 2, n_true = ntrue(key, P),
    wrong_part = any(P$wrong %in% g), wrong_other = any(P$other_wrong %in% g), no_zero = !any(g > 5)) }
K <- function(k) paste0("k:", k)
first_index <- function(path, key) { i <- which(path$key == key); if (length(i)) min(i) else NA_integer_ }

f <- list.files(IN, "^s\\d+_r\\d+\\.rds$", full.names = TRUE); V <- lapply(f, readRDS)
okv <- vapply(V, function(v) isTRUE(v$ok), TRUE)
rows <- list(); sup <- list(); steps <- list(); empt <- list()
for (v in V[okv]) { P <- part_of(v$s); S <- v$supports; S$s <- v$s; S$r <- v$r; sup[[length(sup) + 1]] <- S
  for (nk in unique(S$nu_kind)) { Sn <- S[S$nu_kind == nk, ]; rb <- setNames(Sn$bic, K(Sn$key)); rk <- setNames(Sn$k, K(Sn$key)); rl <- setNames(Sn$ll, K(Sn$key))   # K(): the empty support's key "" cannot be a name
    for (j in JOBS) { pj <- v$paths[[j]]; if (!isTRUE(pj$ok)) { rows[[length(rows) + 1]] <- data.frame(s = v$s, r = v$r, nu_kind = nk, job = j, ok = FALSE, why = as.character(pj$why), stringsAsFactors = FALSE); next }
      el <- pj$eligible; elr <- el[el %in% Sn$key[Sn$refit]]
      cand <- elr; ch_r <- NA_character_
      if (length(cand)) { o <- order(rb[K(cand)], rk[K(cand)], vapply(cand, first_index, 0L, path = pj$path)); ch_r <- cand[o[1]] }
      mp <- measures(pj$key, P); mr <- measures(ch_r, P)
      rows[[length(rows) + 1]] <- data.frame(s = v$s, r = v$r, part = P$name, nu_kind = nk, phi_c = Sn$phi_c[1], job = j, ok = TRUE, why = NA_character_,
        eligible = length(el), eligible_refit = length(elr), pen_key = pj$key, refit_key = ch_r, same_choice = identical(pj$key, ch_r),
        pen_class = klass(pj$key, el, P), refit_class = klass(ch_r, elr, P),
        pen_part_mcc = mp[["part_mcc"]], refit_part_mcc = mr[["part_mcc"]], pen_mcc = mp[["mcc"]], refit_mcc = mr[["mcc"]],
        pen_count_mcc = mp[["count_mcc"]], refit_count_mcc = mr[["count_mcc"]], pen_zero_mcc = mp[["zero_mcc"]], refit_zero_mcc = mr[["zero_mcc"]],
        pen_n_true = mp[["n_true"]], refit_n_true = mr[["n_true"]], pen_wrong_part = mp[["wrong_part"]], refit_wrong_part = mr[["wrong_part"]],
        pen_wrong_other = mp[["wrong_other"]], refit_wrong_other = mr[["wrong_other"]], pen_no_zero = mp[["no_zero"]], refit_no_zero = mr[["no_zero"]],
        stringsAsFactors = FALSE)
      # the one-group step on the refits (Amendment P-2 recomputed): best clean against best one-group support on this path
      cl <- elr[vapply(elr, is_clean, TRUE, P = P)]; on <- elr[vapply(elr, is_one, TRUE, P = P)]
      if (length(cl) && length(on)) { bc <- cl[order(rb[K(cl)], rk[K(cl)])[1]]; bo <- on[order(rb[K(on)], rk[K(on)])[1]]; n <- v$n
        steps[[length(steps) + 1]] <- data.frame(s = v$s, r = v$r, part = P$name, nu_kind = nk, job = j, clean = bc, one = bo,
          d_m2ll = -2 * rl[[K(bc)]] + 2 * rl[[K(bo)]], d_pen = log(n) * (rk[[K(bc)]] - rk[[K(bo)]]), d_bic = rb[[K(bc)]] - rb[[K(bo)]], stringsAsFactors = FALSE) }
      # the empty zero parts (settings 3, 4, 7, 8): penalized choice with no zero group
      if (v$s %in% c(3, 4, 7, 8) && !any(grp(pj$key) > 5)) { n <- v$n; pp <- pj$path; elz <- el[vapply(el, function(k) any(grp(k) > 5), TRUE)]
        bp <- setNames(pp$bic, pp$key); kp <- setNames(pp$k, pp$key)
        z <- data.frame(s = v$s, r = v$r, nu_kind = nk, job = j, chosen = pj$key, zero_on_path = length(elz) > 0, best_zero = NA_character_,
                        pen_d_m2ll = NA_real_, pen_d_pen = NA_real_, pen_d_bic = NA_real_, refit_d_m2ll = NA_real_, refit_d_bic = NA_real_,
                        first_zero_index = { i <- which(vapply(pp$key, function(k) any(grp(k) > 5), TRUE)); if (length(i)) min(i) else NA_integer_ }, stringsAsFactors = FALSE)
        if (length(elz)) { pb <- vapply(elz, function(k) min(pp$bic[pp$key == k & pp$converged & pp$finite & is.finite(pp$bic)]), 0); bz <- elz[order(pb, vapply(elz, function(k) length(grp(k)), 0L))[1]]
          ib <- which(pp$key == bz & pp$converged & pp$finite & is.finite(pp$bic)); ib <- ib[which.min(pp$bic[ib])]; ic <- pj$index
          z$best_zero <- bz; z$pen_d_bic <- pp$bic[ib] - pp$bic[ic]; z$pen_d_pen <- log(n) * (pp$k[ib] - pp$k[ic]); z$pen_d_m2ll <- z$pen_d_bic - z$pen_d_pen
          if (K(bz) %in% names(rb) && K(pj$key) %in% names(rb) && is.finite(rb[[K(bz)]]) && is.finite(rb[[K(pj$key)]])) { z$refit_d_bic <- rb[[K(bz)]] - rb[[K(pj$key)]]; z$refit_d_m2ll <- -2 * rl[[K(bz)]] + 2 * rl[[K(pj$key)]] } }
        empt[[length(empt) + 1]] <- z } } } }
bindfill <- function(L) { if (!length(L)) return(NULL); nm <- unique(unlist(lapply(L, names)))
  do.call(rbind, lapply(L, function(d) { for (k in setdiff(nm, names(d))) d[[k]] <- NA; d[, nm] })) }
D <- bindfill(rows); SUP <- bindfill(sup); ST <- bindfill(steps); EM <- bindfill(empt)
write.csv(D, paste0(OUTP, ".csv"), row.names = FALSE); write.csv(SUP, paste0(OUTP, "_supports.csv"), row.names = FALSE)
write.csv(ST, paste0(OUTP, "_steps.csv"), row.names = FALSE); write.csv(EM, paste0(OUTP, "_emptyzero.csv"), row.names = FALSE)

pc <- function(x) if (length(x)) sprintf("%.2f", mean(x)) else "-"
q3 <- function(x) { x <- x[is.finite(x)]; if (length(x)) sprintf("%.1f [%.1f, %.1f]", median(x), quantile(x, 0.25), quantile(x, 0.75)) else "-" }
CL <- c("both chosen", "passed over, clean fit on the path", "both only with a wrong group", "not on the path")
md <- c("# Stage S1: unpenalized refits at a common nu (notes/CSDA_PHASE1_SPEC.md; descriptive, oracle description)", "",
  sprintf("Data sets read: %d of %d files (evaluator %s; region table %s). Not finished: %s.", sum(okv), length(V),
          paste(unique(vapply(V, function(v) as.character(v$evaluator), "")), collapse = ", "), paste(unique(vapply(V, function(v) as.character(v$region_hash), "")), collapse = ", "),
          if (any(!okv)) paste(vapply(V[!okv], function(v) sprintf("s%d r%d (%s)", v$s, v$r, v$why), ""), collapse = "; ") else "none"), "",
  sprintf("Supports refitted: %d (data set x common nu x support); with a refit: %d; winning start S1 %d, S2 %d, S3 %d.",
          nrow(SUP), sum(SUP$refit), sum(SUP$start %in% "S1"), sum(SUP$start %in% "S2"), sum(SUP$start %in% "S3")), "")
for (nk in c("primary", "oracle")) { X <- D[D$ok & D$nu_kind == nk, ]; if (!nrow(X)) next
  md <- c(md, sprintf("## Common nu: %s", if (nk == "primary") "group BAR's phi-hat (primary)" else "the true nu (oracle)"), "",
    "| setting | method | data sets | same choice | both true groups, penalized | both, refit | part MCC, penalized | part MCC, refit | overall MCC, penalized | overall MCC, refit | no zero group, penalized | no zero group, refit |",
    "|---|---|---|---|---|---|---|---|---|---|---|---|")
  for (s in sort(unique(X$s))) for (j in JOBS) { x <- X[X$s == s & X$job == j, ]; if (!nrow(x)) next
    md <- c(md, sprintf("| %d | %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s |", s, LAB[[j]], nrow(x), pc(x$same_choice), pc(x$pen_n_true == 2), pc(x$refit_n_true %in% 2),
      pc(x$pen_part_mcc), pc(x$refit_part_mcc[is.finite(x$refit_part_mcc)]), pc(x$pen_mcc), pc(x$refit_mcc[is.finite(x$refit_mcc)]), pc(x$pen_no_zero == 1), pc(x$refit_no_zero %in% 1))) }
  md <- c(md, "", "Classes, penalized choice (rows) against refit choice (columns), count part (settings 3, 4, 7, 8) and zero part (setting 9):", "")
  for (pt in c("count", "zero")) for (j in JOBS) { x <- X[X$part == pt & X$job == j, ]; if (!nrow(x)) next
    tb <- table(factor(x$pen_class, CL), factor(x$refit_class, CL), useNA = "ifany")
    md <- c(md, sprintf("%s part, %s:", pt, LAB[[j]]), "", paste0("| penalized \\ refit | ", paste(colnames(tb), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(tb) + 1)),
            vapply(seq_len(nrow(tb)), function(i) paste0("| ", rownames(tb)[i], " | ", paste(tb[i, ], collapse = " | "), " |"), ""), "") }
  y <- ST[ST$nu_kind == nk, ]
  md <- c(md, "The one-group step on the refits (best clean support against the best one-group support on the same path; median [quartiles]; clean minus one-group):", "",
    "| part | method | data sets | change in -2 loglik | change in log(n) k | refit BIC difference | clean preferred |", "|---|---|---|---|---|---|---|",
    unlist(lapply(c("count", "zero"), function(pt) vapply(JOBS, function(j) { z <- y[y$part == pt & y$job == j, ]
      sprintf("| %s | %s | %d | %s | %s | %s | %s |", pt, LAB[[j]], nrow(z), q3(z$d_m2ll), q3(z$d_pen), q3(z$d_bic), pc(z$d_bic < 0)) }, ""))), "")
  # the same data sets: both paths hold a clean and a one-group support
  pairs <- unlist(lapply(c("gALasso_bar", "gLasso_bar"), function(j2) vapply(c("count", "zero"), function(pt) {
    a <- y[y$part == pt & y$job == "grBAR_free", ]; b <- y[y$part == pt & y$job == j2, ]; m <- merge(a, b, by = c("s", "r"))
    xa <- X[X$job == "grBAR_free", ]; xb <- X[X$job == j2, ]; mm <- merge(merge(m[, c("s", "r")], xa[, c("s", "r", "refit_key", "refit_n_true", "pen_n_true")], by = c("s", "r")),
                                                                        xb[, c("s", "r", "refit_key", "refit_n_true", "pen_n_true")], by = c("s", "r"), suffixes = c("_bar", "_las"))
    sprintf("| %s | group BAR against %s | %d | %s | %s | %s | %s | %s |", pt, LAB[[j2]], nrow(mm), pc(mm$refit_key_bar == mm$refit_key_las),
            pc(mm$pen_n_true_bar == 2), pc(mm$pen_n_true_las == 2), pc(mm$refit_n_true_bar %in% 2), pc(mm$refit_n_true_las %in% 2)) }, "")))
  md <- c(md, "Data sets where both paths hold a clean and a one-group support with a refit:", "",
    "| part | pair | data sets | same refit choice | group BAR keeps both, penalized | the lasso keeps both, penalized | group BAR keeps both, refit | the lasso keeps both, refit |",
    "|---|---|---|---|---|---|---|---|", pairs, "")
  e <- EM[EM$nu_kind == nk, ]
  if (!is.null(e) && nrow(e)) md <- c(md, "Penalized choices with no zero group (settings 3, 4, 7, 8): is a support with a zero group on the path, and what does it cost (best such support minus the chosen one)?", "",
    "| setting | method | data sets with no zero group | zero group on the path (eligible) | penalized: change in -2 loglik | change in log(n) k | BIC difference | refit: change in -2 loglik | refit BIC difference | first lambda index with a zero group, when none is eligible |",
    "|---|---|---|---|---|---|---|---|---|---|",
    unlist(lapply(sort(unique(e$s)), function(s) vapply(JOBS, function(j) { z <- e[e$s == s & e$job == j, ]
      sprintf("| %d | %s | %d | %d | %s | %s | %s | %s | %s | %s |", s, LAB[[j]], nrow(z), sum(z$zero_on_path), q3(z$pen_d_m2ll), q3(z$pen_d_pen), q3(z$pen_d_bic),
              q3(z$refit_d_m2ll), q3(z$refit_d_bic), q3(z$first_zero_index[!z$zero_on_path])) }, ""))), "") }
nore <- if (!is.null(SUP)) SUP[!SUP$refit, ] else NULL
md <- c(md, "## Supports with no refit", "", if (!is.null(nore) && nrow(nore)) sprintf("%d of %d (no start converged); by size k: %s.", nrow(nore), nrow(SUP),
  paste(sprintf("%s: %d", names(table(nore$k)), as.integer(table(nore$k))), collapse = ", ")) else "None.", "")
writeLines(md, paste0(OUTP, ".md")); cat(md, sep = "\n")
