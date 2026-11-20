# Example: one data set of the simulation design (setting 1, slopes halved) fitted by group BAR with nu estimated,
# with the hybrid CMP evaluator. Usage, from the repository root: Rscript code/scripts/example_mzicmp_grbar.R
suppressPackageStartupMessages(library(MASS))
for (f in c("zicmp.R", "grbar.R", "cycbar.R", "grrso.R", "cycglasso.R", "mzicmp.R", "dgp_mzicmp.R", "mzicmp_methods.R", "mzicmp2.R",
            "dgp_mzicmp2.R", "mzicmp2_methods.R", "mzicmp2_free.R", "mzicmp2_gridstart.R", "mzicmp2_ridgefallback.R", "mzicmp2_hybrid.R",
            "mzicmp_fit.R")) source(file.path("code/R", f))
d <- mz2_generate(1, 1, "half")
fit <- mzicmp_grbar(d$X, d$y, MZ_GROUPS)
cat(sprintf("n = %d; groups selected: count {%s}, zero {%s}; nu-hat = %.3f (true %.1f); lambda index %d of 50; tau-hat at a bound: %s\n",
            length(d$y), paste(fit$groups$count, collapse = ","), paste(fit$groups$zero, collapse = ","), fit$nu, d$nu, fit$index, fit$at_bound))
