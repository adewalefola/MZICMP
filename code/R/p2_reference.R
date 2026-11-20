# Stage P2 (notes/CSDA_PHASE1_SPEC.md, Amendment P2-1): builds method G (code/src/cmp_gaunt.cpp) and the MPFR reference
# (code/src/cmp_mpfr_ref.cpp). The reference needs the MPFR and GMP development headers (e.g. Ubuntu libmpfr-dev and
# libgmp-dev); if they are not in the system paths, set MPFR_ROOT to the directory that holds their include/ and lib/.
Rcpp::sourceCpp("code/src/cmp_gaunt.cpp", cacheDir = "code/src/.build")
local({
  D <- Sys.getenv("MPFR_ROOT")                     # MPFR and GMP headers: the system ones unless MPFR_ROOT is set
  old <- Sys.getenv(c("PKG_CPPFLAGS", "PKG_LIBS"))
  if (nzchar(D)) Sys.setenv(PKG_CPPFLAGS = sprintf("-I%s/include -I%s/include/x86_64-linux-gnu", D, D),
                            PKG_LIBS = sprintf("-L%s/lib/x86_64-linux-gnu -lmpfr -lgmp", D)) else Sys.setenv(PKG_LIBS = "-lmpfr -lgmp")
  on.exit(do.call(Sys.setenv, as.list(old)))
  Rcpp::sourceCpp("code/src/cmp_mpfr_ref.cpp", cacheDir = "code/src/.build")
})
