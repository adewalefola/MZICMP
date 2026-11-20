// Stage P3 (notes/CSDA_PHASE1_SPEC.md, Stage P3-1 a): the Stage P2 reference (code/src/cmp_mpfr_ref.cpp, unchanged) with
// two additions for whole data sets: Eg = E(log Y!) - log j0! (centred, as the series returns it), and, for given y,
// dlgy = log y! - log j0! and the log-density lfy = (y - j0) t - nu dlgy - logS, all formed in MPFR before rounding.
// Reference for Stage P2 (notes/CSDA_PHASE1_SPEC.md, Amendment P2-1): direct CMP sums in MPFR arithmetic (default 200
// bits). Terms T_j / T_j0 = exp(l_j), l_j = (j - j0) t - nu (log j! - log j0!), from the mode j0 = floor(exp(t/nu))
// outwards, log j! by the recurrence in MPFR; each side stops when the geometric bound on its remaining mass is below
// exp(leps) (default 1e-40) of the mode term. One pass with raw sums of p d^a G^b (a + b <= 3), d = j - j0 and
// G = log j! - log j0!, then central moments (centred at the mode, so little is lost; 200 bits leave far more than
// double precision). Returns doubles: logZ, logS, m, el, V, C, W, k3, k21, k12, and the window size.
// Build: see code/R/p2_reference.R (needs the MPFR and GMP headers).
#include <Rcpp.h>
#include <mpfr.h>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export]]
List cmp_mpfr_ref2(double t, double nu, NumericVector y, int prec = 200, double leps = -92.10340371976183, double wmax = 1e9) {
  const mpfr_rnd_t R = MPFR_RNDN;
  double j0 = std::floor(std::exp(t / nu));
  if (!std::isfinite(j0) || j0 > 1e15) stop("mode out of range");
  mpfr_t T, NU, l, g, p, d, tmp, lg, S[10], u, v;
  mpfr_inits2(prec, T, NU, l, g, p, d, tmp, lg, u, v, (mpfr_ptr) 0);
  for (int k = 0; k < 10; k++) { mpfr_init2(S[k], prec); mpfr_set_zero(S[k], 1); }
  mpfr_set_d(T, t, R); mpfr_set_d(NU, nu, R);
  // accumulate p = exp(l), d, G = g into S: 0:1 1:d 2:G 3:d2 4:dG 5:G2 6:d3 7:d2G 8:dG2 9:G3
  auto acc = [&](double jd) {
    mpfr_exp(p, l, R); mpfr_set_d(d, jd - j0, R);
    mpfr_add(S[0], S[0], p, R);
    mpfr_mul(u, p, d, R); mpfr_add(S[1], S[1], u, R);            // p d
    mpfr_mul(v, u, d, R); mpfr_add(S[3], S[3], v, R);            // p d2
    mpfr_mul(tmp, v, d, R); mpfr_add(S[6], S[6], tmp, R);        // p d3
    mpfr_mul(tmp, v, g, R); mpfr_add(S[7], S[7], tmp, R);        // p d2 G
    mpfr_mul(v, u, g, R); mpfr_add(S[4], S[4], v, R);            // p d G
    mpfr_mul(tmp, v, g, R); mpfr_add(S[8], S[8], tmp, R);        // p d G2
    mpfr_mul(u, p, g, R); mpfr_add(S[2], S[2], u, R);            // p G
    mpfr_mul(v, u, g, R); mpfr_add(S[5], S[5], v, R);            // p G2
    mpfr_mul(tmp, v, g, R); mpfr_add(S[9], S[9], tmp, R);        // p G3
  };
  double count = 0;
  // mode term
  mpfr_set_zero(l, 1); mpfr_set_zero(g, 1); acc(j0); count++;
  // right side
  double b = j0;
  for (;;) {
    mpfr_set_d(tmp, b + 1.0, R); mpfr_log(lg, tmp, R);           // log(b + 1)
    mpfr_add(g, g, lg, R); mpfr_mul(tmp, NU, lg, R); mpfr_sub(tmp, T, tmp, R); mpfr_add(l, l, tmp, R);   // l_{b+1}
    b += 1.0; acc(b); count++;
    double ratio = t - nu * std::log(b + 1.0);                   // log of T_{b+1} / T_b < 0 eventually
    if (ratio < 0) { double bound = mpfr_get_d(l, R) + ratio - std::log1p(-std::exp(ratio)); if (bound <= leps) break; }
    if (count > wmax) stop("window above wmax");
  }
  // left side
  mpfr_set_zero(l, 1); mpfr_set_zero(g, 1);
  double a = j0;
  while (a > 0.0) {
    mpfr_set_d(tmp, a, R); mpfr_log(lg, tmp, R);                 // log a
    mpfr_sub(g, g, lg, R); mpfr_mul(tmp, NU, lg, R); mpfr_sub(tmp, tmp, T, R); mpfr_add(l, l, tmp, R);   // l_{a-1}
    a -= 1.0; acc(a); count++;
    if (a >= 1.0) { double lq = nu * std::log(a) - t;              // log of T_{a-1} / T_a
      if (lq < 0) { double bound = mpfr_get_d(l, R) + lq - std::log1p(-std::exp(lq)); if (bound <= leps) break; } }
    if (count > wmax) stop("window above wmax");
  }
  // means and central moments
  mpfr_t Ed, Eg, cm[10];
  mpfr_inits2(prec, Ed, Eg, (mpfr_ptr) 0);
  for (int k = 0; k < 10; k++) { mpfr_init2(cm[k], prec); mpfr_div(cm[k], S[k], S[0], R); }   // raw moments about (j0, g_j0)
  mpfr_set(Ed, cm[1], R); mpfr_set(Eg, cm[2], R);
  // V = E d2 - Ed^2; C = E dG - Ed Eg; W = E G2 - Eg^2
  NumericVector out(13);
  mpfr_t V, Cc, Wv, k3, k21, k12, x1, x2;
  mpfr_inits2(prec, V, Cc, Wv, k3, k21, k12, x1, x2, (mpfr_ptr) 0);
  mpfr_sqr(x1, Ed, R); mpfr_sub(V, cm[3], x1, R);
  mpfr_mul(x1, Ed, Eg, R); mpfr_sub(Cc, cm[4], x1, R);
  mpfr_sqr(x1, Eg, R); mpfr_sub(Wv, cm[5], x1, R);
  // k3 = E d3 - 3 Ed E d2 + 2 Ed^3
  mpfr_mul(x1, Ed, cm[3], R); mpfr_mul_ui(x1, x1, 3, R); mpfr_sub(k3, cm[6], x1, R);
  mpfr_pow_ui(x2, Ed, 3, R); mpfr_mul_ui(x2, x2, 2, R); mpfr_add(k3, k3, x2, R);
  // k21 = E[(d-Ed)^2 (G-Eg)] = E d2G - 2 Ed E dG - Eg E d2 + 2 Ed^2 Eg
  mpfr_set(k21, cm[7], R);
  mpfr_mul(x1, Ed, cm[4], R); mpfr_mul_ui(x1, x1, 2, R); mpfr_sub(k21, k21, x1, R);
  mpfr_mul(x1, Eg, cm[3], R); mpfr_sub(k21, k21, x1, R);
  mpfr_sqr(x1, Ed, R); mpfr_mul(x1, x1, Eg, R); mpfr_mul_ui(x1, x1, 2, R); mpfr_add(k21, k21, x1, R);
  // k12 = E[(d-Ed)(G-Eg)^2] = E dG2 - 2 Eg E dG - Ed E G2 + 2 Ed Eg^2
  mpfr_set(k12, cm[8], R);
  mpfr_mul(x1, Eg, cm[4], R); mpfr_mul_ui(x1, x1, 2, R); mpfr_sub(k12, k12, x1, R);
  mpfr_mul(x1, Ed, cm[5], R); mpfr_sub(k12, k12, x1, R);
  mpfr_sqr(x1, Eg, R); mpfr_mul(x1, x1, Ed, R); mpfr_mul_ui(x1, x1, 2, R); mpfr_add(k12, k12, x1, R);
  // logS, logZ = j0 t - nu lgamma(j0 + 1) + logS, m = j0 + Ed, el = lgamma(j0 + 1) + Eg
  mpfr_t lS, lZ, lgj0, mm, ee; int sgn;
  mpfr_inits2(prec, lS, lZ, lgj0, mm, ee, (mpfr_ptr) 0);
  mpfr_log(lS, S[0], R);
  mpfr_set_d(x1, j0 + 1.0, R); mpfr_lgamma(lgj0, &sgn, x1, R);
  mpfr_set_d(x1, j0, R); mpfr_mul(lZ, x1, T, R); mpfr_mul(x2, NU, lgj0, R); mpfr_sub(lZ, lZ, x2, R); mpfr_add(lZ, lZ, lS, R);
  mpfr_add_d(mm, Ed, j0, R); mpfr_add(ee, lgj0, Eg, R);
  out[0] = mpfr_get_d(lZ, R); out[1] = mpfr_get_d(lS, R); out[2] = mpfr_get_d(mm, R); out[3] = mpfr_get_d(ee, R);
  out[4] = mpfr_get_d(V, R); out[5] = mpfr_get_d(Cc, R); out[6] = mpfr_get_d(Wv, R); out[7] = mpfr_get_d(k3, R);
  out[8] = mpfr_get_d(k21, R); out[9] = mpfr_get_d(k12, R); out[10] = count; out[11] = j0; out[12] = mpfr_get_d(Ed, R);
  out.names() = CharacterVector::create("logZ", "logS", "m", "el", "V", "C", "W", "k3", "k21", "k12", "window", "mode", "Ed");
  int ny = y.size(); NumericVector lfy(ny), dlgy(ny);
  for (int i = 0; i < ny; i++) {
    mpfr_set_d(x1, y[i] + 1.0, R); mpfr_lgamma(x2, &sgn, x1, R); mpfr_sub(x2, x2, lgj0, R);      // log y! - log j0!
    dlgy[i] = mpfr_get_d(x2, R);
    mpfr_set_d(x1, y[i] - j0, R); mpfr_mul(x1, x1, T, R); mpfr_mul(x2, NU, x2, R); mpfr_sub(x1, x1, x2, R); mpfr_sub(x1, x1, lS, R);
    lfy[i] = mpfr_get_d(x1, R); }
  double eg = mpfr_get_d(Eg, R);
  mpfr_clears(T, NU, l, g, p, d, tmp, lg, u, v, Ed, Eg, V, Cc, Wv, k3, k21, k12, x1, x2, lS, lZ, lgj0, mm, ee, (mpfr_ptr) 0);
  for (int k = 0; k < 10; k++) { mpfr_clear(S[k]); mpfr_clear(cm[k]); }
  mpfr_free_cache();
  return List::create(_["ref"] = out, _["eg"] = eg, _["lfy"] = lfy, _["dlgy"] = dlgy);
}
