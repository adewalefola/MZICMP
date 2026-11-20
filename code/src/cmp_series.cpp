// CMP series by mode-centred log-scale summation with geometric tail bounds (notes/MZICMP2_SPEC.md, Part A.2).
//   cmp_series_cpp - log Z, the moments of (Y, log Y!) and the centred log-density at y, per observation
//   cmp_sample_cpp - inverse-CDF draws over the same window
// Terms T_j = exp(j t - nu log j!). Relative to the mode j0 = floor(exp(t / nu)):
//   l_j = log T_j - log T_j0 and g_j = log j! - log j0!, accumulated outward from j0 in long double.
// The window [a, b] ends where the geometric bound on the omitted mass of each side is at most eps (the mode term is 1).
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

struct Window {
  double j0;                  // mode
  double a, b;                // window ends
  std::vector<double> l, g;   // l_j and g_j for j = a..b
  std::vector<long double> gL; // g_j in long double, for the log-density only (Amendment P4-1)
  double logBL, logBR;        // log of the left and right tail bounds at the final window
  int err;                    // 0 ok, 1 mode above 1e15, 2 window above the cap
};

// log(1 - exp(u)) for u < 0
static inline long double log1mexp(long double u) { return (u > -0.6931471805599453L) ? std::log(-std::expm1(u)) : std::log1p(-std::exp(u)); }

static Window make_window(double t, double nu, double eps, double wmax) {
  Window w; w.err = 0; w.logBL = R_NegInf; w.logBR = R_NegInf;
  const long double tt = t, nn = nu, leps = std::log((long double) eps);
  const long double xs = tt / nn;
  if (xs > std::log(1e15L)) { w.err = 1; return w; }
  const double j0 = std::floor((double) std::exp(xs));
  w.j0 = j0;
  // Early rejection (speed only): a lower bound on the window, from log(x*) - log(j0 + i) >= -i / x* on the right side
  // (j0 >= 1) or l_k >= k (t - nu log k) when j0 = 0. If it exceeds wmax, stepping would end with the same error.
  {
    const long double xstar = std::exp(xs), leps_abs = -leps;
    if (j0 >= 1.0) {
      long double kmin = std::sqrt(2.0L * leps_abs * xstar / nn) - 2.0L;
      if (kmin > (long double) wmax) { w.err = 2; return w; }
    } else {
      long double W = (long double) wmax, rate = -tt + nn * std::log(W);   // l_k >= -k (-t + nu log k) >= -k rate for k <= W
      if (rate * W < leps_abs) { w.err = 2; return w; }
    }
  }
  // right side: from b = j0, add j = b + 1 while the bound on sum_{j > b} T_j / T_j0 is above eps
  std::vector<long double> lr(1, 0.0L), gr(1, 0.0L);
  long double lb = 0.0L, gb = 0.0L; double b = j0;
  for (;;) {
    long double l1 = lb + tt - nn * std::log((long double) (b + 1.0));           // l_{b+1}
    long double u = tt - nn * std::log((long double) (b + 2.0));                 // log r_{b+1} < 0
    long double lbound = l1 - log1mexp(u);
    if (lbound <= leps) { w.logBR = (double) lbound; break; }
    gb += std::log((long double) (b + 1.0)); lb = l1; b += 1.0;
    lr.push_back(lb); gr.push_back(gb);
    if ((double) lr.size() > wmax) { w.err = 2; return w; }
  }
  // left side: from a = j0, add j = a - 1 while the bound on sum_{j < a} T_j / T_j0 is above eps
  std::vector<long double> ll, gl;
  long double la = 0.0L, ga = 0.0L; double a = j0;
  while (a > 0.0) {
    long double l1 = la - tt + nn * std::log((long double) a);                   // l_{a-1}
    long double lq = (a - 1.0 >= 1.0) ? nn * std::log((long double) (a - 1.0)) - tt : -INFINITY;   // log q_a < 0
    long double lbound = (a - 1.0 >= 1.0) ? l1 - log1mexp(lq) : l1;
    if (lbound <= leps) { w.logBL = (double) lbound; break; }
    ga -= std::log((long double) a); la = l1; a -= 1.0;
    ll.push_back(la); gl.push_back(ga);
    if ((double) (lr.size() + ll.size()) > wmax) { w.err = 2; return w; }
  }
  w.a = a; w.b = b;
  size_t nl = ll.size(), n = nl + lr.size();
  w.l.resize(n); w.g.resize(n); w.gL.resize(n);
  for (size_t k = 0; k < nl; k++) { w.l[k] = (double) ll[nl - 1 - k]; w.g[k] = (double) gl[nl - 1 - k]; w.gL[k] = gl[nl - 1 - k]; }
  for (size_t k = 0; k < lr.size(); k++) { w.l[nl + k] = (double) lr[k]; w.g[nl + k] = (double) gr[k]; w.gL[nl + k] = gr[k]; }
  return w;
}

// log y! - log j0!, as a sum of logs when |y - j0| <= 1e6, else the plain difference
static double dlgamma(double y, double j0) {
  if (y == j0) return 0.0;
  if (std::fabs(y - j0) <= 1e6) {
    long double s = 0.0L;
    if (y > j0) { for (double i = j0 + 1.0; i <= y; i += 1.0) s += std::log((long double) i); return (double) s; }
    for (double i = y + 1.0; i <= j0; i += 1.0) s += std::log((long double) i); return (double) -s;
  }
  return std::lgamma(y + 1.0) - std::lgamma(j0 + 1.0);
}

static long double dlgamma_ld(double y, double j0) {   // as dlgamma, kept in long double (Amendment P4-1)
  if (y == j0) return 0.0L;
  if (std::fabs(y - j0) <= 1e6) {
    long double s = 0.0L;
    if (y > j0) { for (double i = j0 + 1.0; i <= y; i += 1.0) s += std::log((long double) i); return s; }
    for (double i = y + 1.0; i <= j0; i += 1.0) s += std::log((long double) i); return -s;
  }
  return (long double) (std::lgamma(y + 1.0) - std::lgamma(j0 + 1.0));
}

// [[Rcpp::export]]
List cmp_series_cpp(NumericVector t, double nu, NumericVector y, bool third = true, double eps = 1e-20, double wmax = 1e7) {
  int n = t.size(); bool hy = y.size() == n;
  NumericVector logZ(n), m(n), el(n), V(n), C(n), W(n), k3(n), k21(n), k12(n), j0v(n), eg(n), logS(n), av(n), bv(n),
                lBL(n), lBR(n), lfy(n), dlgy(n); IntegerVector err(n);
  for (int i = 0; i < n; i++) {
    Window w = make_window(t[i], nu, eps, wmax);
    err[i] = w.err;
    if (w.err) { logZ[i] = m[i] = el[i] = V[i] = C[i] = W[i] = k3[i] = k21[i] = k12[i] = j0v[i] = eg[i] = logS[i] = av[i] = bv[i] =
                 lBL[i] = lBR[i] = lfy[i] = dlgy[i] = NA_REAL; continue; }
    size_t K = w.l.size();
    long double S = 0.0L, Ed = 0.0L, Eg = 0.0L;
    for (size_t k = 0; k < K; k++) { long double p = std::exp((long double) w.l[k]); S += p; Ed += p * (w.a + k - w.j0); Eg += p * w.g[k]; }
    Ed /= S; Eg /= S;
    long double v = 0, c = 0, ww = 0, a3 = 0, a21 = 0, a12 = 0;
    for (size_t k = 0; k < K; k++) {
      long double p = std::exp((long double) w.l[k]) / S, d1 = (w.a + k - w.j0) - Ed, d2 = w.g[k] - Eg;
      v += p * d1 * d1; c += p * d1 * d2; ww += p * d2 * d2;
      if (third) { a3 += p * d1 * d1 * d1; a21 += p * d1 * d1 * d2; a12 += p * d1 * d2 * d2; }
    }
    double lgj0 = std::lgamma(w.j0 + 1.0);
    logS[i] = (double) std::log(S);
    logZ[i] = w.j0 * t[i] - nu * lgj0 + logS[i];
    m[i] = w.j0 + (double) Ed; eg[i] = (double) Eg; el[i] = lgj0 + (double) Eg;
    V[i] = (double) v; C[i] = (double) c; W[i] = (double) ww;
    k3[i] = third ? (double) a3 : NA_REAL; k21[i] = third ? (double) a21 : NA_REAL; k12[i] = third ? (double) a12 : NA_REAL;
    j0v[i] = w.j0; av[i] = w.a; bv[i] = w.b; lBL[i] = w.logBL; lBR[i] = w.logBR;
    if (hy) {
      double yi = y[i]; long double dg;                            // kept in long double (Amendment P4-1)
      if (yi >= w.a && yi <= w.b) dg = w.gL[(size_t) (yi - w.a)]; else dg = dlgamma_ld(yi, w.j0);
      dlgy[i] = (double) dg;
      lfy[i] = (double) (((long double) yi - (long double) w.j0) * (long double) t[i] - (long double) nu * dg - std::log(S));   // rounded once
    } else { dlgy[i] = NA_REAL; lfy[i] = NA_REAL; }
  }
  return List::create(_["logZ"] = logZ, _["m"] = m, _["el"] = el, _["V"] = V, _["C"] = C, _["W"] = W, _["k3"] = k3,
                      _["k21"] = k21, _["k12"] = k12, _["mode"] = j0v, _["eg"] = eg, _["logS"] = logS, _["a"] = av,
                      _["b"] = bv, _["logBL"] = lBL, _["logBR"] = lBR, _["lfy"] = lfy, _["dlgy"] = dlgy, _["err"] = err);
}

// [[Rcpp::export]]
List cmp_sample_cpp(NumericVector t, double nu, NumericVector u, double eps = 1e-20, double wmax = 1e7) {
  int n = t.size(); NumericVector y(n); IntegerVector err(n);
  Window w; long double S = 0.0L; bool have = false;
  for (int i = 0; i < n; i++) {
    if (!have || i == 0 || t[i] != t[i - 1]) {             // the window is rebuilt only when t changes (same draws)
      w = make_window(t[i], nu, eps, wmax); have = true; S = 0.0L;
      if (!w.err) for (size_t k = 0; k < w.l.size(); k++) S += std::exp((long double) w.l[k]);
    }
    err[i] = w.err; if (w.err) { y[i] = NA_REAL; continue; }
    size_t K = w.l.size();
    long double target = (long double) u[i] * S, cum = 0.0L; size_t k = 0;
    for (; k < K; k++) { cum += std::exp((long double) w.l[k]); if (cum >= target) break; }
    if (k == K) k = K - 1;
    y[i] = w.a + (double) k;
  }
  return List::create(_["y"] = y, _["err"] = err);
}

// Mass of the terms outside [a, b] within the window of tolerance eps (relative to the mode term), on the log scale:
// for check A3 (the tail bounds of the eps = 1e-20 window against the mass actually omitted).
// [[Rcpp::export]]
List cmp_tail_cpp(NumericVector t, double nu, NumericVector a, NumericVector b, double eps = 1e-30, double wmax = 1e7) {
  int n = t.size(); NumericVector lleft(n), lright(n); IntegerVector err(n);
  for (int i = 0; i < n; i++) {
    Window w = make_window(t[i], nu, eps, wmax);
    err[i] = w.err; if (w.err) { lleft[i] = lright[i] = NA_REAL; continue; }
    long double sl = 0.0L, sr = 0.0L;
    for (size_t k = 0; k < w.l.size(); k++) {
      double j = w.a + (double) k;
      if (j < a[i]) sl += std::exp((long double) w.l[k]); else if (j > b[i]) sr += std::exp((long double) w.l[k]);
    }
    lleft[i] = (double) std::log(sl); lright[i] = (double) std::log(sr);
  }
  return List::create(_["log_left"] = lleft, _["log_right"] = lright, _["err"] = err);
}
