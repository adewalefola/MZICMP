// Method G of Stage P2 (notes/CSDA_HYBRID_DERIVATION.md, Section 2): the asymptotic expansion of Gaunt et al. (2019,
// Theorem 1.1, coefficients c_0..c_7 of (A.31)) in the centred form
//   logS = nu j0 h(w) - (nu/2) log1p(w) + (1/2)(log 2 pi + t/nu - log nu) + nu sigma(j0) + log sum_k c_k(nu) x^-k,
// with z = exp(t/nu), x = nu z, j0 = floor(z) >= 1, w = (z - j0)/j0, h(w) = w - log1p(w), sigma = Stirling remainder.
// All quantities are partial derivatives of logS in (t, nu) up to order 3 (Section 1), computed exactly by bivariate
// Taylor arithmetic ("jets", truncated at total order 3) in long double. Returns the fields of cmp_series_cpp.
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;
typedef long double LD;

// monomials dt^i dn^j, i + j <= 3, in the order 1, dt, dn, dt2, dtdn, dn2, dt3, dt2dn, dtdn2, dn3
static const int TI[10] = {0, 1, 0, 2, 1, 0, 3, 2, 1, 0};
static const int NI[10] = {0, 0, 1, 0, 1, 2, 0, 1, 2, 3};
static int IDX[4][4];
static bool idx_ready = false;
static void init_idx() {
  if (idx_ready) return;
  for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) IDX[i][j] = -1;
  for (int k = 0; k < 10; k++) IDX[TI[k]][NI[k]] = k;
  idx_ready = true;
}

struct J { LD a[10]; };
static inline J jconst(LD c) { J r; for (int k = 0; k < 10; k++) r.a[k] = 0.0L; r.a[0] = c; return r; }
static inline J jadd(const J& x, const J& y) { J r; for (int k = 0; k < 10; k++) r.a[k] = x.a[k] + y.a[k]; return r; }
static inline J jsub(const J& x, const J& y) { J r; for (int k = 0; k < 10; k++) r.a[k] = x.a[k] - y.a[k]; return r; }
static inline J jscale(const J& x, LD s) { J r; for (int k = 0; k < 10; k++) r.a[k] = x.a[k] * s; return r; }
static inline J jaddc(const J& x, LD c) { J r = x; r.a[0] += c; return r; }
static J jmul(const J& x, const J& y) {
  J r = jconst(0.0L);
  for (int p = 0; p < 10; p++) { if (x.a[p] == 0.0L) continue;
    for (int q = 0; q < 10; q++) { int i = TI[p] + TI[q], j = NI[p] + NI[q]; if (i + j > 3) continue;
      r.a[IDX[i][j]] += x.a[p] * y.a[q]; } }
  return r;
}
// f(u) from f and its first three derivatives at u0 = u.a[0]
static J jcompose(const J& u, LD f0, LD f1, LD f2, LD f3) {
  J h = u; h.a[0] = 0.0L; J h2 = jmul(h, h), h3 = jmul(h2, h);
  J r = jadd(jadd(jscale(h, f1), jscale(h2, f2 / 2.0L)), jscale(h3, f3 / 6.0L)); r.a[0] = f0; return r;
}
static J jexp(const J& u) { LD e = std::exp(u.a[0]); return jcompose(u, e, e, e, e); }
static J jlog(const J& u) { LD v = u.a[0]; return jcompose(u, std::log(v), 1.0L / v, -1.0L / (v * v), 2.0L / (v * v * v)); }
static J jinv(const J& u) { LD v = u.a[0]; return jcompose(u, 1.0L / v, -1.0L / (v * v), 2.0L / (v * v * v), -6.0L / (v * v * v * v)); }
static J jlog1p(const J& w) { LD v = 1.0L + w.a[0]; return jcompose(w, std::log1p(w.a[0]), 1.0L / v, -1.0L / (v * v), 2.0L / (v * v * v)); }
// h(w) = w - log1p(w), without cancellation for small w
static LD hval(LD w) {
  if (std::fabs(w) < 0.1L) { LD s = 0.0L, p = w * w; for (int k = 2; k <= 40; k++) { s += ((k % 2 == 0) ? p : -p) / k; p *= w; } return s; }
  return w - std::log1p(w);
}
static J jh(const J& w) { LD v = 1.0L + w.a[0]; return jcompose(w, hval(w.a[0]), w.a[0] / v, 1.0L / (v * v), -2.0L / (v * v * v)); }

// Stirling remainder sigma(n) = log n! - (n log n - n + log(2 pi n) / 2), n >= 1
static LD stirlerr(LD n) {
  const LD L2PI = 1.8378770664093454835606594728112353L;
  if (n <= 30.0L) return std::lgamma(n + 1.0L) - (n * std::log(n) - n + 0.5L * (L2PI + std::log(n)));
  LD r = 1.0L / n, r2 = r * r;
  return r * (1.0L / 12 - r2 * (1.0L / 360 - r2 * (1.0L / 1260 - r2 * (1.0L / 1680 - r2 * (1.0L / 1188 - r2 * (691.0L / 360360))))));
}

// c_0..c_7 of Gaunt et al. (A.31) as jets in nu (P = nu^2)
static void gaunt_c(const J& nu, J* c) {
  J P = jmul(nu, nu), A = jaddc(P, -1.0L);
  auto poly = [&](const LD* co, int deg) { J r = jconst(co[deg]); for (int d = deg - 1; d >= 0; d--) r = jaddc(jmul(r, P), co[d]); return r; };
  static const LD p2[] = {23.0L, 1.0L};
  static const LD p3[] = {11237.0L, -298.0L, 5.0L};
  static const LD p4[] = {2482411.0L, -241041.0L, -1887.0L, 5.0L};
  static const LD p5[] = {1363929895.0L, -220083004.0L, 1451274.0L, -7420.0L, 7.0L};
  static const LD p6[] = {4175309343349.0L, -915974552561.0L, 25171388146.0L, 76299326.0L, -78295.0L, 35.0L};
  static const LD p7[] = {525035501918789.0L, -142838662997982.0L, 7134232164555.0L, -19956117988.0L, 45700491.0L, -20190.0L, 5.0L};
  c[0] = jconst(1.0L);
  c[1] = jscale(A, 1.0L / 24.0L);
  c[2] = jscale(jmul(A, poly(p2, 1)), 1.0L / 1152.0L);
  c[3] = jscale(jmul(A, poly(p3, 2)), 1.0L / 414720.0L);
  c[4] = jscale(jmul(A, poly(p4, 3)), 1.0L / 39813120.0L);
  c[5] = jscale(jmul(A, poly(p5, 4)), 1.0L / 6688604160.0L);
  c[6] = jscale(jmul(A, poly(p6, 5)), 1.0L / 4815794995200.0L);
  c[7] = jscale(jmul(A, poly(p7, 6)), 1.0L / 115579079884800.0L);
}

// log y! - log j0!, as in cmp_series.cpp
static long double dlgamma_g(double y, double j0) {          // kept in long double (Amendment P4-1)
  if (y == j0) return 0.0L;
  if (std::fabs(y - j0) <= 1e6) {
    long double s = 0.0L;
    if (y > j0) { for (double i = j0 + 1.0; i <= y; i += 1.0) s += std::log((long double) i); return s; }
    for (double i = y + 1.0; i <= j0; i += 1.0) s += std::log((long double) i); return -s;
  }
  return (long double) (std::lgamma(y + 1.0) - std::lgamma(j0 + 1.0));
}

// [[Rcpp::export]]
List cmp_gaunt_cpp(NumericVector t, double nu, NumericVector y, int K = 7) {
  init_idx();
  if (K < 0 || K > 7) stop("K must be 0..7");
  const LD L2PI = 1.8378770664093454835606594728112353L;
  int n = t.size(); bool hy = y.size() == n;
  NumericVector logZ(n), m(n), el(n), V(n), C(n), W(n), k3(n), k21(n), k12(n), j0v(n), eg(n), logS(n), xv(n), lfy(n), dlgy(n);
  IntegerVector err(n);
  J nuJ = jconst((LD) nu); nuJ.a[2] = 1.0L;                 // nu + dn
  J inv_nu = jinv(nuJ), lognu = jlog(nuJ), c[8]; gaunt_c(nuJ, c);
  for (int i = 0; i < n; i++) {
    J tJ = jconst((LD) t[i]); tJ.a[1] = 1.0L;                // t + dt
    J q = jmul(tJ, inv_nu);                                   // t / nu = log z
    J z = jexp(q);
    LD j0 = std::floor(std::exp((LD) t[i] / (LD) nu));        // the series' mode
    if (!(j0 >= 1.0L) || !std::isfinite((double) z.a[0])) { err[i] = 3;
      logZ[i] = m[i] = el[i] = V[i] = C[i] = W[i] = k3[i] = k21[i] = k12[i] = j0v[i] = eg[i] = logS[i] = xv[i] = lfy[i] = dlgy[i] = NA_REAL; continue; }
    J w = jscale(z, 1.0L / j0); w.a[0] = (z.a[0] - j0) / j0;  // (z - j0) / j0
    J x = jmul(nuJ, z), yinv = jinv(x);
    J S = c[K]; for (int k = K - 1; k >= 0; k--) S = jadd(jmul(S, yinv), c[k]);
    J part1 = jscale(jmul(nuJ, jh(w)), j0);                   // nu j0 h(w)
    J part2 = jscale(jmul(nuJ, jlog1p(w)), -0.5L);            // -(nu/2) log1p(w)
    J part3 = jscale(jsub(jaddc(q, L2PI), lognu), 0.5L);      // (log 2 pi + t/nu - log nu) / 2
    J part4 = jscale(nuJ, stirlerr(j0));                      // nu sigma(j0)
    J Lt = jadd(jadd(jadd(part1, part2), jadd(part3, part4)), jlog(S));
    const LD* a = Lt.a;
    LD lgj0 = std::lgamma(j0 + 1.0L);
    err[i] = 0; j0v[i] = (double) j0; xv[i] = (double) x.a[0];
    logS[i] = (double) a[0]; logZ[i] = (double) (j0 * (LD) t[i] - (LD) nu * lgj0 + a[0]);
    m[i] = (double) (j0 + a[1]); eg[i] = (double) (-a[2]); el[i] = (double) (lgj0 - a[2]);
    V[i] = (double) (2.0L * a[3]); C[i] = (double) (-a[4]); W[i] = (double) (2.0L * a[5]);
    k3[i] = (double) (6.0L * a[6]); k21[i] = (double) (-2.0L * a[7]); k12[i] = (double) (2.0L * a[8]);
    if (hy) { LD dg = dlgamma_g(y[i], (double) j0); dlgy[i] = (double) dg;
      lfy[i] = (double) (((LD) y[i] - j0) * (LD) t[i] - (LD) nu * dg - a[0]); }   // formed in long double, rounded once
    else { dlgy[i] = NA_REAL; lfy[i] = NA_REAL; }
  }
  return List::create(_["logZ"] = logZ, _["m"] = m, _["el"] = el, _["V"] = V, _["C"] = C, _["W"] = W, _["k3"] = k3,
                      _["k21"] = k21, _["k12"] = k12, _["mode"] = j0v, _["eg"] = eg, _["logS"] = logS, _["x"] = xv,
                      _["lfy"] = lfy, _["dlgy"] = dlgy, _["err"] = err);
}
