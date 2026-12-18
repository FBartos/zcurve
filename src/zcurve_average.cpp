// Population average estimator of EDR and ERR (control = list(estimator = "average")).
// A bank of simulated populations is weighted by how well each one explains the selected z-scores, and targeted draws
// are added until the weighted average rests on enough of them. See R/zcurve_average.R for the model.
// The bank is stored as 4-byte floats, about 290 bytes per population, outside R's heap. Calculations use doubles.
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
using namespace Rcpp;

namespace {

static const int D = 11;                                    // largest number of coordinates (5 spikes, 5 shares, null)
static inline int dims(int K, bool z0) { return 2*K + !z0; }
static inline void cubic(double t, double* c) {             // Lagrange weights between the middle two of four nodes
  c[0] = -t*(t - 1)*(t - 2)/6; c[1] = (t + 1)*(t - 1)*(t - 2)/2; c[2] = -(t + 1)*t*(t - 2)/2; c[3] = (t + 1)*t*(t - 1)/6;
}
static const double XMAX = 27.6310211159285;                // qlogis(1 - 1e-12), so that shares and means stay off their limits
static inline double clampx(double x) { return std::min(std::max(x, -XMAX), XMAX); }
static inline double inv(double x) { return 1/(1 + std::exp(-x)); }
static inline double ldlogis(double x) { x = std::fabs(x); return -x - 2*std::log1p(std::exp(-x)); }

struct Pop { double edr, edr6, err6, low; };
struct Bank {
  int n, nb;                                                // populations, bins up to z = 6
  int start[11];                                            // populations are grouped by class 0..9 = (K - 1)*2 + z0
  std::vector<float> lp;                                    // n x nb, by bin: log bin share given z in (1.96, 6]
  std::vector<float> x;                                     // 11 x n: coordinates on the logit scale
  std::vector<float> edr, edr6, err6, lprior, ex;
  std::vector<double> tab, lq, gx, gy;                      // lookup tables; prior density of EDR
  int nc; double h;

  // Bin probabilities and powers over SNR (cubic interpolation, 1024 steps on [0, 6]); log gamma(1.5) quantiles over logit(u).
  void tables(NumericVector edges) {
    const int steps = 1024; nc = nb + 3; h = 6.0/steps; const double a = edges[0];
    tab.resize((size_t)(steps + 4)*nc);
    for (int g = 0; g < steps + 4; g++) {
      double m = (g - 1)*h, prev = 0, *r = &tab[(size_t)g*nc];
      for (int e = 0; e <= nb; e++) {
        double t = R::pnorm(m - edges[e], 0, 1, 1, 0) + R::pnorm(-edges[e] - m, 0, 1, 1, 0);
        if (e) r[e - 1] = prev - t;
        prev = t;
      }
      double p = R::pnorm(m - a, 0, 1, 1, 0), q = R::pnorm(-m - a, 0, 1, 1, 0);
      r[nb] = p + q; r[nb + 1] = p*p + q*q; r[nb + 2] = R::pnorm(m - 6, 0, 1, 1, 0) + R::pnorm(-6 - m, 0, 1, 1, 0);
    }
    lq.resize(5601);
    for (int g = 0; g < 5601; g++) { double v = -28 + g*.01; lq[g] = std::log(R::qgamma(R::plogis(v, 0, 1, v < 0, 0), 1.5, 1, v < 0, 0)); }
  }
  // One population from logit coordinates; bins holds the unnormalised probabilities of the nb bins.
  Pop pop(int K, bool z0, const double* y, double* bins) const {
    double W[6], M[6], sg = 0, c[4]; const double nul = z0 ? 0 : inv(clampx(y[2*K]));
    W[0] = nul; M[0] = 0;
    for (int j = 1; j <= K; j++) {
      M[j] = 6*inv(clampx(y[j - 1]));
      double v = (clampx(y[K + j - 1]) + 28)/.01; int b = (int)v; cubic(v - b, c);
      W[j] = (1 - nul)*std::exp(c[0]*lq[b - 1] + c[1]*lq[b] + c[2]*lq[b + 1] + c[3]*lq[b + 2]); sg += W[j];
    }
    for (int j = 1; j <= K; j++) W[j] *= (1 - nul)/sg;
    std::fill(bins, bins + nb, 0.0);
    double s = 0, sR = 0, sRP = 0, sRQ = 0;
    for (int j = z0; j <= K; j++) {
      double v = M[j]/h; int b = (int)v; cubic(v - b, c);
      const double *r0 = &tab[(size_t)b*nc], *r1 = r0 + nc, *r2 = r1 + nc, *r3 = r2 + nc, w = W[j];
      const double c0 = w*c[0], c1 = w*c[1], c2 = w*c[2], c3 = w*c[3];
      for (int e = 0; e < nb; e++) bins[e] += c0*r0[e] + c1*r1[e] + c2*r2[e] + c3*r3[e];
      auto at = [&](int e) { return c[0]*r0[e] + c[1]*r1[e] + c[2]*r2[e] + c[3]*r3[e]; };
      const double P = at(nb), Q = at(nb + 1), r = w*(P - at(nb + 2));
      s += w*P; sR += r; sRP += r/P; sRQ += r*Q/P;
    }
    Pop o; o.edr = s; o.edr6 = sR/sRP; o.err6 = sRQ/sR; o.low = 0;
    for (int e = 0; e < nb; e++) { bins[e] = std::max(bins[e], 1e-300); o.low += bins[e]; }
    return o;
  }
  double prior(double edr) const {                          // -log density of EDR in the bank + log Beta(.5, .5)
    double d; const int m = gx.size();
    if (edr <= gx[0]) d = gy[0]; else if (edr >= gx[m - 1]) d = gy[m - 1];
    else { int j = std::upper_bound(gx.begin(), gx.end(), edr) - gx.begin(); d = gy[j - 1] + (gy[j] - gy[j - 1])*(edr - gx[j - 1])/(gx[j] - gx[j - 1]); }
    double v = std::min(std::max((edr - .05)/.95, 1e-9), 1 - 1e-9);
    return -d - std::log(M_PI) - .5*std::log(v) - .5*std::log1p(-v);
  }
};

} // namespace

// edges: the bin limits from qnorm(.975) up to 6. K (number of non-null means), z0 (no true nulls) and the uniform
// coordinates U come from R.
// [[Rcpp::export(.average_bank_RCpp)]]
SEXP average_bank_RCpp(IntegerVector K, LogicalVector z0, NumericMatrix U, NumericVector edges) {
  Bank* B = new Bank; XPtr<Bank> out(B, true);
  const int n = B->n = U.nrow(), nb = B->nb = edges.size() - 1;
  B->tables(edges);
  B->lp.resize((size_t)n*nb); B->x.assign((size_t)n*D, 0); B->edr.resize(n); B->edr6.resize(n); B->err6.resize(n); B->lprior.resize(n); B->ex.resize(n);
  int size[10] = {0}, pos[10]; for (int i = 0; i < n; i++) size[(K[i] - 1)*2 + (z0[i] != 0)]++;
  B->start[0] = 0; for (int c = 0; c < 10; c++) { pos[c] = B->start[c]; B->start[c + 1] = B->start[c] + size[c]; }
  std::vector<double> bins(nb);
  for (int i = 0; i < n; i++) {
    const int k = K[i]; const bool z = z0[i] != 0; const int p = pos[(k - 1)*2 + z]++, d = dims(k, z);
    double y[D];
    for (int j = 0; j < d; j++) { double u = std::min(std::max(U(i, j), 1e-12), 1 - 1e-12); y[j] = std::log(u/(1 - u)); }
    for (int j = 1; j < k; j++) {                           // sort (position, share) pairs by position
      double a = y[j], s = y[k + j]; int l = j;
      for (; l > 0 && y[l - 1] > a; l--) { y[l] = y[l - 1]; y[k + l] = y[k + l - 1]; }
      y[l] = a; y[k + l] = s;
    }
    Pop q = B->pop(k, z, y, bins.data());
    double lpr = R::lgammafn(k + 1); for (int j = 0; j < d; j++) { lpr += ldlogis(y[j]); B->x[(size_t)p*D + j] = y[j]; }
    B->edr[p] = q.edr; B->edr6[p] = q.edr6; B->err6[p] = q.err6; B->lprior[p] = lpr;
    for (int e = 0; e < nb; e++) B->lp[(size_t)e*n + p] = std::log(bins[e]/q.low);
  }
  return out;
}
// [[Rcpp::export(.average_bank_edr_RCpp)]]
NumericVector average_bank_edr_RCpp(SEXP bank) { XPtr<Bank> B(bank); return NumericVector(B->edr.begin(), B->edr.end()); }
// [[Rcpp::export(.average_bank_prior_RCpp)]]
void average_bank_prior_RCpp(SEXP bank, NumericVector edr, NumericVector log_density) {
  XPtr<Bank> B(bank); B->gx.assign(edr.begin(), edr.end()); B->gy.assign(log_density.begin(), log_density.end());
  for (int i = 0; i < B->n; i++) B->ex[i] = B->prior(B->edr[i]);
}

namespace {

struct TFit {                                               // multivariate t proposal, 5 df, scale R'R with R upper triangular
  int d; double center[D], R[D][D], logdet;
  void fit(const std::vector<double>& X, const std::vector<double>& w, int dim, double floor) {
    d = dim; const int n = w.size(); double sw = 0, S[D][D] = {{0}};
    for (double v : w) sw += v;
    for (int j = 0; j < d; j++) { center[j] = 0; for (int i = 0; i < n; i++) center[j] += w[i]/sw*X[(size_t)i*d + j]; }
    for (int i = 0; i < n; i++) for (int a = 0; a < d; a++) { double v = w[i]/sw*(X[(size_t)i*d + a] - center[a]); for (int b = a; b < d; b++) S[a][b] += v*(X[(size_t)i*d + b] - center[b]); }
    logdet = 0;
    for (int a = 0; a < d; a++) for (int b = a; b < d; b++) {
      double v = 1.5*S[a][b] + (a == b ? floor : 0); for (int l = 0; l < a; l++) v -= R[l][a]*R[l][b];
      if (a == b) { if (!(v > 0)) stop("proposal covariance is not positive definite"); R[a][a] = std::sqrt(v); logdet += std::log(R[a][a]); }
      else R[a][b] = v/R[a][a];
    }
  }
  template <class T> double logd(const T* x) const {
    double z[D], q = 0;
    for (int b = 0; b < d; b++) { double v = x[b] - center[b]; for (int a = 0; a < b; a++) v -= R[a][b]*z[a]; z[b] = v/R[b][b]; q += z[b]*z[b]; }
    return R::lgammafn((5 + d)/2.0) - R::lgammafn(2.5) - d/2.0*std::log(5*M_PI) - logdet - (5 + d)/2.0*std::log1p(q/5);
  }
};

// counts: results per bin up to 6; h: share of results above 6, which have power 1.
// Scan the bank and stop if its effective sample size (ESS) reaches `target`.
// Otherwise draw `batch` populations for every class (1-5 spikes, with and without nulls), then keep adding batches to the
// class that contributes most to the variance of the weights, re-aiming each time, until ESS >= target or max_draws.
// No draws are thrown away: each point is weighted by its density under the bank and all proposals of its class together
// (adaptive multiple importance sampling). capped = 1 if the target was not reached.
struct Class {
  int K, d, s0, Nc, used = 0; bool z0; double logr, lfact;  // used: draws made, including unsorted ones (target density 0)
  std::vector<double> Y, lt, den, e6, r6;                   // draws: coordinates, log target, log mixture density, EDR, ERR
  std::vector<int> id; std::vector<double> bt, bden;        // bank members with non-negligible weight
};

} // namespace

// [[Rcpp::export(.average_estimate_RCpp)]]
NumericVector average_estimate_RCpp(SEXP bank, NumericVector counts, double h, double target, int max_draws) {
  const double tau = 3; const int batch = 1000;              // likelihood exponent; draws per proposal
  XPtr<Bank> Bp(bank); const Bank& B = *Bp; const int n = B.n, nb = B.nb;
  std::vector<double> l(n);
  for (int from = 0; from < n; from += 4096) {
    const int to = std::min(n, from + 4096);
    for (int e = 0; e < nb; e++) if (counts[e] > 0) { const float* q = &B.lp[(size_t)e*n]; const double t = tau*counts[e]; for (int i = from; i < to; i++) l[i] += t*q[i]; }
  }
  auto lsum = [](double a, double b) { const double m = std::max(a, b); return m + std::log1p(std::exp(-std::fabs(a - b))); };
  double top = R_NegInf; for (int i = 0; i < n; i++) { l[i] += B.ex[i]; top = std::max(top, l[i]); }
  std::vector<Class> C(10);
  for (int c = 0; c < 10; c++) {
    Class& q = C[c]; q.K = c/2 + 1; q.z0 = c % 2; q.d = dims(q.K, q.z0); q.s0 = B.start[c]; q.Nc = B.start[c + 1] - q.s0;
    q.logr = std::log((c % 2 ? .25 : .75)/5); q.lfact = R::lgammafn(q.K + 1);
    for (int i = q.s0; i < q.s0 + q.Nc; i++) if (l[i] > top - 60) { q.id.push_back(i); q.bt.push_back(l[i] + B.lprior[i]); q.bden.push_back(std::log((double)q.Nc) + B.lprior[i]); }
  }
  double mx, s, s2, v2[10];                                 // largest log weight, sums of weights and squared weights
  auto tally = [&]() {
    mx = R_NegInf; for (Class& q : C) { for (size_t i = 0; i < q.id.size(); i++) mx = std::max(mx, q.logr + q.bt[i] - q.bden[i]); for (size_t i = 0; i < q.lt.size(); i++) mx = std::max(mx, q.logr + q.lt[i] - q.den[i]); }
    s = s2 = 0;
    for (int c = 0; c < 10; c++) { Class& q = C[c]; v2[c] = 0;
      for (size_t i = 0; i < q.id.size(); i++) { const double w = std::exp(q.logr + q.bt[i] - q.bden[i] - mx); s += w; v2[c] += w*w; }
      for (size_t i = 0; i < q.lt.size(); i++) { const double w = std::exp(q.logr + q.lt[i] - q.den[i] - mx); s += w; v2[c] += w*w; }
      s2 += v2[c]; }
    return s*s/s2;
  };
  std::vector<double> bins(nb), X, lw, w; int n_new = 0;
  std::vector<std::pair<Class*, TFit>> P;                   // every proposal used so far
  auto add_batch = [&](Class& q, bool near) {
    const int d = q.d; TFit fit; X.clear(); lw.clear();
    // Aim at the class's current weighted points. Too few effective points give a degenerate covariance, so flatten the
    // weights (w^b) until at least 10 per dimension count.
    if (q.lt.empty() && q.id.size() < (size_t)20*d) {       // few bank members near the top: use the class's best ones
      std::vector<int> o(q.Nc); std::iota(o.begin(), o.end(), q.s0); const int m = std::min(q.Nc, 2000);
      std::partial_sort(o.begin(), o.begin() + m, o.end(), [&](int a, int b) { return l[a] > l[b] || (l[a] == l[b] && a < b); });
      for (int i = 0; i < m; i++) { lw.push_back(l[o[i]]); for (int j = 0; j < d; j++) X.push_back(B.x[(size_t)o[i]*D + j]); }
    } else {
      for (size_t i = 0; i < q.id.size(); i++) { lw.push_back(q.bt[i] - q.bden[i]); for (int j = 0; j < d; j++) X.push_back(B.x[(size_t)q.id[i]*D + j]); }
      for (size_t i = 0; i < q.lt.size(); i++) lw.push_back(q.lt[i] - q.den[i]);
      X.insert(X.end(), q.Y.begin(), q.Y.end());
    }
    const double m0 = *std::max_element(lw.begin(), lw.end()); w.resize(lw.size());
    const double need = std::min(10.0*d, lw.size()/2.0); double lo = 0, hi = 1, b = 1;
    for (int it = 0; it < 30; it++) {
      double a = 0, a2 = 0; for (size_t i = 0; i < lw.size(); i++) { w[i] = std::exp(b*(lw[i] - m0)); a += w[i]; a2 += w[i]*w[i]; }
      if (a*a/a2 >= need) { if (b == 1 || it > 12) break; lo = b; } else hi = b;
      b = (lo + hi)/2;
    }
    fit.fit(X, w, d, q.lt.empty() ? .01 : 1e-6);
    if (near) {                                             // aim around the point with the largest weight, using its neighbours
      const int N = lw.size(), m = std::min(N, std::max(batch, 20*d)); const int c = std::max_element(lw.begin(), lw.end()) - lw.begin();
      std::vector<double> dist(N), x0(X.begin() + (size_t)c*d, X.begin() + (size_t)(c + 1)*d), Xn, wn; std::vector<int> o(N); std::iota(o.begin(), o.end(), 0);
      for (int i = 0; i < N; i++) { double z[D], u = 0; for (int b = 0; b < d; b++) { double v = X[(size_t)i*d + b] - x0[b]; for (int a = 0; a < b; a++) v -= fit.R[a][b]*z[a]; z[b] = v/fit.R[b][b]; u += z[b]*z[b]; } dist[i] = u; }
      std::nth_element(o.begin(), o.begin() + (m - 1), o.end(), [&](int a, int b) { return dist[a] < dist[b]; });
      double sw = 0; for (int i = 0; i < N; i++) sw += std::exp(lw[i] - m0);
      for (int i = 0; i < m; i++) { wn.push_back(std::exp(lw[o[i]] - m0)/sw + 1.0/N); Xn.insert(Xn.end(), X.begin() + (size_t)o[i]*d, X.begin() + (size_t)(o[i] + 1)*d); }
      fit.fit(Xn, wn, d, 1e-6); std::copy(x0.begin(), x0.end(), fit.center);
    }
    const double lM = std::log((double)batch);
    for (size_t i = 0; i < q.id.size(); i++) q.bden[i] = lsum(q.bden[i], lM + fit.logd(&B.x[(size_t)q.id[i]*D]));
    for (size_t i = 0; i < q.lt.size(); i++) q.den[i] = lsum(q.den[i], lM + fit.logd(&q.Y[i*d]));
    P.push_back({&q, fit}); q.used += batch; n_new += batch;
    for (int i = 0; i < batch; i++) {
      double g[D], y[D]; for (int j = 0; j < d; j++) g[j] = R::rnorm(0, 1);
      const double t = std::sqrt(R::rchisq(5)/5); bool ok = true;
      for (int j = 0; j < d; j++) { y[j] = fit.center[j]; for (int a = 0; a <= j; a++) y[j] += g[a]/t*fit.R[a][j]; if (j && j < q.K) ok = ok && y[j] >= y[j - 1]; }
      if (!ok) continue;
      Pop p = B.pop(q.K, q.z0, y, bins.data()); double ll = 0, lp = q.lfact;
      for (int e = 0; e < nb; e++) if (counts[e] > 0) ll += counts[e]*std::log(bins[e]/p.low);
      for (int j = 0; j < d; j++) lp += ldlogis(y[j]);
      double den = std::log((double)q.Nc) + lp; for (auto& o : P) if (o.first == &q) den = lsum(den, lM + o.second.logd(y));
      q.Y.insert(q.Y.end(), y, y + d); q.lt.push_back(tau*ll + B.prior(p.edr) + lp); q.den.push_back(den); q.e6.push_back(p.edr6); q.r6.push_back(p.err6);
    }
  };
  double ess = tally(); int turn = 0;                       // alternate local and broad proposals
  if (ess < target) {
    if (max_draws >= 10*batch) for (Class& q : C) add_batch(q, false);  // a smaller budget goes where the variance is
    while ((ess = tally()) < target && n_new <= max_draws - batch) { checkUserInterrupt(); add_batch(C[std::max_element(v2, v2 + 10) - v2], ++turn % 2); }
  }
  double se = 0, sr = 0;
  auto add = [&](double lw, double e, double r) { const double v = std::exp(lw - mx), g = 1/((1 - h)/e + h); if (v > 0) { se += v*std::log(g/(1 - g)); sr += v*((1 - h)*r + h); } };
  for (Class& q : C) { for (size_t i = 0; i < q.id.size(); i++) add(q.logr + q.bt[i] - q.bden[i], B.edr6[q.id[i]], B.err6[q.id[i]]); for (size_t i = 0; i < q.lt.size(); i++) add(q.logr + q.lt[i] - q.den[i], q.e6[i], q.r6[i]); }
  return NumericVector::create(_["EDR"] = inv(se/s), _["ERR"] = sr/s, _["ess"] = ess, _["draws"] = n_new, _["capped"] = ess < target);
}
