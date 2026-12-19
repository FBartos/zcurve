/*ZcurveEM
* author: Frantisek Bartos
* email:  f.bartos96@gmail.com
*
* functions to fit z-curve using EM algorithm
* the most computation demanding part is written in Rcpp
*
* parameters:
* z:
*   z-values imput
* type:
*   1 = components with fixed means
*   2 = components with estimated means
* K:
*   number of components in case of components with estimaten means
* mu:
*   location of component's mean in case of their fixation
* theta_alpha:
*   alpha parameter of dirichlet distibution used to generate initial weights in the z-curve initialization process
* mu_alpha:
*   alpha parameter of dirichlet distibution used to generate initial means in the z-curve initialization process (only if type = 2)
* mu_max:
*   maximum value for mean component in the z-curve initialization process (only if type = 2)
* sig_level:
*   level of significance used, the lower censoring
* b:
*   the upper limit to which the z-curve is fitted (upper censoring)
* criterion:
*   criterion to terminate the z-curve fitting process
* max_iter:
*   maximum number of iteration in the z-curve fitting process
* criterion_start
*   criterion to terminate the z-curve initialization process
* max_iter_start:
*   maximum number of iteration in the z-curve initialization process
* fit_reps:
*   number of fits in the z-curve initialization process
* bootstrap:
*   number of bootstrap samples for confidence interval computation (FALSE for no bootstrap)
*/
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export(.zdist_lpdf)]]
NumericVector zdist_lpdf(NumericVector x, double mu, double sigma, double a, double b) {
  NumericVector l1    = Rcpp::dnorm( x, mu, sigma, false);
  NumericVector l2    = Rcpp::dnorm(-x, mu, sigma, false);

  double l1_1  = R::pnorm(b, mu, sigma, true, false);
  double l1_2  = R::pnorm(a, mu, sigma, true, false);

  double l2_1  = R::pnorm(-a, mu, sigma, true, false);
  double l2_2  = R::pnorm(-b, mu, sigma, true, false);

  NumericVector L = log(l1 + l2) - log(l1_1-l1_2+l2_1-l2_2);
  return L;
}
// [[Rcpp::export(.tdist_lpdf)]]
NumericVector tdist_lpdf(NumericVector x, double mu, double df, double a, double b) {
  NumericVector l1    = Rcpp::dnt( x, df, mu, false);
  NumericVector l2    = Rcpp::dnt(-x, df, mu, false);
  
  double l1_1  = R::pnt(b, df, mu, true, false);
  double l1_2  = R::pnt(a, df, mu, true, false);
  
  double l2_1  = R::pnt(-a, df, mu, true, false);
  double l2_2  = R::pnt(-b, df, mu, true, false);
  
  NumericVector L = log(l1 + l2) - log(l1_1-l1_2+l2_1-l2_2);
  return L;
}
// [[Rcpp::export(.zdist_pdf)]]
NumericVector zdist_pdf(NumericVector x, double mu, double sigma, double a, double b) {
  NumericVector L = zdist_lpdf(x, mu, sigma, a, b);
  return exp(L);
}
// [[Rcpp::export(.zdist_cens_lpdf)]]
double zdist_cens_lpdf(double lb, double ub, double mu, double sigma, double a, double b) {
  
  double l1  = R::pnorm( ub, mu, sigma, true, false) - R::pnorm( lb, mu, sigma, true, false);
  double l2  = R::pnorm(-lb, mu, sigma, true, false) - R::pnorm(-ub, mu, sigma, true, false);

  double l1_1  = R::pnorm(b, mu, sigma, true, false);
  double l1_2  = R::pnorm(a, mu, sigma, true, false);
  
  double l2_1  = R::pnorm(-a, mu, sigma, true, false);
  double l2_2  = R::pnorm(-b, mu, sigma, true, false);
  
  double L = log(l1 + l2) - log(l1_1-l1_2+l2_1-l2_2);
  return L;
}
// [[Rcpp::export(.tdist_pdf)]]
NumericVector tdist_pdf(NumericVector x, double mu, double df, double a, double b) {
  NumericVector L = tdist_lpdf(x, mu, df, a, b);
  return exp(L);
}
NumericVector trunc_normal_lpdf(NumericVector x, double mu, double sigma, double a, double b) {
  double cdf_a = R::pnorm(a, mu, sigma, true, false);
  double cdf_b = R::pnorm(b, mu, sigma, true, false);

  NumericVector L = dnorm(x, mu, sigma, true);

  L = L - log(cdf_b - cdf_a);
  return L;
}

double trunc_normal_E(double mu, double sigma, double a, double b) {

  double alfa = (a-mu)/sigma;
  double beta = (b-mu)/sigma;

  double E = mu + sigma*( (R::dnorm(alfa, 0, 1, false) - R::dnorm(beta, 0, 1, false)) / (R::pnorm(beta, 0, 1, true, false) - R::pnorm(alfa, 0, 1, true, false))  );

  return E;
}

// [[Rcpp::export(.dirichlet_rng)]]
NumericVector dirichlet_rng(NumericVector alpha){
  NumericVector random_value (alpha.length());

  for(int i = 0; i < alpha.length(); i++){
    random_value[i] = R::rgamma(alpha[i], 1);
  }
  random_value = random_value/sum(random_value);

  return random_value;
}
NumericVector random_mu(NumericVector mu_alpha, double mu_max){
  NumericVector new_mu  = (mu_alpha.size());
  NumericVector weights = cumsum(dirichlet_rng(mu_alpha));
  weights = 1 - weights;
  for(int i = 0; i < new_mu.length(); i++){
    new_mu[new_mu.length() - (i+1)] = weights[i];
  }
  new_mu = new_mu * mu_max;
  return new_mu;
}
NumericMatrix compute_u_log_lik(NumericVector x, NumericVector mu, NumericVector sigma, double a, double b){
  NumericMatrix ll(x.size(), mu.size());

  for(int k = 0; k < mu.size(); k++){
    ll(_,k) = zdist_lpdf(x,mu[k],sigma[k],a,b);
  }
  return ll;
}
NumericMatrix weight_u_log_lik(NumericMatrix ull, NumericVector theta){
  NumericMatrix ll(ull.nrow(), ull.ncol());

  for(int k = 0; k < ull.ncol(); k++){
    ll(_,k) = ull(_,k) + log(theta[k]);
  }
  return ll;
}
NumericMatrix compute_log_lik(NumericVector x, NumericVector mu, NumericVector sigma, double a, double b, NumericVector theta){
  NumericMatrix ll(x.size(), mu.size());

  for(int k = 0; k < mu.size(); k++){
    ll(_,k) = trunc_normal_lpdf(x,mu[k],sigma[k],a,b) + log(theta[k]);
  }
  return ll;
}
double sum_finite(NumericMatrix ll){
  double s = 0;

  for(int k = 0; k < ll.ncol(); k++){
    LogicalVector inf_check = is_infinite(ll(_,k));
    NumericVector temp_ll = ll( _ ,k);
    temp_ll = temp_ll[!inf_check];
    s += sum(temp_ll);
  }
  return s;
}
NumericMatrix exp_matrix(NumericMatrix ll){
  NumericMatrix l (ll.nrow(), ll.ncol());
  for(int k = 0; k < ll.ncol(); k++){
    l(_,k) = exp(ll(_,k));
  }
  return(l);
}
NumericVector compute_l_row_sum(NumericMatrix l){
  NumericVector l_row_sum (l.nrow());
  for(int i = 0; i < l.nrow(); i++){
    l_row_sum[i] = sum(l(i,_));
  }
  return(l_row_sum);
}
NumericMatrix compute_p(NumericMatrix l, NumericVector l_row_sum){

  NumericMatrix p (l.nrow(), l.ncol());
  for(int i = 0; i < l.nrow(); i++){
    p(i,_) = l(i,_) / l_row_sum[i];
  }
  return(p);
}
NumericVector update_theta(NumericMatrix p){
  NumericVector new_theta (p.ncol());

  for(int k = 0; k < p.ncol(); k++){
    new_theta[k] = sum(p(_,k)) / p.nrow();
  }
  return(new_theta);
}
NumericVector bound_mu(NumericVector mu, double lower, double upper){
  NumericVector new_mu = ifelse(mu < lower, lower, mu);
  new_mu = ifelse(mu > upper, upper, mu);
  return new_mu;
}
NumericVector update_mu(NumericMatrix p, NumericVector x, NumericVector mu, NumericVector sigma, double a, double b){
  NumericVector new_mu = mu;

  for(int k = 1; k < p.ncol(); k ++){
    new_mu[k] = sum( p(_,k) * x  ) / sum( p(_,k) ) - trunc_normal_E(0, sigma[k], a - mu[k] , b - mu[k]);
  }
  new_mu = bound_mu(new_mu, 0, b + 2);
  return(new_mu);
}
NumericVector select_x(NumericVector x, double a, double b){
  LogicalVector x_true1 = x > a;
  LogicalVector x_true2 = x <= b;
  NumericVector x_new  = x[x_true1 & x_true2];
  return x_new;
}
double get_prop_high(NumericVector x, double a, double b){
  
  LogicalVector x_sig_true = x > a;
  NumericVector x_sig      = x[x_sig_true];
  
  LogicalVector x_high_true = x > b;
  NumericVector x_high      = x[x_high_true];
  
  double prop_high = (1.0 * x_high.length()) / (1.0 * x_sig.length());
  return prop_high;
}
// With point data tail membership is observed. Its maximized binomial
// log-likelihood is constant in theta, so only the reported objective needs it.
double exact_tail_loglik(double h, int n_low){
  if (h == 0 || h == 1) return 0;
  return n_low * (std::log1p(-h) + h / (1 - h) * std::log(h));
}
// A resample can contain only high results, or no informative results at all.
// In the first case h = 1 and the conditional weights drop out of ERR/EDR.
// In the second, NA marks an undefined draw for the bootstrap caller.
List empty_low_fit(NumericVector mu, NumericVector sigma, NumericVector theta, double h){
  return List::create(_["iter"] = 0, _["Q"] = (h == 1 ? 0.0 : NA_REAL),
                      _["mu"] = mu, _["weights"] = theta, _["sigma"] = sigma,
                      _["prop_high"] = (h == 1 ? 1.0 : NA_REAL));
}
// [[Rcpp::export(.zcurve_EM_fit_RCpp)]]
List zcurve_EM_fit_RCpp(NumericVector x, int type, NumericVector mu, NumericVector sigma, NumericVector theta, double a, double b, double sig_level,
                 int max_iter, double criterion) {

  double prop_high = get_prop_high(x, a, b);
  x = select_x(x,a,b);
  if (!x.size()) return empty_low_fit(mu, sigma, theta, prop_high);
  
  
  NumericMatrix log_lik (x.size(), mu.size());
  NumericMatrix lik (x.size(), mu.size());
  NumericVector l_row_sum (mu.size());
  NumericMatrix p (x.size(), mu.size());
  NumericVector Q (max_iter+1);

  int i= 0;

  // likelihood at the starting values
  log_lik   = compute_log_lik(x, mu, sigma, a, b, theta);
  lik       = exp_matrix(log_lik);
  l_row_sum = compute_l_row_sum(lik);
  Q[i]      = sum(log(l_row_sum));

  do{
    // E-step
    p         = compute_p(lik,l_row_sum);

    // M-step
    theta = update_theta(p);
    if(type == 2){
      mu = update_mu(p, x, mu, sigma, a, b);
    }

    // likelihood at the updated parameters
    log_lik   = compute_log_lik(x, mu, sigma, a, b, theta);
    lik       = exp_matrix(log_lik);
    l_row_sum = compute_l_row_sum(lik);

    Q[i+1] = sum(log(l_row_sum));
    ++i;

  } while ((fabs(Q[i]-Q[i-1]) >= criterion) && (i < max_iter));

  List ret;
  ret["iter"]      = i;
  ret["Q"]         = Q[i] + exact_tail_loglik(prop_high, x.size());
  ret["mu"]        = mu;
  ret["weights"]   = theta;
  ret["sigma"]     = sigma;
  ret["prop_high"] = prop_high;

  return ret;
}
// Log-likelihood on the simplex. At its maximum, every component score
// is at most the total observation weight (equality for positive masses).
// Compensated (Neumaier) summation: with hundreds of thousands of reports, plain
// sums of the scores carry roundoff larger than the convergence tolerance.
struct Sum {
  double s = 0, c = 0;
  void add(double x) {
    const double t = s + x;
    c += std::abs(s) >= std::abs(x) ? (s - t) + x : (x - t) + s;
    s = t;
  }
  double get() const { return std::isfinite(s) ? s + c : s; }
};

// score[k] = sum_i w_i f_ki / p_i, the gradient; resp[k] = mass[k] * score[k], the
// EM responsibilities, accumulated directly because score[k] can overflow when
// mass[k] is tiny while resp[k] stays finite.
double mixture_loglik(const NumericMatrix& density, const NumericVector& weight,
                      int n, const NumericVector& mass, NumericVector score,
                      NumericVector resp = NumericVector(0)) {
  const int M = mass.size();
  std::vector<Sum> sc(score.size() ? M : 0), rs(resp.size() ? M : 0);
  Sum Q;
  for (int i = 0; i < n; ++i) {
    double prob = 0;
    for (int k = 0; k < M; ++k) prob += density(k,i) * mass[k];
    if (!(prob > 0)) return R_NegInf;
    Q.add(weight[i] * std::log(prob));
    for (int k = 0; k < (int) sc.size(); ++k) sc[k].add(weight[i] * (density(k,i) / prob));
    for (int k = 0; k < (int) rs.size(); ++k) rs[k].add(weight[i] * (density(k,i) * mass[k] / prob));
  }
  for (int k = 0; k < (int) sc.size(); ++k) score[k] = sc[k].get();
  for (int k = 0; k < (int) rs.size(); ++k) resp[k] = rs[k].get();
  return Q.get();
}

// Solve the small dense system A x = b by Gaussian elimination with partial
// pivoting. A is m x m in row-major order; the solution overwrites b.
bool solve_small(std::vector<double>& A, std::vector<double>& b, int m) {
  for (int c = 0; c < m; ++c) {
    int pivot = c;
    for (int r = c + 1; r < m; ++r)
      if (std::abs(A[r*m+c]) > std::abs(A[pivot*m+c])) pivot = r;
    if (!(std::abs(A[pivot*m+c]) > 1e-300)) return false;
    if (pivot != c) {
      for (int k = 0; k < m; ++k) std::swap(A[c*m+k], A[pivot*m+k]);
      std::swap(b[c], b[pivot]);
    }
    for (int r = c + 1; r < m; ++r) {
      const double f = A[r*m+c] / A[c*m+c];
      for (int k = c; k < m; ++k) A[r*m+k] -= f * A[c*m+k];
      b[r] -= f * b[c];
    }
  }
  for (int r = m - 1; r >= 0; --r) {
    for (int k = r + 1; k < m; ++k) b[r] -= A[r*m+k] * b[k];
    b[r] /= A[r*m+r];
  }
  return true;
}

// EM crawls along the nearly flat likelihood, where EDR can still move by points
// while Q changes in the fifth decimal. With fixed components the log-likelihood is
// concave in the masses, so take a damped Newton step on the simplex instead.
// Free masses are the positive ones plus any zero mass whose score exceeds the
// total (the likelihood rises if it grows), so a component at zero can return.
// A step that reaches the boundary sets that mass to exactly zero. Mass `fixed`
// (-1 for none) is held at its value: a tail share that is observed, not estimated.
// Returns the new Q. Moves mass along the segment toward the vertex of the free
// component with the largest score (a Frank-Wolfe step). EM cannot revive a zero
// weight, and the Newton step can fail when density ratios overflow its Hessian or
// when a tiny weight limits its step to below roundoff.
double vertex_step(NumericVector& mass, const NumericVector& score, double Q,
                   const NumericMatrix& density, const NumericVector& weight, int n, int fixed) {
  int best = -1;
  double free_mass = 0, free_resp = 0;
  for (int k = 0; k < mass.size(); ++k) {
    if (k == fixed) continue;
    if (best < 0 || score[k] > score[best]) best = k;
    if (mass[k] > 0) { free_mass += mass[k]; free_resp += mass[k] * score[k]; }
  }
  if (best < 0 || !(score[best] > free_resp / free_mass)) return Q;  // no ascent direction
  NumericVector trial(mass.size()), no_score(0);
  for (double t = .5; t > 1e-12; t /= 2) {
    for (int k = 0; k < mass.size(); ++k)
      trial[k] = k == fixed ? mass[k] : (1 - t) * mass[k] + (k == best ? t * free_mass : 0);
    const double Q_new = mixture_loglik(density, weight, n, trial, no_score);
    if (Q_new > Q) {
      mass = clone(trial);
      return Q_new;
    }
  }
  return Q;
}

// Returns false, leaving mass unchanged, when no step improves Q.
bool newton_step(NumericVector& mass, const NumericVector& score, double total, double Q,
                 const NumericMatrix& density, const NumericVector& weight, int n, int fixed,
                 double& Q_new) {
  const int M = mass.size();
  std::vector<int> free;
  for (int k = 0; k < M; ++k)
    if (k != fixed && (mass[k] > 0 || score[k] > total)) free.push_back(k);
  for (;;) {
    const int f = free.size();
    // shortcut: the dense solve costs O(n f^2 + f^3); large custom grids fall back to
    // EM and vertex steps. Upgrade to a limited-memory or working-set solve if needed.
    if (f < 2 || f > 30) return false;
    // KKT system of the quadratic model: [H -1; 1' 0] [d; nu] = [-g; 0].
    std::vector<double> A((f+1)*(f+1), 0.0), d(f+1, 0.0), r(f);
    for (int i = 0; i < n; ++i) {
      if (weight[i] == 0) continue;
      double prob = 0;
      for (int k = 0; k < M; ++k) prob += density(k,i) * mass[k];
      // Ratios before products: prob * prob can underflow for small densities.
      for (int a = 0; a < f; ++a) r[a] = density(free[a],i) / prob;
      for (int a = 0; a < f; ++a)
        for (int b = 0; b <= a; ++b)
          A[a*(f+1)+b] -= weight[i] * r[a] * r[b];
    }
    for (int a = 0; a < f; ++a) {
      for (int b = 0; b < a; ++b) A[b*(f+1)+a] = A[a*(f+1)+b];
      A[a*(f+1)+a] -= 1e-10 * std::abs(A[a*(f+1)+a]) + 1e-12;  // keep H negative definite
      A[a*(f+1)+f] = -1;
      A[f*(f+1)+a] = 1;
      d[a] = -score[free[a]];
    }
    if (!solve_small(A, d, f + 1)) return false;
    // Products of large density ratios can overflow the Hessian.
    for (int a = 0; a < f; ++a) if (!std::isfinite(d[a])) return false;
    // A zero mass the model wants to shrink further stays at zero.
    bool dropped = false;
    for (int a = f - 1; a >= 0; --a)
      if (mass[free[a]] == 0 && d[a] <= 0) { free.erase(free.begin() + a); dropped = true; }
    if (dropped) continue;

    double alpha = 1;
    int blocking = -1;
    for (int a = 0; a < f; ++a)
      if (d[a] < 0 && -mass[free[a]] / d[a] < alpha) { alpha = -mass[free[a]] / d[a]; blocking = a; }
    NumericVector no_score(0), trial(M);
    for (int halvings = 0; halvings < 40; ++halvings, alpha /= 2, blocking = -1) {
      trial = clone(mass);
      for (int a = 0; a < f; ++a) trial[free[a]] = std::max(0.0, mass[free[a]] + alpha * d[a]);
      if (blocking >= 0) trial[free[blocking]] = 0;
      // Renormalize the free masses only, so a fixed mass keeps its exact value.
      double held = 0, moved = 0;
      for (int k = 0; k < M; ++k) (k == fixed ? held : moved) += trial[k];
      for (int a = 0; a < f; ++a) trial[free[a]] *= (1 - held) / moved;
      // A zero direction, or steps below roundoff, cannot improve Q.
      bool same = true;
      for (int k = 0; k < M && same; ++k) same = trial[k] == mass[k];
      if (same) return false;
      Q_new = mixture_loglik(density, weight, n, trial, no_score);
      if (Q_new > Q) {
        mass = trial;
        return true;
      }
    }
    return false;
  }
}
// Issue #43: fit K in-range masses and the mass above b on one simplex.
// All starts and resamples, including clustered fits, use this same likelihood.
// Split a bounded crossing only after resampling the original observation.
List fit_censored(NumericVector x, NumericVector x_w, NumericVector lb, NumericVector ub,
                  NumericVector b_w, NumericVector mu, NumericVector sigma, NumericVector theta,
                  double a, double b, int max_iter, double criterion) {
  if (max_iter < 0) stop("The maximum number of iterations must be non-negative.");
  const int K = mu.size();
  // Each column is one report, plus one aggregate column for known high mass.
  // Columns are scaled by their largest density so tiny densities do not overflow
  // weight / prob; log_scale restores the reported log-likelihood.
  int in_range_count = 0;
  for (int i = 0; i < x.size(); ++i) if (x[i] > a && x[i] <= b) ++in_range_count;
  NumericMatrix density(K + 1, in_range_count + lb.size() + 1);
  NumericVector weight(density.ncol());
  int n = 0;
  double high = 0, ambiguous = 0, log_scale = 0;

  NumericVector in_range = select_x(x, a, b);
  NumericMatrix exact = compute_u_log_lik(in_range, mu, sigma, a, b);
  for (int i = 0; i < x.size(); ++i) {
    if (x[i] > b) {
      high += x_w[i];
    } else if (x[i] > a) {
      double top = R_NegInf;
      for (int k = 0; k < K; ++k) top = std::max(top, exact(n,k));
      if (!std::isfinite(top)) top = 0;
      for (int k = 0; k < K; ++k)
        density(k,n) = std::exp(exact(n,k) - top);
      log_scale += x_w[i] * top;
      weight[n++] = x_w[i];
    }
  }

  for (int i = 0; i < lb.size(); ++i) {
    if (lb[i] >= b) {
      high += b_w[i];
      continue;
    }
    if (std::isinf(ub[i]) && lb[i] == a)
      continue; // P(Z >= a | selected) = 1 for every set of weights.
    const bool open = std::isinf(ub[i]) && std::isfinite(b);

    double low_weight = b_w[i];
    if (open) {
      // The interval contains ALL of the high class. Its posterior share is
      // updated by EM along with the K finite-range responsibilities.
      density(K,n) = 1;
      ambiguous += b_w[i];
    } else if (ub[i] > b) {
      // A finite crossing contains only part of the unmodelled tail. Use a
      // locally uniform density on the reported z interval as an approximation:
      // symmetric rounding at b contributes half a report on either side.
      low_weight *= (b - lb[i]) / (ub[i] - lb[i]);
      high += b_w[i] - low_weight;
    }
    std::vector<double> lpdf(K);
    double top = open ? 0 : R_NegInf;
    for (int k = 0; k < K; ++k) {
      lpdf[k] = zdist_cens_lpdf(lb[i], std::min(b,ub[i]), mu[k], sigma[k], a, b);
      top = std::max(top, lpdf[k]);
    }
    if (!std::isfinite(top)) top = 0;
    for (int k = 0; k < K; ++k) density(k,n) = std::exp(lpdf[k] - top);
    if (open) density(K,n) = std::exp(-top);
    log_scale += low_weight * top;
    weight[n++] = low_weight;
  }
  if (high > 0) {
    density(K,n) = 1;
    weight[n++] = high;
  }
  const double total = sum(weight);
  if (total == 0) return empty_low_fit(mu, sigma, theta, NA_REAL);
  if (high == total) return empty_low_fit(mu, sigma, theta, 1);

  // Start inside the simplex when there is unresolved tail membership, even
  // if no exact result exceeds b. EM cannot revive a component started at zero.
  double h = (high + 0.5 * ambiguous) / total;
  NumericVector mass(K + 1);
  for (int k = 0; k < K; ++k)
    mass[k] = (1 - h) * (ambiguous > 0 ? std::max(theta[k], 1e-12) : theta[k]);
  mass[K] = h;
  mass = mass / sum(mass);

  // An observed tail share is known exactly and stays fixed.
  const int fixed = ambiguous > 0 ? -1 : K;
  double Q = 0, previous = R_NegInf;
  int iter = 0;
  bool stalled = false;
  int retries = 0;
  // Best point before a pruning retry, returned unless the retry does at least as well.
  double best_Q = R_NegInf;
  NumericVector best_mass;
  NumericVector score(K + 1), resp(K + 1);
  for (;;) {
    Q = mixture_loglik(density, weight, n, mass, score, resp);
    if (!std::isfinite(Q) && iter == 0) {
      // A start can put zero weight on the only component that can explain a
      // report; retry once from equal free weights, keeping a fixed tail share.
      // From the known tail share, not the failed weights, which can be NaN when an
      // all-zero Dirichlet draw underflows.
      const double free_mass = fixed < 0 ? 1 : 1 - h;
      for (int k = 0; k <= K; ++k) mass[k] = k == fixed ? h : free_mass / (fixed < 0 ? K + 1 : K);
      Q = mixture_loglik(density, weight, n, mass, score, resp);
    }
    if (!std::isfinite(Q))
      stop("Zero likelihood for an informative report; check interval widths and component settings.");
    // By concavity, the largest directional derivative toward a vertex of the free
    // face bounds the remaining gain in log-likelihood. Small successive changes on
    // their own can miss a flat ridge, where EDR still moves by points.
    double free_mass = 0, free_resp = 0, top = R_NegInf;
    for (int k = 0; k <= K; ++k) {
      if (k == fixed) continue;
      free_mass += mass[k];
      free_resp += resp[k];
      top = std::max(top, score[k]);
    }
    const double gap = free_mass > 0 ? top - free_resp / free_mass : 0;
    // stalled: no update could raise Q in double precision, so the remaining gain
    // is below roundoff even if the score gap is not.
    if (iter < max_iter && stalled && gap > criterion && retries++ <= K) {
      // A tiny positive weight can cap every step below roundoff. Set such weights
      // to zero (losing a negligible amount of Q) so the boundary steps can work.
      NumericVector pruned = clone(mass), no_score(0);
      bool changed = false;
      for (int k = 0; k <= K; ++k)
        if (k != fixed && pruned[k] > 0 && pruned[k] < 1e-10 * free_mass) { pruned[k] = 0; changed = true; }
      if (changed) {
        double kept = 0;
        for (int k = 0; k <= K; ++k) if (k != fixed) kept += pruned[k];
        for (int k = 0; k <= K; ++k) if (k != fixed) pruned[k] *= free_mass / kept;
        // Keep the old weights if a pruned component was the only one explaining a report.
        if (std::isfinite(mixture_loglik(density, weight, n, pruned, no_score))) {
          if (Q > best_Q) {
            best_Q = Q;
            best_mass = clone(mass);
          }
          mass = pruned;
          stalled = false;
          continue;
        }
      }
    }
    if (iter == max_iter || stalled ||
        (iter > 0 && std::abs(Q - previous) < criterion && gap <= criterion))
      break;
    previous = Q;
    // An EM step, then a Newton step from there. EM moves a near-zero weight in one
    // step where Newton crawls; Newton finishes where EM crawls. Neither lowers Q.
    mass = resp / sum(resp);
    double Q_step = mixture_loglik(density, weight, n, mass, score), Q_newton = R_NegInf;
    const bool moved = newton_step(mass, score, total, Q_step, density, weight, n, fixed, Q_newton);
    if (moved) Q_step = Q_newton;
    if (!(Q_newton > Q)) {
      // Newton failed or did not beat the start of the iteration (rounded EM steps
      // can lose ground): try the vertex step from the better of the two points.
      if (moved) mixture_loglik(density, weight, n, mass, score);  // else still current
      Q_step = vertex_step(mass, score, Q_step, density, weight, n, fixed);
    }
    stalled = !(Q_step > Q);
    ++iter;
  }
  if (best_Q > Q) {
    Q = best_Q;
    mass = best_mass;
  }

  // Existing estimate and plot methods take weights conditional on Z <= b.
  NumericVector conditional = clone(theta);
  double low_mass = 0;
  for (int k = 0; k < K; ++k) low_mass += mass[k];
  if (low_mass > 0)
    for (int k = 0; k < K; ++k) conditional[k] = mass[k] / low_mass;
  return List::create(_["iter"] = iter, _["Q"] = Q + log_scale, _["mu"] = mu,
                      _["weights"] = conditional, _["sigma"] = sigma,
                      _["prop_high"] = mass[K] / (low_mass + mass[K]));
}

// Exact scores are the censored likelihood without censored reports: the high
// column carries the observed tail count, matching exact_tail_loglik.
// [[Rcpp::export(.zcurve_EM_fit_fast_RCpp)]]
List zcurve_EM_fit_fast_RCpp(NumericVector x, NumericVector mu, NumericVector sigma, NumericVector theta, double a, double b, double sig_level,
                 int max_iter, double criterion) {
  return fit_censored(x, NumericVector(x.size(), 1.0), NumericVector(0), NumericVector(0), NumericVector(0),
                      mu, sigma, theta, a, b, max_iter, criterion);
}

// [[Rcpp::export(.zcurve_EMc_fit_fast_RCpp)]]
List zcurve_EMc_fit_fast_RCpp(NumericVector x, NumericVector lb, NumericVector ub,
                              NumericVector mu, NumericVector sigma, NumericVector theta, double a, double b, double sig_level,
                              int max_iter, double criterion) {
  return fit_censored(x, NumericVector(x.size(), 1.0), lb, ub, NumericVector(lb.size(), 1.0),
                      mu, sigma, theta, a, b, max_iter, criterion);
}

// [[Rcpp::export(.zcurve_EMc_fit_fast_w_RCpp)]]
List zcurve_EMc_fit_fast_w_RCpp(NumericVector x, NumericVector x_w, NumericVector lb, NumericVector ub, NumericVector b_w,
                                NumericVector mu, NumericVector sigma, NumericVector theta, double a, double b, double sig_level,
                                int max_iter, double criterion) {
  return fit_censored(x, x_w, lb, ub, b_w, mu, sigma, theta, a, b, max_iter, criterion);
}

// [[Rcpp::export(.zcurve_EM_start_RCpp)]]
List zcurve_EM_start_RCpp(NumericVector x, int type, int K,
                   NumericVector mu, NumericVector sigma,NumericVector mu_alpha, double mu_max,
                   NumericVector theta_alpha,
                   double a, double b, double sig_level,
                   int fit_reps, int max_iter, double criterion) {

  NumericMatrix mu_reps        (fit_reps, K);
  NumericMatrix weights_reps   (fit_reps, K);
  IntegerVector iter_reps      (fit_reps);
  NumericVector Q_reps         (fit_reps);
  NumericVector prop_high_reps (fit_reps);

  NumericVector temp_theta  (K);
  NumericVector temp_mu     (K);

  NumericVector new_mu      (K);
  NumericVector new_weights (K);
  int new_iter;
  double new_Q;
  double new_prop_high;

  for(int i = 0; i < fit_reps; i++){
    temp_theta = dirichlet_rng(theta_alpha);
    if(type == 1){
      temp_mu = mu;
    }else if(type == 2){
      temp_mu = random_mu(mu_alpha, mu_max);
    }

    List temp_fit = zcurve_EM_fit_RCpp(x, type, temp_mu, sigma, temp_theta, a, b, sig_level,
                                max_iter, criterion);

    new_mu        = temp_fit["mu"];
    new_weights   = temp_fit["weights"];
    new_iter      = temp_fit["iter"];
    new_Q         = temp_fit["Q"];
    new_prop_high = temp_fit["prop_high"];

    mu_reps(i,_)      = new_mu;
    weights_reps(i,_) = new_weights;
    iter_reps[i]      = new_iter;
    Q_reps[i]         = new_Q;
    prop_high_reps[i] = new_prop_high;
  }

  List ret;
  ret["iter"]      = iter_reps;
  ret["Q"]         = Q_reps;
  ret["mu"]        = mu_reps;
  ret["weights"]   = weights_reps;
  ret["prop_high"] = prop_high_reps;

  return ret;
}

// [[Rcpp::export(.zcurve_EM_boot_RCpp)]]
List zcurve_EM_boot_RCpp(NumericVector x, int type,
                  NumericVector mu, NumericVector sigma, NumericVector theta,
                  double a, double b, double sig_level,
                  int bootstrap, double prop_boot, int max_iter, double criterion){

  
  NumericMatrix mu_reps       (bootstrap, mu.size());
  NumericMatrix weights_reps  (bootstrap, mu.size());
  IntegerVector iter_reps     (bootstrap);
  NumericVector Q_reps        (bootstrap);
  NumericVector prop_high_reps (bootstrap);

  NumericVector temp_x;

  NumericVector new_mu      (mu.size());
  NumericVector new_weights (mu.size());
  int new_iter;
  double new_Q;
  double new_prop_high;
  
  // M-out-of-N bootstrap
  int m_size = std::round(x.size() * prop_boot);

  for(int i = 0; i < bootstrap; i++){
    temp_x = sample(x, m_size, true);

    List temp_fit = zcurve_EM_fit_RCpp(temp_x, type, mu, sigma, theta, a, b, sig_level,
                                max_iter, criterion);

    new_mu        = temp_fit["mu"];
    new_weights   = temp_fit["weights"];
    new_iter      = temp_fit["iter"];
    new_Q         = temp_fit["Q"];
    new_prop_high = temp_fit["prop_high"];

    mu_reps(i,_)      = new_mu;
    weights_reps(i,_) = new_weights;
    iter_reps[i]      = new_iter;
    Q_reps[i]         = new_Q;
    prop_high_reps[i] = new_prop_high;
  }

  List ret;
  ret["iter"]      = iter_reps;
  ret["Q"]         = Q_reps;
  ret["mu"]        = mu_reps;
  ret["weights"]   = weights_reps;
  ret["prop_high"] = prop_high_reps;

  return ret;
}

// [[Rcpp::export(.zcurve_EM_start_fast_RCpp)]]
List zcurve_EM_start_fast_RCpp(NumericVector x, int K,
                   NumericVector mu, NumericVector sigma, NumericVector mu_alpha, double mu_max,
                   NumericVector theta_alpha,
                   double a, double b, double sig_level,
                   int fit_reps, int max_iter, double criterion) {

  NumericMatrix mu_reps        (fit_reps, K);
  NumericMatrix weights_reps   (fit_reps, K);
  IntegerVector iter_reps      (fit_reps);
  NumericVector Q_reps         (fit_reps);
  NumericVector prop_high_reps (fit_reps);

  NumericVector temp_theta  (K);
  NumericVector temp_mu     (K);

  NumericVector new_mu      (K);
  NumericVector new_weights (K);
  int new_iter;
  double new_Q;
  double new_prop_high;

  for(int i = 0; i < fit_reps; i++){
    temp_theta = dirichlet_rng(theta_alpha);
    temp_mu    = mu;

    List temp_fit = zcurve_EM_fit_fast_RCpp(x, temp_mu, sigma, temp_theta, a, b, sig_level,
                                max_iter, criterion);

    new_mu        = temp_fit["mu"];
    new_weights   = temp_fit["weights"];
    new_iter      = temp_fit["iter"];
    new_Q         = temp_fit["Q"];
    new_prop_high = temp_fit["prop_high"];

    mu_reps(i,_)      = new_mu;
    weights_reps(i,_) = new_weights;
    iter_reps[i]      = new_iter;
    Q_reps[i]         = new_Q;
    prop_high_reps[i] = new_prop_high;
  }

  List ret;
  ret["iter"]      = iter_reps;
  ret["Q"]         = Q_reps;
  ret["mu"]        = mu_reps;
  ret["weights"]   = weights_reps;
  ret["prop_high"] = prop_high_reps;

  return ret;
}

// [[Rcpp::export(.zcurve_EM_boot_fast_RCpp)]]
List zcurve_EM_boot_fast_RCpp(NumericVector x,
                  NumericVector mu, NumericVector sigma, NumericVector theta,
                  double a, double b, double sig_level,
                  int bootstrap, double prop_boot, int max_iter, double criterion){
  NumericMatrix mu_reps        (bootstrap, mu.size());
  NumericMatrix weights_reps   (bootstrap, mu.size());
  IntegerVector iter_reps      (bootstrap);
  NumericVector Q_reps         (bootstrap);
  NumericVector prop_high_reps (bootstrap);

  NumericVector temp_x;

  NumericVector new_mu      (mu.size());
  NumericVector new_weights (mu.size());
  int new_iter;
  double new_Q;
  double new_prop_high;

  // M-out-of-N bootstrap
  int m_size = std::round(x.size() * prop_boot);

  for(int i = 0; i < bootstrap; i++){
    temp_x = sample(x, m_size, true);

    List temp_fit = zcurve_EM_fit_fast_RCpp(temp_x, mu, sigma, theta, a, b, sig_level,
                                max_iter, criterion);

    new_mu        = temp_fit["mu"];
    new_weights   = temp_fit["weights"];
    new_iter      = temp_fit["iter"];
    new_Q         = temp_fit["Q"];
    new_prop_high = temp_fit["prop_high"];

    mu_reps(i,_)      = new_mu;
    weights_reps(i,_) = new_weights;
    iter_reps[i]      = new_iter;
    Q_reps[i]         = new_Q;
    prop_high_reps[i] = new_prop_high;
  }

  List ret;
  ret["iter"]      = iter_reps;
  ret["Q"]         = Q_reps;
  ret["mu"]        = mu_reps;
  ret["weights"]   = weights_reps;
  ret["prop_high"] = prop_high_reps;

  return ret;
}

// [[Rcpp::export(.zcurve_EMc_start_fast_RCpp)]]
List zcurve_EMc_start_fast_RCpp(NumericVector x,  NumericVector lb, NumericVector ub, int K,
                               NumericVector mu, NumericVector sigma, NumericVector mu_alpha, double mu_max,
                               NumericVector theta_alpha,
                               double a, double b, double sig_level,
                               int fit_reps, int max_iter, double criterion) {
  
  NumericMatrix mu_reps        (fit_reps, K);
  NumericMatrix weights_reps   (fit_reps, K);
  IntegerVector iter_reps      (fit_reps);
  NumericVector Q_reps         (fit_reps);
  NumericVector prop_high_reps (fit_reps);
  
  NumericVector temp_theta  (K);
  NumericVector temp_mu     (K);
  
  NumericVector new_mu      (K);
  NumericVector new_weights (K);
  int new_iter;
  double new_Q;
  double new_prop_high;
  
  for(int i = 0; i < fit_reps; i++){
    temp_theta = dirichlet_rng(theta_alpha);
    temp_mu    = mu;
    
    List temp_fit = zcurve_EMc_fit_fast_RCpp(x, lb, ub, temp_mu, sigma, temp_theta, a, b, sig_level,
                                            max_iter, criterion);
    
    new_mu        = temp_fit["mu"];
    new_weights   = temp_fit["weights"];
    new_iter      = temp_fit["iter"];
    new_Q         = temp_fit["Q"];
    new_prop_high = temp_fit["prop_high"];
    
    mu_reps(i,_)      = new_mu;
    weights_reps(i,_) = new_weights;
    iter_reps[i]      = new_iter;
    Q_reps[i]         = new_Q;
    prop_high_reps[i] = new_prop_high;
  }
  
  List ret;
  ret["iter"]      = iter_reps;
  ret["Q"]         = Q_reps;
  ret["mu"]        = mu_reps;
  ret["weights"]   = weights_reps;
  ret["prop_high"] = prop_high_reps;
  
  return ret;
}

// [[Rcpp::export(.zcurve_EMc_boot_fast_RCpp)]]
List zcurve_EMc_boot_fast_RCpp(NumericVector x, NumericVector lb, NumericVector ub, IntegerVector indx,
                              NumericVector mu, NumericVector sigma, NumericVector theta,
                              double a, double b, double sig_level,
                              int bootstrap, double prop_boot, int max_iter, double criterion){
  NumericMatrix mu_reps        (bootstrap, mu.size());
  NumericMatrix weights_reps   (bootstrap, mu.size());
  IntegerVector iter_reps      (bootstrap);
  NumericVector Q_reps         (bootstrap);
  NumericVector prop_high_reps (bootstrap);
  
  IntegerVector temp_indx;
  LogicalVector is_temp_indx_x;
  LogicalVector is_temp_indx_b;
  IntegerVector temp_indx_x;
  IntegerVector temp_indx_b;
  NumericVector temp_x;
  NumericVector temp_lb;
  NumericVector temp_ub;
  
  NumericVector new_mu      (mu.size());
  NumericVector new_weights (mu.size());
  int new_iter;
  double new_Q;
  double new_prop_high;
  
  // M-out-of-N bootstrap
  int m_size = std::round((x.size() + lb.size()) * prop_boot);
  
  for(int i = 0; i < bootstrap; i++){
    
    temp_indx   = sample(indx, m_size, true);
    
    is_temp_indx_x = temp_indx > 0;
    is_temp_indx_b = temp_indx < 0;
    
    temp_indx_x = temp_indx[is_temp_indx_x];
    temp_indx_b = temp_indx[is_temp_indx_b];
    
    temp_x   = x[temp_indx_x-1];
    
    temp_lb  = lb[temp_indx_b*(-1)-1];    
    temp_ub  = ub[temp_indx_b*(-1)-1];
    
    List temp_fit = zcurve_EMc_fit_fast_RCpp(temp_x, temp_lb, temp_ub, mu, sigma, theta, a, b, sig_level,
                                            max_iter, criterion);
    
    new_mu        = temp_fit["mu"];
    new_weights   = temp_fit["weights"];
    new_iter      = temp_fit["iter"];
    new_Q         = temp_fit["Q"];
    new_prop_high = temp_fit["prop_high"];
    
    mu_reps(i,_)      = new_mu;
    weights_reps(i,_) = new_weights;
    iter_reps[i]      = new_iter;
    Q_reps[i]         = new_Q;
    prop_high_reps[i] = new_prop_high;
  }
  
  List ret;
  ret["iter"]      = iter_reps;
  ret["Q"]         = Q_reps;
  ret["mu"]        = mu_reps;
  ret["weights"]   = weights_reps;
  ret["prop_high"] = prop_high_reps;
  
  return ret;
}
// [[Rcpp::export(.zcurve_EMc_boot_fast_w_RCpp)]]
List zcurve_EMc_boot_fast_w_RCpp(NumericVector x, NumericVector x_w, NumericVector lb, NumericVector ub, NumericVector b_w, IntegerVector indx,
                                 NumericVector mu, NumericVector sigma, NumericVector theta,
                                 double a, double b, double sig_level,
                                 int bootstrap, double prop_boot, int max_iter, double criterion){
  NumericMatrix mu_reps        (bootstrap, mu.size());
  NumericMatrix weights_reps   (bootstrap, mu.size());
  IntegerVector iter_reps      (bootstrap);
  NumericVector Q_reps         (bootstrap);
  NumericVector prop_high_reps (bootstrap);
  
  IntegerVector temp_indx;
  LogicalVector is_temp_indx_x;
  LogicalVector is_temp_indx_b;
  IntegerVector temp_indx_x;
  IntegerVector temp_indx_b;
  NumericVector temp_x;
  NumericVector temp_x_w;
  NumericVector temp_lb;
  NumericVector temp_ub;
  NumericVector temp_b_w;
  
  NumericVector new_mu      (mu.size());
  NumericVector new_weights (mu.size());
  int new_iter;
  double new_Q;
  double new_prop_high;
  
  // M-out-of-N bootstrap
  int m_size = std::round((x.size() + lb.size()) * prop_boot);
  
  for(int i = 0; i < bootstrap; i++){
    
    temp_indx   = sample(indx, m_size, true);
    
    is_temp_indx_x = temp_indx > 0;
    is_temp_indx_b = temp_indx < 0;
    
    temp_indx_x = temp_indx[is_temp_indx_x];
    temp_indx_b = temp_indx[is_temp_indx_b];
    
    temp_x   = x[temp_indx_x-1];
    temp_x_w = x_w[temp_indx_x-1];

    temp_lb  = lb[temp_indx_b*(-1)-1];    
    temp_ub  = ub[temp_indx_b*(-1)-1];
    temp_b_w = b_w[temp_indx_b*(-1)-1];
    
    List temp_fit = zcurve_EMc_fit_fast_w_RCpp(temp_x, temp_x_w, temp_lb, temp_ub, temp_b_w, mu, sigma, theta, a, b, sig_level,
                                             max_iter, criterion);
    
    new_mu        = temp_fit["mu"];
    new_weights   = temp_fit["weights"];
    new_iter      = temp_fit["iter"];
    new_Q         = temp_fit["Q"];
    new_prop_high = temp_fit["prop_high"];
    
    mu_reps(i,_)      = new_mu;
    weights_reps(i,_) = new_weights;
    iter_reps[i]      = new_iter;
    Q_reps[i]         = new_Q;
    prop_high_reps[i] = new_prop_high;
  }
  
  List ret;
  ret["iter"]      = iter_reps;
  ret["Q"]         = Q_reps;
  ret["mu"]        = mu_reps;
  ret["weights"]   = weights_reps;
  ret["prop_high"] = prop_high_reps;
  
  return ret;
}

// Profile likelihood intervals for EDR and ERR (exact scores, fixed means).
// With x the selected shares of the K in-range components and of the class above b,
// the exact-score log-likelihood is a mixture on one simplex (the tail column is 1 for
// scores above b and 0 otherwise), and EDR and ERR are linear in x: 1/EDR = sum(x*d1)
// and ERR = sum(x*d2). The likelihood region {Q >= Q_max - cutoff/2} is convex, so an
// endpoint of a linear target c'x maximizes Q - s*c'x for the s at which Q reaches
// that bound.

// Maximize F = Q - sum(tilt*mass) on the simplex. The free masses are the positive ones
// and any zero mass whose tilted score exceeds the current multiplier. Concavity makes
// the largest tilted score minus the multiplier a bound on the remaining gain in F.
double maximize_tilted(NumericVector& mass, const NumericVector& tilt, const NumericMatrix& density,
                       const NumericVector& weight, int n, double tol, int max_iter, double crawl_gap) {
  const int M = mass.size();
  NumericVector score(M), no_score(0);
  auto F = [&](const NumericVector& m, NumericVector sc) {
    double v = mixture_loglik(density, weight, n, m, sc);
    for (int k = 0; k < M; ++k) v -= tilt[k] * m[k];
    return v;
  };
  double Fv = F(mass, score);
  for (int iter = 0; iter < max_iter; ++iter) {
    Rcpp::checkUserInterrupt();
    const double F_start = Fv;
    std::vector<double> g(M);
    double nu = 0, top = R_NegInf;
    for (int k = 0; k < M; ++k) { g[k] = score[k] - tilt[k]; nu += mass[k] * g[k]; top = std::max(top, g[k]); }
    if (top - nu <= tol) break;
    const bool near = top - nu <= crawl_gap;  // remaining gain in F is at most the gap
    bool moved = false;
    // Newton step on the free face: [H 1; 1' 0] [d; -nu] = [-g; 0].
    std::vector<int> free;
    for (int k = 0; k < M; ++k) if (mass[k] > 0 || g[k] > nu) free.push_back(k);
    // H is built once: dropping a mass below only removes its row and column.
    const int f0 = free.size();
    std::vector<double> H(f0 * f0, 0.0), r(f0);
    std::vector<int> row(f0);  // row of H for each free mass
    for (int a = 0; a < f0; ++a) row[a] = a;
    for (int i = 0; i < n && f0 >= 2; ++i) {
      if (weight[i] == 0) continue;
      double prob = 0;
      for (int k = 0; k < M; ++k) prob += density(k,i) * mass[k];
      for (int a = 0; a < f0; ++a) r[a] = density(free[a],i) / prob;
      for (int a = 0; a < f0; ++a)
        for (int b = 0; b <= a; ++b) H[a*f0+b] -= weight[i] * r[a] * r[b];
    }
    while (free.size() >= 2) {
      const int f = free.size();
      std::vector<double> A((f+1)*(f+1), 0.0), d(f+1, 0.0);
      for (int a = 0; a < f; ++a) {
        for (int b = 0; b <= a; ++b) A[a*(f+1)+b] = A[b*(f+1)+a] = H[row[a]*f0+row[b]];
        A[a*(f+1)+a] -= 1e-10 * std::abs(A[a*(f+1)+a]) + 1e-12;
        A[a*(f+1)+f] = -1;
        A[f*(f+1)+a] = 1;
        d[a] = -g[free[a]];
      }
      if (!solve_small(A, d, f + 1)) break;
      bool finite = true, dropped = false;
      for (int a = 0; a < f; ++a) finite = finite && std::isfinite(d[a]);
      if (!finite) break;
      for (int a = f - 1; a >= 0; --a)
        if (mass[free[a]] == 0 && d[a] <= 0) {
          free.erase(free.begin() + a);
          row.erase(row.begin() + a);
          dropped = true;
        }
      if (dropped) continue;
      double alpha = 1;
      int blocking = -1;
      for (int a = 0; a < f; ++a)
        if (d[a] < 0 && -mass[free[a]] / d[a] < alpha) { alpha = -mass[free[a]] / d[a]; blocking = a; }
      NumericVector trial(M);
      for (int halvings = 0; halvings < 40 && !moved; ++halvings, alpha /= 2, blocking = -1) {
        trial = clone(mass);
        for (int a = 0; a < f; ++a) trial[free[a]] = std::max(0.0, mass[free[a]] + alpha * d[a]);
        if (blocking >= 0) trial[free[blocking]] = 0;
        trial = trial / sum(trial);
        const double Ft = F(trial, no_score);
        if (Ft > Fv) { mass = trial; Fv = Ft; moved = true; }
      }
      break;
    }
    if (!moved) {
      // Step toward the vertex with the largest tilted score (revives a zero weight).
      int best = 0;
      for (int k = 1; k < M; ++k) if (g[k] > g[best]) best = k;
      NumericVector trial(M);
      for (double t = 1; t > 1e-14 && !moved; t /= 2) {
        for (int k = 0; k < M; ++k) trial[k] = (1 - t) * mass[k] + (k == best ? t : 0);
        const double Ft = F(trial, no_score);
        if (Ft > Fv) { mass = clone(trial); Fv = Ft; moved = true; }
      }
    }
    if (!moved) break;  // no update raises F in double precision
    Fv = F(mass, score);
    // A crawl along a flat ridge: gains far below the tolerance cannot move an endpoint.
    if (near && Fv - F_start < 1e-3 * tol) break;
  }
  return mixture_loglik(density, weight, n, mass, no_score);
}

// [[Rcpp::export(.zcurve_EM_profile_RCpp)]]
List zcurve_EM_profile_RCpp(NumericVector x, NumericVector mu, double a, double b,
                            NumericMatrix coef, double cutoff, double tol, int max_iter) {
  const int K = mu.size(), M = K + 1;
  if (coef.nrow() != M) stop("coef needs one row per component and one for the class above b.");
  NumericVector in_range = select_x(x, a, b);
  double high = 0;
  for (int i = 0; i < x.size(); ++i) if (x[i] > b) high += 1;
  const int n_low = in_range.size();
  NumericMatrix density(M, n_low + 1);
  NumericVector weight(n_low + 1);
  NumericMatrix ll = compute_u_log_lik(in_range, mu, NumericVector(K, 1.0), a, b);
  double log_scale = 0;
  for (int i = 0; i < n_low; ++i) {
    double top = R_NegInf;
    for (int k = 0; k < K; ++k) top = std::max(top, ll(i,k));
    if (!std::isfinite(top)) top = 0;
    for (int k = 0; k < K; ++k) density(k,i) = std::exp(ll(i,k) - top);  // per-row scale: Q differences unchanged
    log_scale += top;
    weight[i] = 1;
  }
  int n = n_low;
  if (high > 0) { density(K,n) = 1; weight[n++] = high; }
  if (n == 0) stop("No significant z-scores.");

  // Resolve the likelihood well inside the permitted drop, also for small levels.
  tol = std::min(tol, cutoff / 2 * 1e-4);
  NumericVector mle(M, 1.0 / M), zero(M);
  // Stop a crawl once the remaining gain is a negligible part of the likelihood budget.
  const double crawl_gap = cutoff / 2 * 1e-3;
  const double Q_max = maximize_tilted(mle, zero, density, weight, n, tol, max_iter, crawl_gap);
  const double n_total = n_low + high;
  NumericVector est(coef.ncol()), lower(coef.ncol()), upper(coef.ncol());
  NumericMatrix lower_w(M, coef.ncol()), upper_w(M, coef.ncol());
  NumericVector at;  // weights at the last endpoint

  // Smallest c'x on the region, for a linear target c.
  auto endpoint = [&](NumericVector c) -> double {  // sum() of sugar is lazy: force a double
    const double scale = max(abs(c)), extreme = min(c), budget = cutoff / 2;
    NumericVector tilt(M), mass = clone(mle), mass_lo, mass_hi;
    // Solve for the log tilt ls at which the likelihood drop uses the whole budget. The drop is
    // nearly quadratic in the tilt, so h = log(drop / budget) is nearly linear in ls with slope 2.
    double ls = .5 * std::log(n_total * cutoff), lo = R_NegInf, hi = R_PosInf, h_lo = 0, h_hi = 0;
    double widen = std::log(2.0);
    int side = 0;
    for (int it = 0; it < 200; ++it) {
      const double s = std::exp(ls);
      for (int k = 0; k < M; ++k) tilt[k] = s * c[k] / scale;
      const double drop = Q_max - maximize_tilted(mass, tilt, density, weight, n, tol, max_iter, crawl_gap);
      if (std::abs(drop - budget) < 10 * tol) break;
      const double h = std::log(std::max(drop, 1e-3 * tol) / budget);
      if (h < 0) {
        // Over the whole simplex the target is smallest at the vertex with the smallest
        // coefficient, so if the weights reach that value inside the region it is the endpoint.
        // Otherwise the optimum approaches that vertex as the tilt grows, and the bound binds.
        if (!std::isfinite(hi) && (ls > std::log(1e280) ||
            sum(mass * c) <= extreme + 1e-12 * std::max(1.0, std::abs(extreme)))) break;
        lo = ls; h_lo = h; mass_lo = clone(mass);
        if (side == 1) h_hi /= 2;
        side = 1;
      } else {
        // A tiny budget can make even the smallest tilt overshoot.
        if (!std::isfinite(lo) && ls < std::log(1e-120)) { mass = clone(mle); break; }
        hi = ls; h_hi = h; mass_hi = clone(mass);
        if (side == -1) h_lo /= 2;
        side = -1;
      }
      if (std::isfinite(lo) && std::isfinite(hi)) {  // Illinois regula falsi
        if (hi - lo <= 1e-6) {
          // The optimum jumps at this tilt (e.g. repeated scores), so every mixture of the two
          // solutions is optimal there: take the one that uses the whole budget.
          double t_lo = 0, t_hi = 1;
          for (int half = 0; half < 50; ++half) {
            const double t = (t_lo + t_hi) / 2;
            mass = (1 - t) * mass_lo + t * mass_hi;
            (Q_max - mixture_loglik(density, weight, n, mass, NumericVector(0)) <= budget ? t_lo : t_hi) = t;
          }
          mass = (1 - t_lo) * mass_lo + t_lo * mass_hi;
          break;
        }
        ls = hi - h_hi * (hi - lo) / (h_hi - h_lo);
      } else {                                       // quadratic step, at least doubling each time
        const double step = std::max(std::min(std::abs(h) / 2, std::log(1e3)), widen);
        ls += h < 0 ? step : -step;
        widen *= 2;
      }
    }
    at = clone(mass);
    return sum(mass * c);
  };
  for (int j = 0; j < coef.ncol(); ++j) {
    NumericVector c = coef(_, j);
    est[j] = sum(mle * c);
    lower[j] = endpoint(c);
    lower_w(_, j) = at;
    upper[j] = -endpoint(-c);
    upper_w(_, j) = at;
  }
  return List::create(_["estimate"] = est, _["lower"] = lower, _["upper"] = upper,
                      _["weights"] = mle, _["lower_weights"] = lower_w,
                      _["upper_weights"] = upper_w, _["Q"] = Q_max + log_scale);
}

/*
  double get_loglik(NumericVector x, NumericVector mu, NumericVector sigma, NumericVector theta, double a, double b) {

  NumericMatrix log_lik   = compute_log_lik(x, mu, sigma, a, b, theta);
  NumericMatrix lik       = exp_matrix(log_lik);
  NumericVector l_row_sum = compute_l_row_sum(lik);
  NumericMatrix p         = compute_p(lik,l_row_sum);

  double  Q = sum(log(l_row_sum));

  return Q;
}
*/
