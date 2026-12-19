// Bayesian z-curve, continuous Dirichlet process on power.
#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numeric>
#include <utility>
#include <vector>

namespace {

double log_add(double a, double b) {
  if (a == R_NegInf) return b;
  if (b == R_NegInf) return a;
  return std::max(a, b) + std::log1p(std::exp(-std::abs(a - b)));
}

double Phi(double x) { return R::pnorm(x, 0, 1, true, false); }

// Log mass for N(0,1) between ordered endpoints. Subtract on the smaller tail.
double log_interval(double a, double b) {
  if (a > 0) return log_interval(-b, -a);
  double hi = R::pnorm(b, 0, 1, true, true);
  double lo = R::pnorm(a, 0, 1, true, true);
  return hi + std::log(-std::expm1(lo - hi));
}

// Folded normal likelihood for an exact score or a censoring interval.
struct Observation {
  double lo, hi;
  int count;
  bool use_log;

  double kernel(double m) const {
    if (lo != hi) {
      const double v = log_add(log_interval(lo - m, hi - m), log_interval(-hi - m, -lo - m));
      return use_log ? v : std::exp(v);
    }
    if (use_log)
      return log_add(R::dnorm(lo, m, 1, true), R::dnorm(-lo, m, 1, true));
    double a = lo - m, b = lo + m;
    return M_1_SQRT_2PI * (std::exp(-.5 * a * a) + (lo * m > 20 ? 0 : std::exp(-.5 * b * b)));
  }
};

struct Atom {
  double mu, power, miss, joint, scaled;
  std::vector<double> density;
};

// Independent normal and uniform coordinates. A particle retains the continuous locations,
// including their expensive kernels, across resampling and unchanged proposals.
struct Stick {
  double location, remainder;
  std::shared_ptr<const Atom> atom;

  // A squared uniform is the residual fraction for concentration 1/2.
  // Fold the final remainder into this atom in both fitting and export.
  double take_mass(double& left) const {
    double next = left * remainder * remainder;
    if (next < 1e-12) next = 0;
    double mass = left - next;
    left = next;
    return mass;
  }
};

constexpr int max_atoms = 64;

struct State {
  double pi0;
  double log_target, power, miss, joint;
  int active;
  double no_selection;
  std::shared_ptr<const std::vector<double>> dens;
  double y, np, nm, nj;
  double roundoff;
};

struct Particle : State {
  std::array<Stick, max_atoms> sticks;
  int ancestor;
};

double uniform() { return R::runif(0, 1); }

void refresh(Stick& s) {
  s.location = R::rnorm(0, 1);
  s.remainder = uniform();
  s.atom.reset();
}

struct Model {
  double alpha, cut, fixed_weight, shape, prior_no_selection;
  int n_sig, n_low, count_only;
  bool strata, mixed, extreme, plain;
  std::vector<double> nodes, weights;
  std::vector<Observation> obs;
  Atom zero;
  std::vector<double> base;

  // Invert the two-sided normal power by bisection. The one-sided
  // inversion bounds the NCP from above.
  double ncp(double log_miss, double miss) const {
    double lo = 0, hi = cut - R::qnorm(log_miss, 0, 1, true, true);
    if (hi <= 0) return hi / 2;
    if (log_miss > -30) {
      double m = hi;
      for (int j = 0; j < 60; ++j) {
        const double u = Phi(cut - m), v = Phi(-cut - m), f = u - v - miss;
        if (f > 0) lo = m; else hi = m;
        const double slope = M_1_SQRT_2PI * (std::exp(-.5*(cut+m)*(cut+m)) - std::exp(-.5*(cut-m)*(cut-m)));
        double next = slope < 0 ? m - f / slope : lo - 1;
        if (!(next > lo && next < hi)) next = (lo + hi) / 2;
        if (std::abs(next - m) < 1e-12 * (1 + m)) return next;
        m = next;
      }
      return m;
    }
    for (int j = 0; j < 42; ++j) {
      double mid = (lo + hi) / 2;
      if (log_interval(-cut - mid, cut - mid) > log_miss) lo = mid;
      else hi = mid;
    }
    return (lo + hi) / 2;
  }

  // Transform a normal coordinate to an arcsine draw on the power scale.
  // Compute both tails directly, even when power rounds to one.
  Atom atom(double xi) const {
    Atom a;
    double log_tail = R::pnorm(xi, 0, 1, false, true);
    double log_sine = log_tail < -20 ? std::log(M_PI_2) + log_tail :
      std::log(std::sin(M_PI_2 * std::exp(log_tail)));
    double log_miss = std::log1p(-alpha) + 2 * log_sine;
    a.miss = std::exp(log_miss);
    a.scaled = std::pow(std::sin(M_PI_2 * Phi(xi)), 2);
    a.power = alpha + (1 - alpha) * a.scaled;
    a.mu = xi == R_NegInf ? 0 : ncp(log_miss, a.miss);
    a.joint = std::pow(Phi(a.mu - cut), 2) + std::pow(Phi(-cut - a.mu), 2);
    a.density.reserve(obs.size());
    if (plain) {
      const double c = M_1_SQRT_2PI * std::exp(-.5 * a.mu * a.mu);
      for (size_t i = 0; i < obs.size(); ++i) {
        const double e = std::exp(obs[i].lo * a.mu);
        a.density.push_back(a.mu > 20 || obs[i].lo != obs[i].hi ? obs[i].kernel(a.mu) : c * base[i] * (e + 1 / e));
      }
    } else for (const auto& o : obs) a.density.push_back(o.kernel(a.mu));
    return a;
  }

  // log integral of a*w^(a+l-1)/(D+w*(1-D))^n for Beta(a,1) reporting.
  // Change variables to the reported nonsignificant probability. For k<=a
  // the beta shapes are invalid, so integrate on t = -log w instead.
  double log_integral(double d, double miss) const {
    double b = shape + n_low, k = n_sig - shape;
    if (miss < 1e-14) return std::log(shape / b);
    if (k > 0) {
      return std::log(shape) - k * std::log(d) - b * std::log(miss) +
        R::lbeta(b, k) + R::pbeta(miss, b, k, true, true);
    }
    double n = n_sig + n_low;
    auto log_f = [&](double t) {
      return -b * t - n * std::log(d + miss * std::exp(-t));
    };
    // A decreasing log-concave integrand. Find the point where it has
    // fallen by exp(-36) and bound the remaining relative tail by that amount.
    double end = 1 / b;
    while (log_f(end) > -36) end *= 2;
    double sum = 0;
    for (size_t j = 0; j < nodes.size(); ++j)
      sum += weights[j] * std::exp(log_f(nodes[j] * end));
    return std::log(shape * end * sum);
  }

  // Strata conditions on both counts. With a fixed reporting weight of
  // zero and no lower reports, this also covers significant-only sampling.
  double selection(double d, double miss, double& point) const {
    point = 0;
    double count = count_only ? count_only * std::log(miss) : 0;
    if (strata) return count - n_sig * std::log(d) - (n_low ? n_low * std::log(miss) : 0);
    if (fixed_weight >= 0) {
      point = fixed_weight == 1;
      return count + (n_low ? n_low * std::log(fixed_weight) : 0) -
        (n_sig + n_low) * std::log(d + fixed_weight * miss);
    }
    double log_weight = log_add(std::log(prior_no_selection),
                                std::log1p(-prior_no_selection) + log_integral(d, miss));
    point = prior_no_selection * std::exp(-log_weight);
    return count + log_weight;
  }

  // Recover the reporting-weight posterior after marginalizing it in SMC.
  double reporting_draw(double d, double miss, double u) const {
    if (fixed_weight >= 0) return fixed_weight;
    double b = shape + n_low, k = n_sig - shape;
    if (miss < 1e-14) return std::pow(u, 1 / b);
    if (k > 0) {
      double lp = R::pbeta(miss, b, k, true, true) + std::log(u);
      double t = R::qbeta(lp, b, k, true, true);
      return std::min(1.0, d * t / (miss * (1 - t)));
    }
    // Substitute w = bound*v in the integral for the conditional CDF.
    double log_target = std::log(u) + log_integral(d, miss);
    double lo = 0, hi = 1;
    for (int j = 0; j < 45; ++j) {
      double mid = (lo + hi) / 2, den = d + mid * miss;
      double cdf = b * std::log(mid) - (n_sig + n_low) * std::log(den) +
        log_integral(d / den, mid * miss / den);
      if (cdf < log_target) lo = mid;
      else hi = mid;
    }
    return (lo + hi) / 2;
  }

  // For the arcsine DP with concentration 1/2, Y = (D_positive-alpha)/
  // (1-alpha) is uniform. Tilting by 2Y gives density 2y. Multiplying Y by
  // a uniform non-null fraction gives density 2(1-y) in the mixed branch.
  // Full pass over the sticks for the non-null mixture.
  void mix(Particle& p) const {
    auto out = std::make_shared<std::vector<double>>(obs.size(), 0.0);
    std::vector<double>& dens = *out;
    for (size_t i = 0; i < obs.size(); ++i)
      if (obs[i].use_log) dens[i] = R_NegInf;
    double left = 1;
    p.y = p.np = p.nm = p.nj = 0;
    p.active = 0;
    p.roundoff = 0;
    while (left > 0) {
      if (p.active == max_atoms) Rcpp::stop("Dirichlet process remainder exceeds tolerance.");
      Stick& s = p.sticks[p.active++];
      if (!s.atom) s.atom = std::make_shared<Atom>(atom(s.location));
      const Atom& a = *s.atom;
      double mass = s.take_mass(left);
      p.y += mass * a.scaled; p.np += mass * a.power; p.nm += mass * a.miss; p.nj += mass * a.joint;
      if (plain) {
        const double* from = a.density.data(); double* to = dens.data(); const size_t n = obs.size();
        for (size_t i = 0; i < n; ++i) to[i] += mass * from[i];
      } else for (size_t i = 0; i < obs.size(); ++i) {
        if (obs[i].use_log) dens[i] = log_add(dens[i], std::log(mass) + a.density[i]);
        else dens[i] += mass * a.density[i];
      }
    }
    p.dens = out;
  }
  void finish(Particle& p) const {
    const std::vector<double>& dens = *p.dens;
    double pi = p.pi0;
    p.power = pi * alpha + (1 - pi) * p.np;
    p.miss = pi * (1 - alpha) + (1 - pi) * p.nm;
    p.joint = pi * alpha * alpha / 2 + (1 - pi) * p.nj;
    p.log_target = std::log(2 * p.y) + selection(p.power, p.miss, p.no_selection);
    if (plain) {
      double prod = 1;
      for (size_t i = 0; i < obs.size(); ++i) {
        const double v = pi * zero.density[i] + (1 - pi) * dens[i];
        if (obs[i].count == 1 && v > 1e-100) {
          prod *= v;
          if (prod < 1e-100) { p.log_target += std::log(prod); prod = 1; }
        } else p.log_target += obs[i].count * std::log(v);
      }
      p.log_target += std::log(prod);
    } else for (size_t i = 0; i < obs.size(); ++i) {
      double val = obs[i].use_log ?
        log_add(std::log(pi) + zero.density[i], std::log1p(-pi) + dens[i]) :
        std::log(pi * zero.density[i] + (1 - pi) * dens[i]);
      p.log_target += obs[i].count * val;
    }
    if (!std::isfinite(p.log_target))
      Rcpp::stop("Non-finite Bayesian likelihood. Check scores and interval endpoints.");
  }
  void evaluate(Particle& p) const { mix(p); finish(p); }
  // One location changed: swap that atom's contribution.
  void swap_atom(Particle& p, int j, const Atom& old) const {
    auto fresh = std::make_shared<Atom>(atom(p.sticks[j].location));
    const Atom& a = *fresh;
    p.sticks[j].atom = fresh;
    // The totals are cheap to add up again, so they never lose precision.
    double left = 1, mass = 0;
    p.y = p.np = p.nm = p.nj = 0;
    for (int k = 0; k < p.active; ++k) {
      const Stick& s = p.sticks[k];
      const double m = s.take_mass(left);
      if (k == j) mass = m;
      p.y += m * s.atom->scaled; p.np += m * s.atom->power; p.nm += m * s.atom->miss; p.nj += m * s.atom->joint;
    }
    auto out = std::make_shared<std::vector<double>>(*p.dens);
    double growth = 1;
    for (size_t i = 0; i < obs.size(); ++i) {
      const double before = (*out)[i], after = before + mass * (a.density[i] - old.density[i]);
      (*out)[i] = after;
      if (after < before) growth = after > 0 ? std::max(growth, before / after) : R_PosInf;
    }
    // Bound the relative roundoff since the last full sum. Add up again when it could matter.
    p.roundoff = (p.roundoff + 1e-15) * growth;
    if (!(p.roundoff < 1e-10)) return evaluate(p);
    p.dens = out;
    finish(p);
  }
};

// A reflected random walk or an independent refresh, both reversible for
// uniform coordinates. Choose stick indices independently of active length.
double move_uniform(double x, double step) {
  if (uniform() < .25) return uniform();
  double u = std::fmod(std::abs(x + R::rnorm(0, step)), 2.0);
  return u > 1 ? 2 - u : u;
}

int index_draw() {
  int j = 0;
  while (j + 1 < max_atoms && uniform() < .60) ++j;
  return j;
}

enum class Move { null_fraction, location, remainder, refresh_stick, largest_location };

Stick& largest_location(Particle& p) {
  auto first = p.sticks.begin();
  return *std::max_element(first, first + p.active, [](const Stick& a, const Stick& b) {
    return a.location < b.location;
  });
}

bool propose(Particle& p, Move move, double step, double& correction, int& changed, Stick& saved) {
  if (move == Move::null_fraction) {
    p.pi0 = move_uniform(p.pi0, step);
    return true;
  }

  // For extreme scores, also update the largest location. Reject rank
  // changes so that the reverse move selects the same stick.
  if (move == Move::largest_location) {
    Stick& stick = largest_location(p);
    double old = stick.location;
    changed = &stick - p.sticks.data(); saved = stick;
    stick.location += R::rnorm(0, .65);
    if (&largest_location(p) != &stick) return false;
    correction = .5 * (old * old - stick.location * stick.location);
    stick.atom.reset();
    return true;
  }

  int j = index_draw();
  if (j >= p.active) return false;
  Stick& stick = p.sticks[j];
  changed = j; saved = stick;
  if (move == Move::location) {
    double scale = uniform() < .5 ? step : .35;
    stick.location = std::sqrt(1 - scale * scale) * stick.location + scale * R::rnorm(0, 1);
    stick.atom.reset();
  } else if (move == Move::remainder) {
    stick.remainder = move_uniform(stick.remainder, step);
  } else {
    refresh(stick);
  }
  return true;
}

using Cloud = std::vector<Particle>;

// Advance as far as possible while retaining 70% effective sample size.
double advance(const Cloud& cloud, double current, std::vector<double>& weights,
               double& log_evidence) {
  int n = cloud.size();
  double top = cloud[0].log_target;
  for (const auto& p : cloud) top = std::max(top, p.log_target);
  double lo = current, hi = 1, next = 1;
  for (int iter = 0; iter < 60; ++iter) {
    double sum = 0, sum2 = 0;
    for (int i = 0; i < n; ++i) {
      double w = std::exp((next - current) * (cloud[i].log_target - top));
      weights[i] = w;
      sum += w;
      sum2 += w * w;
    }
    double ess = sum * sum / sum2;
    if (ess < .70 * n) {
      hi = next;
    } else if (next < 1 && ess >= .701 * n) {
      lo = next;
    } else {
      for (double& w : weights) w /= sum;
      log_evidence += (next - current) * top + std::log(sum / n);
      return next;
    }
    next = (lo + hi) / 2;
    if (next <= current) break;
  }
  Rcpp::stop("Unable to advance Bayesian integration.");
}

// Independent parent draws are needed for the family variance estimator.
// Copying a particle preserves its initial ancestor through all stages.
Cloud resample(const Cloud& cloud, const std::vector<double>& weights) {
  Cloud result;
  result.reserve(cloud.size());
  std::vector<double> cdf(weights.size());
  std::partial_sum(weights.begin(), weights.end(), cdf.begin());
  for (size_t i = 0; i < cloud.size(); ++i) {
    auto parent = std::upper_bound(cdf.begin(), cdf.end() - 1, uniform() * cdf.back());
    result.push_back(cloud[parent - cdf.begin()]);
  }
  return result;
}

// Export the same atoms used by the likelihood and recover the conditional
// reporting weights only after the last resampling step.
Rcpp::List posterior_draws(const Model& model, const Cloud& cloud, int stages,
                           double log_evidence, double acceptance) {
  int n = cloud.size();
  int k = 0;
  for (const auto& p : cloud) k = std::max(k, p.active);
  Rcpp::NumericMatrix mu(n, k), mass(n, k);
  Rcpp::IntegerVector ancestors(n);
  Rcpp::NumericVector pi0(n), w(n), point(n), power(n), joint(n);
  for (int i = 0; i < n; ++i) {
    const Particle& p = cloud[i];
    ancestors[i] = p.ancestor;
    pi0[i] = p.pi0;
    w[i] = model.reporting_draw(p.power, p.miss, uniform());
    point[i] = p.no_selection;
    power[i] = p.power;
    joint[i] = p.joint;
    double left = 1;
    for (int j = 0; j < p.active; ++j) {
      const Stick& s = p.sticks[j];
      mu(i, j) = s.atom->mu;
      mass(i, j) = s.take_mass(left);
    }
  }
  return Rcpp::List::create(
    Rcpp::_["mu"] = mu, Rcpp::_["mass"] = mass, Rcpp::_["pi0"] = pi0,
    Rcpp::_["w"] = w, Rcpp::_["point"] = point, Rcpp::_["power"] = power,
    Rcpp::_["joint"] = joint, Rcpp::_["stages"] = stages, Rcpp::_["ancestors"] = ancestors,
    Rcpp::_["log_evidence"] = log_evidence, Rcpp::_["acceptance"] = acceptance
  );
}

Rcpp::List sample_model(const Model& model, int n, int sweeps) {
  Cloud cloud(n);
  for (int i = 0; i < n; ++i) {
    Particle& p = cloud[i];
    p.ancestor = i + 1;
    p.pi0 = model.mixed ? uniform() : 0;
    for (auto& s : p.sticks) refresh(s);
    model.evaluate(p);
  }
  // Each sweep follows this order, independent of the number of active atoms.
  std::vector<Move> moves;
  if (model.mixed) moves.push_back(Move::null_fraction);
  moves.push_back(Move::location);
  moves.push_back(Move::remainder);
  moves.push_back(Move::refresh_stick);
  if (model.extreme) moves.push_back(Move::largest_location);

  std::vector<double> weights(n);
  double temperature = 0, log_evidence = 0, accepted = 0, proposed = 0;
  int stages = 0;
  while (temperature < 1) {
    if (++stages > 200) Rcpp::stop("Too many Bayesian integration stages.");
    temperature = advance(cloud, temperature, weights, log_evidence);
    cloud = resample(cloud, weights);
    double step = 1 / std::sqrt(1 + temperature * (model.n_sig + model.n_low));
    for (int i = 0; i < n; ++i) {
      if (i % 32 == 0) Rcpp::checkUserInterrupt();
      Particle& p = cloud[i];
      for (int s = 0; s < sweeps; ++s) {
        for (Move move : moves) {
          Particle& q = p;
          const State before = p;
          Stick stick;
          double correction = 0; int changed = -1;
          if (!propose(q, move, step, correction, changed, stick)) {
            if (changed >= 0) p.sticks[changed] = stick;
            continue;
          }
          if (move == Move::null_fraction) model.finish(q);
          else if (move == Move::location && model.plain) model.swap_atom(q, changed, *stick.atom);
          else model.evaluate(q);
          ++proposed;
          if (std::log(uniform()) < temperature * (q.log_target - before.log_target) + correction) {
            ++accepted;
          } else {
            static_cast<State&>(p) = before;
            if (changed >= 0) p.sticks[changed] = stick;
          }
        }
      }
    }
  }

  return posterior_draws(model, cloud, stages, log_evidence, accepted / proposed);
}

// All null has known EDR and ERR. Midpoint quantiles represent the weight
// posterior deterministically and require no particle updates.
Rcpp::List all_null(const Model& model, int n) {
  double d = model.alpha, point;
  double log_evidence = model.selection(d, 1 - d, point);
  for (size_t i = 0; i < model.obs.size(); ++i) {
    double value = model.zero.density[i];
    const Observation& obs = model.obs[i];
    log_evidence += obs.count * (obs.use_log ? value : std::log(value));
  }

  Rcpp::NumericVector w(n);
  for (int i = 0; i < n; ++i) w[i] = model.reporting_draw(d, 1 - d, (i + .5) / n);
  return Rcpp::List::create(
    Rcpp::_["mu"] = Rcpp::NumericMatrix(n, 1), Rcpp::_["mass"] = Rcpp::NumericMatrix(n, 1),
    Rcpp::_["pi0"] = Rcpp::NumericVector(n, 1.0), Rcpp::_["w"] = w,
    Rcpp::_["point"] = Rcpp::NumericVector(n, point),
    Rcpp::_["power"] = Rcpp::NumericVector(n, d),
    Rcpp::_["joint"] = Rcpp::NumericVector(n, d * d / 2),
    Rcpp::_["ancestors"] = Rcpp::IntegerVector(n, NA_INTEGER),
    Rcpp::_["log_evidence"] = log_evidence
  );
}

} // namespace

// [[Rcpp::export(.zcurve_bayes_RCpp)]]
Rcpp::List zcurve_bayes_RCpp(Rcpp::NumericMatrix observations, int n_sig, int n_low,
                             int count_only, Rcpp::List control, std::string branch) {
  Model model;
  model.alpha = control["sig_level"];
  model.cut = control["a"];
  model.shape = control["weight_shape"];
  model.fixed_weight = Rf_isNull(control["weight"]) ? -1 : Rcpp::as<double>(control["weight"]);
  model.prior_no_selection = control["prior_no_selection"];
  model.strata = Rcpp::as<std::string>(control["selection"]) == "strata";
  model.mixed = branch == "mixed";
  model.n_sig = n_sig;
  model.n_low = n_low;
  model.count_only = count_only;
  model.nodes = Rcpp::as<std::vector<double>>(control["nodes"]);
  model.weights = Rcpp::as<std::vector<double>>(control["weights"]);
  int n = control["particles"], sweeps = control["sweeps"];
  if (observations.ncol() != 3 || n < 1 || sweeps < 1 || model.nodes.size() != model.weights.size())
    Rcpp::stop("Invalid Bayesian sampler inputs.");

  // A location that explains an extreme score can underflow the density
  // of a small score. In such fits use log densities for every exact score.
  bool log_exact = false;
  for (int i = 0; i < observations.nrow(); ++i)
    if (observations(i, 0) > 30) log_exact = true;
  // Ordinary tail probabilities are safe unless the reports support very large means.
  bool log_tails = log_exact;
  for (int i = 0; i < observations.nrow(); ++i)
    if (observations(i, 0) > 10) log_tails = true;

  model.extreme = false;
  for (int i = 0; i < observations.nrow(); ++i) {
    double lo = observations(i, 0), hi = observations(i, 1);
    model.obs.push_back({lo, hi, int(observations(i, 2)), lo != hi ? log_tails : log_exact});
    // A right-censored extreme still informs the largest mixture location.
    if (lo > 6 || (hi == R_PosInf && lo > model.cut)) model.extreme = true;
  }
  model.plain = true;
  for (const auto& o : model.obs) { if (o.use_log) model.plain = false; model.base.push_back(std::exp(-.5 * o.lo * o.lo)); }
  model.zero = model.atom(R_NegInf);
  if (branch == "all_null") return all_null(model, n);
  if (branch != "mixed" && branch != "all_alternative")
    Rcpp::stop("Unknown Bayesian population model.");
  return sample_model(model, n, sweeps);
}
