context("profile likelihood intervals")

quarter <- seq(0, 6, .25)
rate_coef <- function(mu = quarter, alpha = .05) {
  p2 <- c(z_to_power(mu, alpha = alpha), 1)
  p1 <- c(z_to_power(mu, alpha = alpha, two.sided = FALSE), 1)
  cbind(EDR = 1 / p2, ERR = (p1^2 + (p2 - p1)^2) / p2)
}
# Exact-score log-likelihood on the quarter grid plus the class above b, written
# independently of the C++ code (folded normals truncated to a < |z| <= b).
loglik <- function(z, x, mu = quarter, a = stats::qnorm(.975), b = 6) {
  z  <- z[z > a]
  lo <- z[z <= b]
  f  <- vapply(mu, function(m) (stats::dnorm(lo, m) + stats::dnorm(-lo, m)) /
                 (stats::pnorm(b - m) - stats::pnorm(a - m) + stats::pnorm(-a - m) - stats::pnorm(-b - m)),
               numeric(length(lo)))
  sum(log(f %*% x[seq_along(mu)])) + if (any(z > b)) sum(z > b) * log(x[length(x)]) else 0
}
simulate_z <- function(n, mu, w) {
  a <- stats::qnorm(.975)
  m <- mu[sample.int(length(mu), n * 40, TRUE, w)]
  z <- abs(m + stats::rnorm(n * 40))  # selected results are the significant draws
  z <- z[z > a][seq_len(n)]
  z[!is.na(z)]
}

test_that("profile endpoints lie on the likelihood-ratio boundary", {
  set.seed(1)
  for (pop in list(list(c(0, 2, 4), c(.5, .35, .15)), list(2.2, 1), list(c(2.5, 4.5, 7), c(.3, .5, .2)))) {
    z <- simulate_z(300, pop[[1]], pop[[2]])
    fit <- zcurve:::.zcurve_EM_profile_RCpp(z, quarter, stats::qnorm(.975), 6, rate_coef(),
                                            stats::qchisq(.95, 1), 1e-6, 1000L)
    expect_equal(fit$Q, loglik(z, fit$weights), tolerance = 1e-8)
    for (j in 1:2) {
      for (side in c("lower", "upper")) {
        x <- fit[[paste0(side, "_weights")]][, j]
        expect_equal(sum(x), 1, tolerance = 1e-12)
        expect_true(all(x >= 0))
        expect_equal(sum(x * rate_coef()[, j]), fit[[side]][j], tolerance = 1e-12)
        # the endpoint is attained where the log-likelihood has dropped by cutoff / 2
        expect_equal(fit$Q - loglik(z, x), stats::qchisq(.95, 1) / 2, tolerance = 1e-4)
      }
      expect_true(fit$lower[j] <= fit$estimate[j] && fit$estimate[j] <= fit$upper[j])
    }
  }
})

test_that("the profile maximum matches the package EM on the same grid", {
  set.seed(2)
  z <- simulate_z(400, c(0, 1, 3), c(.6, .3, .1))
  em <- suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(mu = quarter)))
  fit <- zcurve:::.zcurve_EM_profile_RCpp(z, quarter, stats::qnorm(.975), 6, rate_coef(),
                                          stats::qchisq(.95, 1), 1e-6, 1000L)
  expect_equal(1 / fit$estimate[1], unname(em$coefficients["EDR"]), tolerance = 1e-4)
  expect_equal(fit$estimate[2], unname(em$coefficients["ERR"]), tolerance = 1e-4)
})

test_that("summary reports profile intervals for exact-score EM fits", {
  set.seed(3)
  z <- simulate_z(200, c(1, 3), c(.5, .5))
  fit <- suppressWarnings(zcurve(z, bootstrap = FALSE))
  s95 <- summary(fit)
  expect_equal(s95$model$ci_type, "profile likelihood")
  expect_true(all(is.finite(s95$coefficients[, c("l.CI", "u.CI")])))
  # intervals are nested in the confidence level
  s80 <- summary(fit, conf.level = .80)$coefficients
  s99 <- summary(fit, conf.level = .99)$coefficients
  expect_true(all(s99[, "l.CI"] <= s95$coefficients[, "l.CI"] & s95$coefficients[, "l.CI"] <= s80[, "l.CI"]))
  expect_true(all(s80[, "u.CI"] <= s95$coefficients[, "u.CI"] & s95$coefficients[, "u.CI"] <= s99[, "u.CI"]))
  # no bootstrap is needed, and p-values give the same interval
  fit_p <- suppressWarnings(zcurve(p = 2 * stats::pnorm(-z), bootstrap = FALSE))
  expect_equal(summary(fit_p)$coefficients, s95$coefficients, tolerance = 1e-5)  # separate EM fits
  # derived quantities follow the EDR interval
  all_tab <- summary(fit, all = TRUE)$coefficients
  expect_equal(unname(all_tab["Soric FDR", "u.CI"]),
               unname(((1 / s95$coefficients["EDR", "l.CI"]) - 1) * (.05 / .95)))
})

test_that("a large share above b stays inside the unit interval", {
  z <- c(seq(2.1, 5, length.out = 12), seq(6.2, 9, length.out = 30))
  tab <- summary(suppressWarnings(zcurve(z, bootstrap = FALSE)))$coefficients
  expect_true(all(tab[, "l.CI"] > 0 & tab[, "u.CI"] <= 1 + 1e-12))
  expect_true(all(tab[, "l.CI"] <= tab[, "Estimate"] & tab[, "Estimate"] <= tab[, "u.CI"]))
})

test_that("other fits keep bootstrap intervals", {
  set.seed(1)  # type = 2 fits fail on some datasets, with or without profile intervals
  z <- simulate_z(150, c(1, 3), c(.5, .5))
  # unit SDs and fixed means are required
  expect_null(summary(suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(sigma = rep(.9, 7)))))$model$ci_type)
  expect_null(summary(suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(type = 2))))$model$ci_type)
  expect_equal(summary(suppressWarnings(zcurve(z, method = "density", bootstrap = 20)))$model$ci_type, "bootstrap")
  # censored input
  cens <- suppressWarnings(zcurve(z = z, z.lb = c(2, 2.5), z.ub = c(2.5, 3), bootstrap = 20))
  expect_equal(summary(cens)$model$ci_type, "bootstrap")
  # explicit request
  fit <- suppressWarnings(zcurve(z, bootstrap = 20))
  expect_equal(summary(fit, ci = "bootstrap")$model$ci_type, "bootstrap")
  expect_error(summary(fit, ci = "wald"))
})

test_that("an endpoint whose bound binds only at a large tilt is found", {
  # Ten scores at 5.9: ERR rises by moving weight to the power-1 class above b, which
  # costs little likelihood. The upper limit must use that budget.
  fit <- zcurve:::.zcurve_EM_profile_RCpp(rep(5.9, 10), quarter, stats::qnorm(.975), 6, rate_coef(),
                                          stats::qchisq(.95, 1), 1e-6, 1000L)
  x <- fit$upper_weights[, 2]
  expect_gt(x[length(x)], .1)
  expect_equal(fit$Q - loglik(rep(5.9, 10), x), stats::qchisq(.95, 1) / 2, tolerance = 1e-4)
})

test_that("intervals starting at b count as known high results", {
  set.seed(5)
  z <- simulate_z(100, c(1, 3), c(.5, .5))
  z <- z[z < 6]
  known <- suppressWarnings(zcurve(z = c(z, 7, 8), bootstrap = FALSE))
  cens  <- suppressWarnings(zcurve(z = z, z.lb = c(6, 6), z.ub = c(Inf, Inf), bootstrap = FALSE))
  expect_equal(summary(cens)$model$ci_type, "profile likelihood")
  expect_equal(summary(cens)$coefficients, summary(known)$coefficients, tolerance = 1e-5)  # separate EM fits
})

test_that("fits without a linear estimand or finite grid fall back", {
  set.seed(6)
  z <- simulate_z(150, c(1, 3), c(.5, .5))
  expect_null(summary(suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(a = 2.2))))$model$ci_type)
  expect_null(summary(suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(b = Inf))))$model$ci_type)
})

test_that("intervals are stretched to include the estimate", {
  # scores around 3.65: the estimate on whole-number means misses the quarter-grid interval
  fit <- suppressWarnings(zcurve(seq(3.35, 3.95, length.out = 100), bootstrap = FALSE))
  raw <- zcurve:::.zcurve_EM_profile(fit)
  est <- coef(fit)[c("ERR", "EDR")]
  expect_true(any(est < raw[, 1] | est > raw[, 2]))
  expect_warning(tab <- summary(fit, all = TRUE)$coefficients, "outside its profile likelihood interval")
  expect_equal(unname(tab[c("ERR", "EDR"), "l.CI"]), unname(pmin(raw[, 1], est)))
  expect_equal(unname(tab[c("ERR", "EDR"), "u.CI"]), unname(pmax(raw[, 2], est)))
  expect_true(all(tab[, "l.CI"] <= tab[, "Estimate"] & tab[, "Estimate"] <= tab[, "u.CI"]))
})

test_that("means set by the user define the interval model", {
  set.seed(20)
  z <- simulate_z(200, 1.5, 1)
  for (mu in list(3:6, c(0, 1.1, 3), c(0, 1.5, 3), c(0, 3))) {
    fit <- suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(mu = mu)))
    expect_silent(s <- summary(fit))
    expect_equal(s$model$ci_type, "profile likelihood")
    tab <- s$coefficients
    expect_true(all(tab[, "l.CI"] <= tab[, "Estimate"] & tab[, "Estimate"] <= tab[, "u.CI"]))
    # rates that no mixture of these means can have are not in the interval
    rates <- cbind(ERR = rate_coef(mu)[, "ERR"], EDR = 1 / rate_coef(mu)[, "EDR"])
    expect_true(all(tab[, "l.CI"] >= apply(rates, 2, min) - 1e-9))
    direct <- zcurve:::.zcurve_EM_profile_RCpp(z, mu, stats::qnorm(.975), 6, rate_coef(mu),
                                               stats::qchisq(.95, 1), 1e-6, 1000L)
    expect_equal(unname(fit$profile_CI["ERR", ]), c(direct$lower[2], direct$upper[2]))
    for (j in 1:2) for (side in c("lower", "upper")) {
      drop <- direct$Q - loglik(z, direct[[paste0(side, "_weights")]][, j], mu = mu)
      at_limit <- abs(direct[[side]][j] - range(rate_coef(mu)[, j])) < 1e-9
      if (any(at_limit)) expect_lte(drop, stats::qchisq(.95, 1) / 2 + 1e-4)
      else expect_equal(drop, stats::qchisq(.95, 1) / 2, tolerance = 1e-4)
    }
  }
  fit$control$mu <- seq(0, 6, length.out = 61)  # too many means for the dense solve
  expect_null(zcurve:::.zcurve_EM_profile(fit))
})

test_that("estimate helpers return profile intervals without a bootstrap", {
  set.seed(7)
  fit <- suppressWarnings(zcurve(simulate_z(150, c(1, 3), c(.5, .5)), bootstrap = FALSE))
  tab <- summary(fit, all = TRUE)$coefficients
  expect_equal(unlist(EDR(fit)[c("l.CI", "u.CI")]), c(l.CI = tab["EDR", "l.CI"], u.CI = tab["EDR", "u.CI"]))
  expect_equal(unlist(ERR(fit)[c("l.CI", "u.CI")]), c(l.CI = tab["ERR", "l.CI"], u.CI = tab["ERR", "u.CI"]))
  expect_equal(unlist(Soric(fit)[c("l.CI", "u.CI")]), c(l.CI = tab["Soric FDR", "l.CI"], u.CI = tab["Soric FDR", "u.CI"]))
})

test_that("estimate helpers pass the interval type and level to summary", {
  set.seed(7)
  fit <- suppressWarnings(zcurve(simulate_z(150, c(1, 3), c(.5, .5)), bootstrap = 20))
  rows <- list(ERR = ERR, EDR = EDR, "Soric FDR" = Soric, "File Drawer R" = file_drawer_ration,
               "Expected N" = expected_n, "Missing N" = missing_n)
  for (arg in list(list(), list(ci = "bootstrap"), list(conf.level = .8))) {
    tab <- do.call(summary, c(list(fit, all = TRUE), arg))$coefficients
    for (row in names(rows))
      expect_equal(unlist(do.call(rows[[row]], c(list(fit), arg))[c("Estimate", "l.CI", "u.CI")]), tab[row, ])
  }
})

test_that("ignored or unavailable interval options give a warning", {
  set.seed(7)
  z <- simulate_z(150, c(1, 3), c(.5, .5))
  fit <- suppressWarnings(zcurve(z, bootstrap = 20))
  expect_silent(summary(fit))
  expect_warning(summary(fit, ERR.adj = 0), "apply only to bootstrap intervals")
  expect_silent(summary(fit, ci = "bootstrap", ERR.adj = 0, EDR.adj = 0))
  kd <- suppressWarnings(zcurve(z, method = "density", bootstrap = 20))
  expect_silent(summary(kd))
  expect_warning(summary(kd, ci = "profile"), "Returning bootstrap intervals")
  kd$boot <- NULL
  expect_warning(summary(kd, ci = "profile"), "estimates without intervals")
})

test_that("95% intervals are stored with the fit", {
  set.seed(7)
  fit <- suppressWarnings(zcurve(simulate_z(150, c(1, 3), c(.5, .5)), bootstrap = FALSE))
  expect_equal(fit$profile_CI, zcurve:::.zcurve_EM_profile(fit))
  fit$data <- NULL  # summary reads the stored intervals
  expect_equal(unname(summary(fit)$coefficients[, c("l.CI", "u.CI")]), unname(fit$profile_CI))
})

test_that("fits from older versions ask for a refit", {
  set.seed(7)
  fit <- suppressWarnings(zcurve(simulate_z(150, c(1, 3), c(.5, .5)), bootstrap = 20))
  old <- fit
  old$version <- old$profile_CI <- old$tail_at_b <- NULL
  old$data_censoring <- NULL  # absent before censoring was supported
  expect_error(summary(old), "Refit it")
  expect_error(EDR(old), "Refit it")
  expect_equal(summary(old, ci = "bootstrap")$coefficients, summary(fit, ci = "bootstrap")$coefficients)
  expect_equal(EDR(old, ci = "bootstrap"), EDR(fit, ci = "bootstrap"))
})

test_that("printed interval labels match the level and the rows", {
  set.seed(7)
  z <- simulate_z(150, c(1, 3), c(.5, .5))
  fit <- suppressWarnings(zcurve(z, bootstrap = FALSE))
  expect_output(print(summary(fit, conf.level = .995)), "ERR and EDR 99.5% CIs: profile likelihood.", fixed = TRUE)
  kd1 <- suppressWarnings(zcurve(z, method = "density", bootstrap = 20, control = list(model = "KD1")))
  expect_output(print(summary(kd1)), "\nERR 95% CIs: bootstrap.", fixed = TRUE)
})

test_that("annotated plots show profile intervals without a bootstrap", {
  set.seed(7)
  fit <- suppressWarnings(zcurve(simulate_z(150, c(1, 3), c(.5, .5)), bootstrap = FALSE))
  g <- suppressWarnings(plot(fit, annotation = TRUE, plot_type = "ggplot"))
  labels <- unlist(lapply(g$layers, function(l) if (is.data.frame(l$data)) as.character(l$data[["label"]])))
  edr <- format(round(summary(fit)$coefficients["EDR", "l.CI"], 2), nsmall = 2)
  expect_true(any(grepl(paste0("95% CI [", edr), labels, fixed = TRUE)))
})

test_that("the profile falls back when the quarter grid does not refine the fit", {
  set.seed(8)
  z <- simulate_z(150, c(1, 3), c(.5, .5))
  # b = 3 drops the fitted means 4, 5 and 6 from the quarter grid
  expect_null(summary(suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(b = 3))))$model$ci_type)
  # too many grid components for the dense solve
  expect_null(summary(suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(b = 20))))$model$ci_type)
  expect_null(summary(suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(b = 1e10))))$model$ci_type)
})

test_that("an invalid confidence level is rejected", {
  set.seed(9)
  fit <- suppressWarnings(zcurve(simulate_z(150, c(1, 3), c(.5, .5)), bootstrap = FALSE))
  expect_error(summary(fit, conf.level = NA_real_), "conf.level")
  expect_error(summary(fit, conf.level = 1.2), "conf.level")
})

test_that("endpoints are found when two tilts leave the same weights optimal", {
  # Codex review: with a strict significance level, mass stays on mean 6 at the first
  # tilts, yet moving weight to the class above b raises EDR within the likelihood budget.
  alpha <- 2 * stats::pnorm(-5.5)
  co <- rate_coef(alpha = alpha)
  fit <- zcurve:::.zcurve_EM_profile_RCpp(rep(5.9, 10), quarter, stats::qnorm(alpha / 2, lower.tail = FALSE), 6,
                                          co, stats::qchisq(.95, 1), 1e-6, 1000L)
  expect_gt(1 / fit$lower[1], .72)
})

test_that("small confidence levels give intervals around the estimate", {
  fit <- zcurve:::.zcurve_EM_profile_RCpp(rep(2.820989, 10), quarter, stats::qnorm(.975), 6, rate_coef(),
                                          stats::qchisq(.002, 1), 1e-6, 1000L)
  x <- fit$upper_weights[, 2]
  expect_gt(fit$upper[2], fit$estimate[2] + .01)
  expect_equal(fit$Q - loglik(rep(2.820989, 10), x), stats::qchisq(.002, 1) / 2, tolerance = 1e-3)
})

test_that("repeated scores give the exact endpoints", {
  # With n identical scores the likelihood region is one linear constraint on the simplex, so
  # every endpoint lies at a vertex or on an edge. The optimum can jump at a single tilt here.
  exact_range <- function(z, n, level, target) {
    f <- c((stats::dnorm(z, quarter) + stats::dnorm(-z, quarter)) /
             (stats::pnorm(6 - quarter) - stats::pnorm(stats::qnorm(.975) - quarter) +
                stats::pnorm(-stats::qnorm(.975) - quarter) - stats::pnorm(-6 - quarter)), 0)
    need <- max(f) * exp(-stats::qchisq(level, 1) / (2 * n))
    edges <- expand.grid(i = which(f >= need), j = which(f < need))
    t <- (need - f[edges$j]) / (f[edges$i] - f[edges$j])
    range(target[f >= need], t * target[edges$i] + (1 - t) * target[edges$j])
  }
  for (z in c(2, 2.820989, 5.9)) for (level in c(.002, .05, .95)) {
    fit <- zcurve:::.zcurve_EM_profile_RCpp(rep(z, 50), quarter, stats::qnorm(.975), 6, rate_coef(),
                                            stats::qchisq(level, 1), 1e-6, 1000L)
    for (j in 1:2)
      expect_equal(c(fit$lower[j], fit$upper[j]), exact_range(z, 50, level, rate_coef()[, j]), tolerance = 1e-4)
  }
})

test_that("endpoints are verified when coefficients span many orders of magnitude", {
  # Codex review: a = 9 makes 1/power range over ~1e19, so the normalized tilt is weak.
  alpha <- 2 * stats::pnorm(-9)
  mu <- seq(0, 14.75, by = .25)
  fit <- zcurve:::.zcurve_EM_profile_RCpp(rep(10.5, 10), mu, 9, 14.75, rate_coef(mu, alpha),
                                          stats::qchisq(.95, 1), 1e-6, 1000L)
  expect_gt(1 / fit$lower[1], .95)
})


test_that("very strict significance cutoffs fall back to the bootstrap", {
  # Codex review: the truncated density loses the upper tail beyond a = 5.
  fit <- suppressWarnings(zcurve(rep(c(9.5, 10, 11), 5), bootstrap = 10,
                                 control = list(sig_level = 2 * stats::pnorm(-9), b = 14.75, mu = seq(0, 14, 1))))
  expect_null(zcurve:::.zcurve_EM_profile(fit))
  expect_equal(summary(fit)$model$ci_type, "bootstrap")
})

clustered_profile <- function(z, id, conf.level = .95)
  zcurve:::.zcurve_EM_profile_clustered(z, id, quarter, list(a = stats::qnorm(.975), b = 6), rate_coef(), conf.level)

test_that("copying every result within its article leaves cluster-robust intervals unchanged", {
  # Five exact copies multiply the profile statistic and the sandwich design effect by five
  # and leave the Bell-McCaffrey df unchanged, so the endpoints must not move.
  set.seed(11)
  z <- simulate_z(60, c(0, 2, 4), c(.5, .35, .15))
  single <- clustered_profile(z, seq_along(z))
  copied <- clustered_profile(rep(z, each = 5), rep(seq_along(z), each = 5))
  expect_equal(unclass(copied)[, 1:2], unclass(single)[, 1:2], tolerance = 1e-4)
  expect_equal(attr(copied, "cluster")["S", ], 5 * attr(single, "cluster")["S", ], tolerance = 1e-6)
  expect_equal(attr(copied, "cluster")["df", ], attr(single, "cluster")["df", ], tolerance = 1e-6)
})

test_that("EDR uses the chi-square cutoff and ERR the F cutoff", {
  set.seed(17)
  z   <- simulate_z(40, c(0, 2, 4), c(.5, .35, .15))
  ci  <- suppressWarnings(clustered_profile(z, rep(1:10, each = 4)))  # each article has 10%
  adj <- attr(ci, "cluster")
  at  <- function(j, cutoff){
    f <- zcurve:::.zcurve_EM_profile_RCpp(z, quarter, stats::qnorm(.975), 6, rate_coef()[, j, drop = FALSE],
                                          max(cutoff * adj["S", j], stats::qchisq(.95, 1)), 1e-6, 1000L)
    c(f$lower, f$upper)
  }
  expect_equal(unname(ci["EDR", ]), 1 / rev(at(1, stats::qchisq(.95, 1))), tolerance = 1e-6)
  expect_equal(unname(ci["ERR", ]), at(2, stats::qf(.95, 1, adj["df", 2])), tolerance = 1e-6)
})

test_that("one result per article gives intervals close to the unclustered profile", {
  set.seed(12)
  z <- simulate_z(300, c(0, 1, 3), c(.6, .3, .1))
  plain <- zcurve:::.zcurve_EM_profile_RCpp(z, quarter, stats::qnorm(.975), 6, rate_coef(),
                                            stats::qchisq(.95, 1), 1e-6, 1000L)
  plain <- rbind(ERR = c(plain$lower[2], plain$upper[2]), EDR = 1 / c(plain$upper[1], plain$lower[1]))
  robust <- clustered_profile(z, seq_along(z))
  adj <- attr(robust, "cluster")
  expect_true(all(abs(adj["S", ] - 1) < .25))
  expect_true(all(adj["df", ] > 100))
  width <- (robust[, 2] - robust[, 1]) / (plain[, 2] - plain[, 1])
  expect_true(all(width > .85 & width < 1.2))
})

test_that("cluster bootstrap fits report cluster-robust profile intervals, weighted fits the bootstrap", {
  set.seed(13)
  a  <- stats::qnorm(.975)
  ng <- rep(2:3, each = 10)
  m  <- rep(sample(c(0, 2, 4), 20, TRUE, c(.5, .35, .15) * stats::pnorm(c(0, 2, 4) - a)), ng)
  z  <- m + stats::qnorm(stats::runif(length(m)) * stats::pnorm(m - a), lower.tail = FALSE)
  dat <- zcurve_data(sprintf("z = %.5f", z), id = rep(seq_along(ng), ng))
  fit_b <- suppressWarnings(zcurve_clustered(dat, method = "b", bootstrap = 20))
  s <- summary(fit_b)
  expect_equal(s$model$ci_type, "cluster-robust profile likelihood")
  expect_true(all(s$coefficients[, "l.CI"] <= s$coefficients[, "Estimate"] + 1e-4))
  expect_true(all(s$coefficients[, "u.CI"] >= s$coefficients[, "Estimate"] - 1e-4))
  fit_w <- suppressWarnings(zcurve_clustered(dat, method = "w", bootstrap = 20))
  expect_equal(summary(fit_w)$model$ci_type, "bootstrap")
})

test_that("a dominant article triggers a warning", {
  set.seed(14)
  z  <- simulate_z(50, c(0, 2, 4), c(.5, .35, .15))
  id <- c(rep(1, 20), 2:31)
  expect_warning(clustered_profile(z, id), "40%")
  expect_silent(clustered_profile(z, seq_along(z)))
  expect_warning(clustered_profile(z, c(rep(1, 5), 2:46)), "One article contributes 10%")
  expect_silent(clustered_profile(z, c(rep(1, 4), 2:47)))  # 8%
})

test_that("few articles with a low EDR upper limit trigger a warning", {
  set.seed(19)
  low <- simulate_z(150, 0, 1)
  expect_warning(ci <- clustered_profile(low, rep(1:15, each = 10)), "Few articles and a low EDR")
  expect_lt(ci["EDR", 2], .30)
  expect_silent(clustered_profile(low, rep(1:30, each = 5)))                           # more articles
  expect_silent(clustered_profile(simulate_z(150, 4, 1), rep(1:15, each = 10)))        # high EDR
})

test_that("the low-rank Bell-McCaffrey df matches the dense computation", {
  set.seed(15)
  for (G in c(3, 12, 40)) {
    U <- rnorm(G); A <- matrix(rnorm(G * 4), G); R_g <- matrix(rnorm(G * 4), G)
    BZ <- diag(U, G) - A %*% t(R_g)
    BZ <- sweep(BZ, 2, colMeans(BZ))
    K  <- tcrossprod(BZ)
    expect_equal(zcurve:::.bell_mccaffrey_df(U, A, R_g, dense = FALSE), sum(diag(K))^2 / sum(K^2), tolerance = 1e-10)
  }
  # a zero residual covariance has no df; the caller then falls back to the bootstrap
  expect_false(is.finite(zcurve:::.bell_mccaffrey_df(rep(0, 3), matrix(0, 3, 2), matrix(0, 3, 2))))
  expect_false(is.finite(zcurve:::.bell_mccaffrey_df(rep(0, 3), matrix(0, 3, 2), matrix(0, 3, 2), dense = FALSE)))
})

unclustered_profile <- function(z, mu = quarter, conf.level = .95){
  f <- zcurve:::.zcurve_EM_profile_RCpp(z, mu, stats::qnorm(.975), 6, rate_coef(mu),
                                        stats::qchisq(conf.level, 1), 1e-6, 1000L)
  rbind(ERR = c(f$lower[2], f$upper[2]), EDR = 1 / c(f$upper[1], f$lower[1]))
}

test_that("articles with identical results get the unclustered interval", {
  # identical article score totals give a zero sandwich, which would give zero-width intervals
  # reordering rows leaves roundoff in the totals and must not change the interval
  expect_unclustered <- function(z, id)
    expect_equal(unclass(suppressWarnings(clustered_profile(z, id)))[, 1:2], unclustered_profile(z), tolerance = 1e-6)
  expect_unclustered(rep(c(2.01, 4.5), 10), rep(1:10, each = 2))
  expect_unclustered(c(rep(c(2.01, 4.5), 5), rep(c(4.5, 2.01), 5)), rep(1:10, each = 2))  # permuted
  expect_unclustered(rep(2.01, 10), 1:10)              # single active component
  expect_unclustered(rep(2.01, 20), rep(1:5, 2:6))     # identical results, unequal article sizes
  set.seed(18)
  z <- seq(1.97, 2.1, length.out = 12)                 # single active component, varying results
  expect_unclustered(rep(z, 20), rep(1:20, each = 12))
  expect_unclustered(unlist(lapply(1:20, function(i) sample(z))), rep(1:20, each = 12))
})

test_that("a single article falls back to the cluster bootstrap", {
  expect_warning(expect_null(clustered_profile(c(2.5, 3, 4), c(1, 1, 1))), "100%")
})

test_that("cluster-robust intervals are never narrower than the unclustered ones", {
  # each article has one weak and one strong result, so the article totals hardly vary
  set.seed(3)
  z  <- rep(c(2.05, 4.5), 10) + rnorm(20, 0, .01)
  id <- rep(1:10, each = 2)
  for (level in c(.8, .95)) {
    ci <- suppressWarnings(clustered_profile(z, id, level))
    expect_true(all(attr(ci, "cluster")["S", ] < .01))
    expect_equal(unclass(ci)[, 1:2], unclustered_profile(z, conf.level = level), tolerance = 1e-6)
  }
  set.seed(21)
  for (i in 1:10) {
    z  <- simulate_z(40, c(0, 2, 4), c(.5, .35, .15))
    ci <- suppressWarnings(clustered_profile(z, rep(1:20, each = 2)))
    un <- unclustered_profile(z)
    expect_true(all(ci[, 1] <= un[, 1] + 1e-6 & ci[, 2] >= un[, 2] - 1e-6))
  }
})

test_that("clustered fits use the means set by the user", {
  set.seed(22)
  z   <- simulate_z(60, 3.5, 1)
  fit <- suppressWarnings(zcurve_clustered(zcurve_data(sprintf("z = %.8f", z), id = rep(1:20, each = 3)),
                                           method = "b", bootstrap = 20, control = list(mu = 3:6)))
  expect_equal(summary(fit)$model$ci_type, "cluster-robust profile likelihood")
  expect_gte(fit$profile_CI["ERR", 1], min(rate_coef(3:6)[, "ERR"]) - 1e-9)
})

test_that("results without an article ID count as separate articles", {
  set.seed(16)
  z   <- c(simulate_z(45, c(0, 2, 4), c(.5, .35, .15)), rep(7, 15))
  txt <- c(sprintf("z = %.8f", z), "p < .01")
  id  <- c(rep(sprintf("%02d", 1:15), each = 3), rep(NA, 16))
  own <- c(rep(sprintf("%02d", 1:15), each = 3), 16:31)
  fit <- function(rows, id, method){
    set.seed(1)
    zcurve_clustered(zcurve_data(txt[rows], id = id[rows]), method = method, bootstrap = 30)
  }
  for (rows in list(1:60, 1:61)) for (method in c("b", "w")) {  # exact only, and with a censored result
    w <- capture_warnings(blank <- fit(rows, id, method))
    expect_match(w, sprintf("%d results have no article ID", length(rows) - 45), all = FALSE)
    filled <- suppressWarnings(fit(rows, own, method))
    expect_equal(blank[c("coefficients", "coefficients_boot", "profile_CI")],
                 filled[c("coefficients", "coefficients_boot", "profile_CI")])
    expect_gt(max(blank$boot$prop_high), 0)  # the bootstrap used to drop these rows
  }
})

test_that("clustered fits from older versions ask for a refit", {
  # before 2.5.0, method "b" weighted articles equally
  set.seed(16)
  z   <- simulate_z(60, c(0, 2, 4), c(.5, .35, .15))
  dat <- zcurve_data(sprintf("z = %.8f", z), id = rep(1:20, each = 3))
  old <- suppressWarnings(zcurve_clustered(dat, method = "b", bootstrap = 20))
  expect_equal(old$profile_CI, zcurve:::.zcurve_EM_profile(old))
  old$version <- old$profile_CI <- NULL
  expect_error(summary(old), "Refit it")
  expect_equal(summary(old, ci = "bootstrap")$model$ci_type, "bootstrap")
  old_w <- suppressWarnings(zcurve_clustered(dat, method = "w", bootstrap = 20))
  old_w$version <- NULL
  expect_equal(summary(old_w)$model$ci_type, "bootstrap")  # never had profile intervals
})
