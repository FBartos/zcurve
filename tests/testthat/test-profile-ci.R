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
