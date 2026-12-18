fit_fast <- function(z, mu, sigma, theta, iter = 1000L, crit = 1e-6)
  zcurve:::.zcurve_EM_fit_fast_RCpp(z, mu, sigma, theta, stats::qnorm(.975), 6, .05, iter, crit)

test_that("EM fits reach the same optimum from different starts", {
  set.seed(3)
  mu <- sample(c(0, 2, 4), 1000, TRUE, c(.5, .35, .15) * stats::pnorm(c(0, 2, 4) - 1.96))
  z  <- mu + stats::qnorm(stats::runif(1000) * stats::pnorm(mu - 1.96), lower.tail = FALSE)
  equal  <- fit_fast(z, 0:6, rep(1, 7), rep(1 / 7, 7))
  skewed <- fit_fast(z, 0:6, rep(1, 7), c(.94, rep(.01, 6)))
  # Plain EM needed thousands of iterations here and stopped while EDR could still move.
  expect_lt(max(equal$iter, skewed$iter), 50)
  expect_equal(equal$Q, skewed$Q, tolerance = 1e-8)
  expect_equal(equal$weights, skewed$weights, tolerance = 1e-4)
})

test_that("the observed tail share stays fixed when a fit stops early", {
  set.seed(200)
  fit <- suppressWarnings(zcurve(c(rep(2.1, 40), rep(2.4, 40), 20), bootstrap = FALSE,
                                 control = list(fit_reps = 1, max_iter_start = 1, max_iter = 1)))
  expect_equal(fit$fit$prop_high, 1 / 81)
})

test_that("Newton steps work when squared mixture densities underflow", {
  fit <- fit_fast(c(2.1, 5.9), c(3.99995, 4.00005), c(.06, .06), c(.1, .9))
  expect_equal(fit$weights, c(.5, .5), tolerance = 1e-4)
})

test_that("bootstrap refits revive a component fitted at exactly zero", {
  skip_on_cran()
  # Small sample from van Zwet's mixture (means 0:3, shares .5/.2/.2/.1). EM alone cannot
  # move a weight that starts at zero, so refits from such a fit used to collapse its
  # interval to [0, 0].
  m <- 0:3
  w <- c(.5, .2, .2, .1)
  a <- stats::qnorm(.975)
  p <- c(w * stats::pnorm(m - a), w * stats::pnorm(-m - a))
  set.seed(18)
  k  <- stats::rbinom(1, 100, sum(p))
  mu <- sample(c(m, -m), k, TRUE, p)
  z  <- mu + stats::qnorm(stats::runif(k) * stats::pnorm(mu - a), lower.tail = FALSE)
  set.seed(1)
  fit <- suppressWarnings(zcurve(z, bootstrap = FALSE))
  fit$fit$weights[1] <- 0
  fit$fit$weights    <- fit$fit$weights / sum(fit$fit$weights)
  boot <- zcurve:::.zcurve_EM_boot(z, NULL, NULL, fit$control, fit$fit, 200)
  expect_gt(stats::quantile(boot$weights[, 1], .975), .05)
})

test_that("tiny but representable densities give a finite fit", {
  fit <- fit_fast(rep(2.1, 10), 4, .0502, 1, iter = 100L)
  expect_true(is.finite(fit$Q))
  expect_equal(fit$weights, 1)
})

test_that("a weight starting near zero moves to the optimum quickly", {
  fit <- fit_fast(c(rep(2.5, 50), rep(5, 50)), c(2.5, 5), c(.08, .08), c(1, 1e-80), iter = 100L)
  expect_equal(fit$weights, c(.5, .5), tolerance = 1e-4)
  expect_lt(fit$iter, 20)
})

test_that("negative iteration limits are rejected", {
  expect_error(fit_fast(c(2.5, 3), 0:6, rep(1, 7), rep(1 / 7, 7), iter = -2L, crit = 0), "non-negative")
})

test_that("an EM step with a tiny weight does not overflow", {
  fit <- fit_fast(c(rep(4, 30), rep(5.9, 30)), c(4, 5.9), c(.05, .05), c(1, 1e-307), iter = 100L)
  expect_equal(fit$weights, c(.5, .5), tolerance = 1e-4)
})

test_that("a zero weight is revived when the Newton system overflows", {
  fit <- fit_fast(c(rep(4, 30), rep(5.9, 30)), c(4, 5.9), c(.06, .06), c(1, 0), iter = 100L)
  expect_equal(fit$weights, c(.5, .5), tolerance = 1e-4)
})

test_that("score roundoff does not block convergence on large samples", {
  fit <- fit_fast(c(rep(3, 270000), rep(7, 30000)), 3, 1, 1, iter = 100L)
  expect_lt(fit$iter, 100)
})

test_that("a start with zero likelihood is retried from equal weights", {
  fit <- fit_fast(c(rep(4, 30), rep(5.9, 30)), c(4, 5.9), c(.04, .04), c(1, 0), iter = 100L)
  expect_equal(fit$weights, c(.5, .5), tolerance = 1e-4)
})

test_that("a fit stops when the remaining gain is below roundoff", {
  z   <- c(rep(2.05, 5000), rep(2.9600661397744967, 5000), rep(7, 10000))
  fit <- fit_fast(z, c(0, 1), c(1, 1), c(0, 1), iter = 1000L)
  expect_lt(fit$iter, 10)
})

test_that("a tiny weight blocking the Newton step does not stop the fit early", {
  set.seed(3)
  fit <- suppressWarnings(zcurve(rep(3, 40), bootstrap = FALSE,
                                 control = list(mu = c(0, 6, 3), sigma = rep(1, 3),
                                                theta_alpha = c(1, .01, .01), fit_reps = 1)))
  expect_equal(fit$fit$Q, -30.23, tolerance = 1e-3)
})

test_that("a rounded EM step does not stop a sparse start early", {
  set.seed(23900)
  fit <- suppressWarnings(zcurve(c(rep(3, 20), rep(3.6, 20)), bootstrap = FALSE,
                                 control = list(theta_alpha = rep(.02, 7), fit_reps = 1,
                                                criterion = 0, max_iter = 300)))
  expect_equal(fit$fit$Q, -33.83, tolerance = 1e-3)
})

test_that("a stall caused by a tiny positive weight is retried on the boundary", {
  fit <- fit_fast(c(rep(2.5, 2000), rep(4.5, 2000)), c(0, 6, 3.5, 0), c(1, 1, .649951192007323, .2),
                  c(.419396864042, .280603135958, .3, 1e-45))
  expect_equal(fit$weights[3:4], c(0, 0), tolerance = 1e-6)
})

test_that("a start with NaN weights is retried from equal weights", {
  fit <- fit_fast(c(2.5, 3, 4), 0:6, rep(1, 7), rep(NaN, 7), iter = 100L)
  expect_true(is.finite(fit$Q))
  expect_equal(sum(fit$weights), 1)
})

test_that("a pruning retry never returns a worse fit than its start", {
  # The third component explains part of one report with a weight near 1e-11, small
  # enough to be pruned. Short fits used to return the pruned, less likely weights.
  # Whether the fit stalls here depends on roundoff, so other platforms may not prune.
  mu <- c(2.7, 2.9, 5.9)
  p  <- 0.514076521312413  # optimum of the first weight without the third component
  for (delta in c(-2.9e-8, 2.9e-8)) {
    theta <- c(p + delta, 1 - p - delta, 2.5e-11)
    fit_Q <- function(iter) zcurve:::.zcurve_EMc_fit_fast_RCpp(
      c(rep(mu[1:2], each = 200), rep(7, 400)), 6 - 1e-9, 6.1, mu, rep(.25, 3), theta / sum(theta),
      stats::qnorm(.975), 6, .05, iter, 1e-6)$Q
    expect_true(all(vapply(1:6, fit_Q, numeric(1)) >= fit_Q(0) - 1e-10))
  }
})
