test_that("bootstrap refits can revive a component fitted at the boundary", {
  skip_on_cran()
  # Small sample from van Zwet's mixture (means 0:3, shares .5/.2/.2/.1) whose fit puts the
  # first weight at the boundary. Starting refits at the fitted weights kept it there.
  m <- 0:3
  w <- c(.5, .2, .2, .1)
  a <- stats::qnorm(.975)
  p <- c(w * stats::pnorm(m - a), w * stats::pnorm(-m - a))
  set.seed(18)
  k  <- stats::rbinom(1, 100, sum(p))
  mu <- sample(c(m, -m), k, TRUE, p)
  z  <- mu + stats::qnorm(stats::runif(k) * stats::pnorm(mu - a), lower.tail = FALSE)

  upper <- function(mix) {
    set.seed(1)
    fit <- suppressWarnings(zcurve(z, bootstrap = 200, control = list(boot_start_mix = mix)))
    unname(stats::quantile(fit$boot$weights[, 1], .975))
  }
  expect_lt(upper(0), 1e-4)
  expect_gt(upper(.1), .05)
})

test_that("bootstrap starting weights stay on the simplex and reject invalid mixes", {
  weights <- c(0, 0, .5, .5, 0, 0, 0)
  start   <- zcurve:::.boot_start(weights, list(boot_start_mix = .1))
  expect_equal(sum(start), 1)
  expect_true(all(start > 0))
  expect_equal(zcurve:::.boot_start(weights, list(boot_start_mix = 0)), weights)
  for (invalid in list(-.1, 1.1, NA, c(.1, .2), "a", NULL))
    expect_error(zcurve:::.boot_start(weights, list(boot_start_mix = invalid)), "boot_start_mix")
  expect_equal(zcurve:::.zcurve_EM.control(NULL)$boot_start_mix, .1)
  expect_equal(zcurve:::.zcurve_EM.control(list(model = "EM"))$boot_start_mix, .1)
  expect_equal(zcurve:::.zcurve_EM.control(list(boot_start_mix = 0))$boot_start_mix, 0)
})
