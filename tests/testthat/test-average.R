context("population average estimator")

small <- list(estimator = "average", bank_size = 20000)
average <- function(z, ..., control = small) suppressWarnings(zcurve(z, bootstrap = FALSE, control = control, ...))
set.seed(1)
z_mixed <- abs(rnorm(4000, sample(c(0, 1.5, 3, 5), 4000, TRUE)))
z_mixed <- z_mixed[z_mixed > qnorm(.975)][1:400]

test_that("the average recovers known rates and stays inside its interval", {
  mu  <- c(0, 1.5, 3, 5)
  p2  <- z_to_power(mu)
  p1  <- z_to_power(mu, two.sided = FALSE)
  fit <- average(z_mixed)
  expect_lt(abs(fit$coefficients[["EDR"]] - mean(p2)), .12)
  expect_lt(abs(fit$coefficients[["ERR"]] - sum(p1^2 + (p2 - p1)^2) / sum(p2)), .06)
  expect_gte(fit$average[["ess"]], 1000)
  tab <- summary(fit)$coefficients
  expect_true(all(tab[, "l.CI"] <= tab[, "Estimate"] & tab[, "Estimate"] <= tab[, "u.CI"]))
  expect_output(print(summary(fit)), "population average")
})

test_that("bin probabilities and rates match direct calculation", {
  # one population per bank row: recompute its EDR from the same uniform coordinates
  n <- 200L; set.seed(2)
  U <- matrix(runif(n * 11), n)
  K <- rep(3L, n); z0 <- rep(FALSE, n)
  bank <- zcurve:::.average_bank_RCpp(K, z0, U, zcurve:::.average_edges)
  share <- qgamma(U[, 4:6], 1.5)
  share <- share / rowSums(share) * (1 - U[, 7])
  edr <- rowSums(share * matrix(z_to_power(6 * U[, 1:3]), n)) + .05 * U[, 7]
  expect_equal(zcurve:::.average_bank_edr_RCpp(bank), edr, tolerance = 1e-5)
})

test_that("results do not depend on the user's random state, nor change it", {
  a <- average(z_mixed)$average
  set.seed(5)
  x <- runif(1)
  state <- .Random.seed
  rm(list = ls(zcurve:::.average_cache, all.names = TRUE), envir = zcurve:::.average_cache)
  b <- zcurve:::.zcurve_average(z_mixed, average(z_mixed)$control)
  expect_identical(a, b)
  assign(".Random.seed", state, envir = globalenv())
  zcurve:::.zcurve_average(z_mixed, average(z_mixed)$control)
  old <- RNGkind("L'Ecuyer-CMRG", "Box-Muller")
  set.seed(5)
  control <- zcurve:::.zcurve_average.control(zcurve:::.zcurve_EM.control(small))
  state <- .Random.seed
  expect_identical(zcurve:::.zcurve_average(z_mixed, control), a)
  expect_identical(.Random.seed, state)
  do.call(RNGkind, as.list(old))
  expect_false(identical(average(z_mixed, control = c(small, bank_seed = 7))$average, a))
})

test_that("results above 6 have power 1 and exact cutoff values are kept", {
  # with share h above 6: EDR = 1 / ((1 - h) / EDR_in + h), so a larger share raises both rates
  a <- average(z_mixed[z_mixed <= 6])
  b <- average(c(z_mixed[z_mixed <= 6], rep(7, 100)))
  expect_true(all(b$coefficients[1:2] > a$coefficients[1:2]))
  expect_identical(average(c(z_mixed, rep(7, 5)))$average, average(c(z_mixed, rep(Inf, 5)))$average)
  expect_identical(average(c(z_mixed, 6))$average, average(c(z_mixed, 5.95))$average)
  expect_identical(average(c(z_mixed, .5))$average, average(z_mixed)$average)
})

test_that("scores on bin edges give the same estimates as z-scores and as p-values", {
  z <- round(z_mixed[z_mixed < 6], 1)
  z <- z[z > 1.96]
  p <- 2 * pnorm(z, lower.tail = FALSE)
  expect_false(all(qnorm(p / 2, lower.tail = FALSE) == z))
  fit_p <- suppressWarnings(zcurve(p = p, bootstrap = FALSE, control = small))
  expect_identical(fit_p$average, average(z)$average)
})

test_that("a score on a bin edge counts half in each neighbouring bin", {
  expect_identical(average(c(z_mixed, 3, 3))$average, average(c(z_mixed, 2.95, 3.05))$average)
})

test_that("a capped fit with few effective populations warns", {
  ctrl <- zcurve:::.zcurve_average.control(zcurve:::.zcurve_EM.control(c(small, max_draws = 0)))
  expect_warning(zcurve:::.zcurve_average(rep(z_mixed, 20), ctrl), "Increase 'max_draws'")
})

test_that("a small draw budget goes to the populations that need it", {
  ess <- function(n) average(rep(z_mixed, 3), control = c(small, max_draws = n, ess = 1e6))$average[c("ess", "draws")]
  none <- ess(0); few <- ess(3000)
  expect_equal(few[["draws"]], 3000)
  expect_gt(few[["ess"]], none[["ess"]])
})

test_that("the default is unchanged and unsupported requests are rejected", {
  expect_null(suppressWarnings(zcurve(z_mixed, bootstrap = FALSE))$average)
  expect_error(average(z_mixed, control = list(estimator = "mean")), "'estimator' must be")
  expect_error(average(z_mixed, control = c(small, b = 5)), "requires the default")
  expect_error(average(z_mixed, control = c(small, sig_level = .01)), "requires the default")
  expect_error(average(z_mixed, control = c(small, type = 3)), "requires the default")
  expect_error(average(z_mixed, method = "density"), "requires method = \"EM\"")
  expect_error(average(z_mixed, control = list(estimator = "average", bank_size = 10)), "'bank_size'")
  expect_error(average(z_mixed, control = c(small, max_draws = NA)), "'max_draws'")
  expect_error(average(z_mixed, control = c(small, ess = 0)), "'ess'")
  expect_error(average(z_mixed, z.lb = 2.5, z.ub = 3), "exact results")
  data <- zcurve_data(paste0("z = ", round(z_mixed, 2)), id = rep(1:100, 4))
  expect_error(suppressWarnings(zcurve_clustered(data, bootstrap = 10, control = small)), "not available for clustered")
  # the estimator survives model = "EM", which resets the EM settings
  expect_false(is.null(average(z_mixed, control = c(small, model = "EM"))$average))
})

test_that("bootstrap draws of the EM model are not reported as intervals for the average", {
  fit <- suppressWarnings(zcurve(z_mixed, bootstrap = 5, control = small))
  expect_null(fit$coefficients_boot)
  expect_warning(s <- summary(fit, ci = "bootstrap"), "No intervals")
  expect_identical(colnames(s$coefficients), "Estimate")
  expect_true("l.CI" %in% colnames(summary(fit)$coefficients))
})

test_that("warnings about intervals describe the average, not the EM fit", {
  fit <- average(z_mixed)
  expect_silent({ODR(fit); significant_n(fit); included_n(fit)})
  # no profile with more than 60 component means: only the message for the average is given
  many <- suppressWarnings(zcurve(z_mixed, bootstrap = 5, control = c(small, list(mu = seq(0, 6, length.out = 61)))))
  expect_identical(capture_warnings(s <- summary(many, ci = "profile")) , capture_warnings(summary(many, ci = "bootstrap")))
  expect_identical(colnames(s$coefficients), "Estimate")
  # an estimate outside the profile interval extends it
  fit$coefficients[["EDR"]] <- .999
  expect_warning(s <- summary(fit), "EDR estimate is outside .* instead of the population average")
  expect_equal(s$coefficients["EDR", "u.CI"], .999)
})

test_that("censored results without information about the fit only add to the counts", {
  fit <- average(z_mixed, z.lb = rep(qnorm(.975), 5), z.ub = rep(Inf, 5))
  expect_identical(fit$average, average(z_mixed)$average)
  expect_equal(fit$N_sig, length(z_mixed) + 5)
})
