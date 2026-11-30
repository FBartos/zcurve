context("data preparation")

test_that("decimal places are read from the reported value", {
  expect_equal(zcurve:::.n_decimals(c("0.03", "2", "2.10", ".05", "1.5e-5", "1e-12", "1e3")),
               c(2, 0, 2, 2, 6, 12, 0))
})

test_that("rounded censored test statistics use their own lower bound", {

  # With an explicitly rounded bound, zero decimals gives F > 9.5.
  alone <- zcurve_data("F(2,23) > 10", rounded = 0)
  after <- zcurve_data(c("z = 2.1", "F(2,23) > 10"), rounded = c(1, 0))

  expect_equal(alone$censored$p.ub, stats::pf(9.5, 2, 23, lower.tail = FALSE))
  expect_equal(alone$censored$p.rep, stats::pf(10, 2, 23, lower.tail = FALSE))
  expect_equal(after$censored$p.ub[2], alone$censored$p.ub)

  expect_equal(zcurve_data("F(2,23) > 10")$censored$p.ub, stats::pf(10, 2, 23, lower.tail = FALSE))
  expect_equal(zcurve_data("t(30) > 3", rounded = 0)$censored$p.ub, stats::pt(2.5, 30, lower.tail = FALSE) * 2)
  expect_equal(zcurve_data("z > 4", rounded = 0)$censored$p.ub, stats::pnorm(3.5, lower.tail = FALSE) * 2)
})

test_that("inequalities use their reported direction and rounding is opt-in by row", {
  input <- c("p > .05", "<.01", ">.001", "p = .02")
  default <- zcurve_data(input)$censored
  expect_equal(default$p.lb, c(.05, 0, .001, .015))
  expect_equal(default$p.ub, c(1, .01, 1, .025))
  expect_equal(default$p.rep, c(.05, .01, .001, .02))
  expect_equal(zcurve_data(input, rounded = FALSE)$precise$p, .02)

  by_row <- zcurve_data(input, rounded = c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(by_row$censored$p.lb, c(.045, 0, .001))
  expect_equal(by_row$censored$p.ub, c(1, .015, 1))
  expect_equal(by_row$precise$p, .02)
  manual <- zcurve_data(input, rounded = c(3, 4, 2, 3))$censored
  expect_equal(manual$p.lb, c(.0495, 0, 0, .0195))
  expect_equal(manual$p.ub, c(1, .01005, 1, .0205))
  expect_equal(zcurve_data("p < .05", rounded = 2, p_graded = TRUE)$censored$p.lb, .01)
  expect_equal(zcurve_data("p < .05", rounded = 2, p_graded = TRUE)$censored$p.ub, .05)
  for(invalid in list(2, c(1, 2), c(TRUE, NA, TRUE, TRUE), rep(-1, 4), rep(.5, 4)))
    expect_error(zcurve_data(input, rounded = invalid), "rounded")
})

test_that("p > reports count as observed without establishing significance", {
  set.seed(1)
  z <- abs(rnorm(200, 3))
  dat <- zcurve_data(c(sprintf("z = %.4f", z), rep("p > .05", 100), "p > .001"))
  # Old saved objects retain the original input and cutoff even though they
  # stored an interval on the wrong side of it.
  old <- dat
  old$censored$p.lb <- 0
  old$censored$p.ub <- old$censored$p.rep
  for(data in list(dat, old)){
    ctrl <- list(fit_reps = 2L)
    fits <- suppressWarnings(list(zcurve(data = data, bootstrap = FALSE, control = ctrl),
                                  zcurve_clustered(data, "w", bootstrap = FALSE, control = ctrl),
                                  zcurve_clustered(data, "b", bootstrap = 2, control = ctrl)))
    for(fit in fits){
      expect_equal(fit$N_obs, 301)
      expect_equal(fit$N_sig, sum(z > qnorm(.975)))
      expect_equal(fit$N_used, fit$N_sig)
    }
  }
})

test_that("unsupported or undecodable inputs stop instead of being misread or dropped", {
  # Lower bounds on the magnitude, including negative t and z, remain supported.
  bounds <- zcurve_data(c("z > 3", "z < -3", "t(20) < -2.5", "chi2(1) > 9"))$censored
  expect_equal(bounds$p.lb, rep(0, 4))
  expect_equal(bounds$p.ub, c(2 * pnorm(-3), 2 * pnorm(-3), 2 * pt(-2.5, 20),
                              pchisq(9, 1, lower.tail = FALSE)))
  for(input in c("z < 3", "z > -3", "t(20) < 2.5", "F(1,20) < 0", "chi2(1) < -9",
                 "F(1,20) > -4", "F(1,20) = -4"))
    expect_error(zcurve_data(c("z = 2.1", input)), "row.s. 2")
  for(input in c("t(-5) = 2", "t(0) = 2", "F(2,-1) = 3", "chi2(0) = 3", "t = 2.1", "z = ", "z = nan"))
    expect_error(zcurve_data(input), "could not be decoded")
  expect_error(zcurve_data(c("z = 2", NA)), "Unknown test statistic")
})

test_that("F and chi-square upper bounds are lower bounds on p and never significant", {
  input <- c("F(1,20) < 10", "chi2(1) < 9")
  p_at <- function(x) c(pf(x[1], 1, 20, lower.tail = FALSE), pchisq(x[2], 1, lower.tail = FALSE))
  literal <- zcurve_data(input)$censored
  expect_equal(literal$p.lb, p_at(c(10, 9)))
  expect_equal(literal$p.ub, c(1, 1))
  expect_equal(literal$p.rep, p_at(c(10, 9)))
  # Explicit rounding uses the largest statistic the cutoff could stand for.
  expect_equal(zcurve_data(input, rounded = c(TRUE, TRUE))$censored$p.lb, p_at(c(10.5, 9.5)))
  manual <- zcurve_data(input, rounded = c(1, 2))$censored
  expect_equal(manual$p.lb, p_at(c(10.05, 9.005)))
  expect_equal(manual$p.rep, p_at(c(10, 9)))

  # p.rep is below alpha, but p > .0049 does not establish significance.
  set.seed(1)
  z <- abs(rnorm(30, 3))
  dat <- zcurve_data(c(sprintf("z = %.4f", z), rep(input, 3), "p > .05", "F(1,20) < 2"))
  ctrl <- list(fit_reps = 2L)
  fits <- suppressWarnings(list(zcurve(data = dat, bootstrap = FALSE, control = ctrl),
                                zcurve_clustered(dat, "w", bootstrap = FALSE, control = ctrl)))
  for(fit in fits){
    expect_equal(fit$N_obs, 38)
    expect_equal(fit$N_sig, sum(z > qnorm(.975)))
    expect_equal(fit$N_used, fit$N_sig)
  }
  # Only bounds straddling the lower fitting bound are reported as excluded.
  warnings <- capture_warnings(zcurve(data = dat, bootstrap = FALSE, control = ctrl))
  expect_true(any(grepl("^6 censored results excluded because their interval straddles", warnings)))
})

test_that("saved objects restore F and chi-square upper bounds and reject other misread bounds", {
  # zcurve <= 2.5.0 stored "F < x" as [0, p(x - h)], with h = .5 when the
  # default de-rounding widened a cutoff without decimals.
  new <- zcurve_data(c("F(1,20) < 10", "chi2(1) < 9.25"), rounded = c(TRUE, FALSE))
  old <- new
  old$censored$p.lb <- 0
  old$censored$p.ub <- c(pf(9.5, 1, 20, lower.tail = FALSE), pchisq(9.25, 1, lower.tail = FALSE))
  expect_equal(zcurve:::.censored_z_bounds(old$censored), zcurve:::.censored_z_bounds(new$censored))
  bounds <- zcurve:::.censored_z_bounds(old$censored)
  expect_equal(bounds$ub, qnorm(c(pf(10.5, 1, 20, lower.tail = FALSE),
                                  pchisq(9.25, 1, lower.tail = FALSE)) / 2, lower.tail = FALSE))
  expect_equal(bounds$reported, c(0, 0))

  exact <- zcurve_data("chi2(1) < 50")$censored
  old_exact <- exact
  old_exact$p.lb <- 0
  old_exact$p.ub <- old_exact$p.rep
  expect_equal(zcurve:::.censored_z_bounds(old_exact), zcurve:::.censored_z_bounds(exact))
  old_p <- zcurve_data("p > .05")$censored
  old_p$p.lb <- 0
  old_p$p.ub <- .055
  expect_equal(zcurve:::.censored_z_bounds(old_p)$ub, qnorm(.045 / 2, lower.tail = FALSE))

  misread <- zcurve_data(c("F(1,20) < 10", "z < -3", "z < -3", "F(1,20) = 4.0"))
  misread$censored$input[c(2, 3)] <- c("z<3", "t(20)>-2.5")
  misread$censored$input[4] <- "f(1,20)=-4.0"
  expect_error(zcurve:::.censored_z_bounds(misread$censored), "censored row.s. 2, 3, 4")
})

test_that("labelled p-values and other white space keep the inequality direction", {
  input <- c("p-value < .05", "pval > .05", "p\t< .01", "\tp >\t.001")
  dat <- zcurve_data(input)$censored
  expect_equal(dat$p.lb, c(0, .05, 0, .001))
  expect_equal(dat$p.ub, c(.05, 1, .01, 1))
  expect_equal(zcurve_data(input, rounded = rep(TRUE, 4))$censored$p.lb, c(0, .045, 0, .0005))
  expect_equal(zcurve_data("p-value < .05", p_graded = TRUE)$censored$p.lb, .01)
  # A labelled p > .05 counts as observed but never as significant.
  set.seed(1)
  z <- abs(rnorm(30, 3))
  dat <- zcurve_data(c(sprintf("z = %.4f", z), rep("p-value > .05", 5)))
  fit <- suppressWarnings(zcurve(data = dat, bootstrap = FALSE, control = list(fit_reps = 2L)))
  expect_equal(fit$N_obs, 35)
  expect_equal(fit$N_sig, sum(z > qnorm(.975)))
})

test_that("values in scientific notation are not treated as heavily rounded", {

  precise <- zcurve_data("p = 1e-5")
  expect_equal(nrow(precise$precise), 1)
  expect_equal(precise$precise$p, 1e-5)

  censored <- zcurve_data("p < 1e-12")
  expect_equal(censored$censored$p.ub, 1e-12)
})

test_that("bootstrap samples are never split over more cores than samples", {

  old_cores <- zcurve.get_option("max_cores")
  on.exit(zcurve.options(max_cores = old_cores))
  zcurve.options(max_cores = 4)

  expect_equal(zcurve:::.bootstrap_core_load(2),  c(1, 1))
  expect_equal(zcurve:::.bootstrap_core_load(10), c(3, 3, 2, 2))
  expect_equal(sum(zcurve:::.bootstrap_core_load(1001)), 1001)
})

test_that("significant results are counted at sig_level, not at the fitting range", {

  set.seed(1)
  z   <- abs(rnorm(500, 2.5))
  fit <- suppressWarnings(zcurve(z, bootstrap = FALSE, control = list(a = 2.5)))

  expect_equal(fit$N_sig, sum(z >= stats::qnorm(.975)))
})

test_that("zcurve_clustered keeps censored results above the fitting range", {

  skip_on_cran()

  set.seed(1)
  z   <- abs(rnorm(200, 2.5))
  dat <- zcurve_data(c(sprintf("z = %.3f", z), rep("z > 7.00", 50)), id = 1:250)

  fit_z <- suppressWarnings(zcurve(data = dat, bootstrap = FALSE))
  fit_c <- suppressWarnings(zcurve_clustered(dat, method = "w", bootstrap = FALSE))

  expect_equal(length(fit_c$data), 250)
  expect_equal(length(fit_c$data_id), 250)
  expect_equal(fit_c$fit$prop_high, fit_z$fit$prop_high)
})
