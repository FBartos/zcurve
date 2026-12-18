test_that("p_graded follows each reporting convention even within one article", {
  input <- c("p < .05", "p < .05", "<.01", "p < .001", "p = .02")
  dat <- zcurve_data(input, id = rep(4, 5), p_graded = c(FALSE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(dat$censored$p.lb, c(0, .01, .001, 0, .015))
  expect_equal(dat$censored$p.ub, c(.05, .05, .01, .001, .025))
  expect_equal(dat$censored$p.rep, c(.05, .05, .01, .001, .02))
  expect_equal(zcurve_data(c("<.05", "<.001"), p_graded = TRUE)$censored$p.lb, c(.01, 0))
  expect_equal(zcurve_data(c("<.05", "<.05"), p_graded = c(FALSE, TRUE))$censored$p.lb, c(0, .01))
  for (input in c("p < .02", "p > .01", "p = .05", "z > 3", "*", "**"))
    expect_error(zcurve_data(input, p_graded = TRUE), "row.s. 1")
  for (invalid in list(NA, 1, logical(0), c(TRUE, FALSE)))
    expect_error(zcurve_data("p < .05", p_graded = invalid), "p_graded")
})

test_that("graded thresholds match their numeric values across printed formats", {
  input <- c("p < .05", "p < 0.05", "P<0.0500", "<5e-2", "p < 0.010", "p < 1E-3")
  rows <- zcurve_data(input, NULL, TRUE, TRUE)$censored
  expect_equal(rows$p.lb, c(rep(.01, 4), .001, 0))
  expect_equal(rows$p.ub, c(rep(.05, 4), .01, .001))
  expect_error(zcurve_data(c("p < 0.05", "p < 0.0501"), p_graded = TRUE), "row.s. 2")
})

test_that("density fits ignore full-range reports and reject informative censoring", {
  z <- seq(2, 5, length.out = 300)
  exact <- zcurve(z, method = "density", bootstrap = FALSE)
  extra <- zcurve(z, p.lb = c(0, .05), p.ub = c(.05, 1),
                  method = "density", bootstrap = FALSE)
  expect_equal(extra$coefficients, exact$coefficients)
  expect_equal(extra$N_obs, 302)
  expect_equal(extra$N_sig, 301)
  expect_error(zcurve(z, p.lb = 0, p.ub = .01, method = "density", bootstrap = FALSE),
               "Censoring is not available")
})

test_that("full-range reports affect counts but not the ordinary fit or bootstrap", {
  ctrl <- list(fit_reps = 2L)
  z <- c(seq(2, 5.9, length.out = 30), 6, 8)
  set.seed(15)
  exact <- suppressWarnings(zcurve(z, control = ctrl, bootstrap = 3))
  set.seed(15)
  aug <- suppressWarnings(zcurve(z, p.lb = rep(0, 20), p.ub = rep(.05, 20),
                                 control = ctrl, bootstrap = 3))
  expect_equal(aug$fit, exact$fit)
  expect_equal(aug$boot, exact$boot)
  expect_equal(aug$N_sig, 52)
  expect_equal(aug$N_obs, 52)
  expect_equal(aug$fit$prop_high, 1 / 32)
  expect_equal(summary(aug)$model$N_used, 32)
  expect_error(zcurve(p.lb = rep(0, 20), p.ub = rep(.05, 20)), "20 supplied, 20 significant")
  boundary <- suppressWarnings(zcurve(z, z.lb = 6, z.ub = Inf, bootstrap = FALSE, control = ctrl))
  expect_equal(boundary$fit$prop_high, 2 / 33)
  expect_true(all(is.finite(boundary$data)))
  expect_equal(summary(boundary)$model$N_used, 33)
  rounded_trip <- zcurve_data(sprintf("z = %.2f", z))
  via_p <- suppressWarnings(zcurve(data = rounded_trip, bootstrap = FALSE, control = ctrl))
  expect_equal(via_p$fit$prop_high, exact$fit$prop_high)
  equivalent <- suppressWarnings(zcurve(z, z.lb = qnorm(.975), z.ub = Inf,
                                        bootstrap = FALSE, control = ctrl))
  expect_equal(equivalent$N_sig, 33)
  expect_equal(equivalent$N_used, 32)
  expect_equal(nrow(equivalent$data_censoring), 0)
  expect_error(zcurve(z, z.lb = 4, z.ub = 3, bootstrap = FALSE), "lower < upper")
  expect_error(zcurve(z, z.lb = 3, z.ub = Inf, bootstrap = FALSE, control = list(type = 2)),
               "fixed component means")
  dat <- zcurve_data(sprintf("z = %.2f", z))
  expect_error(suppressWarnings(zcurve_clustered(dat, method = "w", bootstrap = FALSE,
                                                control = list(type = 2))), "fixed component means")
})

test_that("joint tail likelihood agrees with direct maximization for weighted reports", {
  a <- 2
  b <- 6
  mu <- 3
  # Include a full interval, an informative bounded bin, a right-censored
  # interval and symmetric rounding. Each original row has its own weight.
  x <- c(2.4, 3.2, 5.2, 7)
  xw <- c(.25, .75, .5, 1)
  lb <- c(a, a, 3.3, 5.95)
  ub <- c(Inf, 3, Inf, 6.05)
  w <- c(7, 2, 4, 2)
  interval <- function(l, u) exp(.zdist_cens_lpdf(l, u, mu, 1, a, b))
  low_loglik <- sum(xw[1:3] * .zdist_lpdf(x[1:3], mu, 1, a, b)) +
    w[2] * log(interval(a, 3)) + w[4]/2 * log(interval(5.95, b))
  objective <- function(h) low_loglik +
    (sum(xw[1:3]) + w[2] + w[4]/2) * log1p(-h) +
    (xw[4] + w[4]/2) * log(h) + w[3] * log((1-h) * interval(3.3, b) + h)
  opt <- optimize(objective, c(0, 1), maximum = TRUE, tol = 1e-12)
  fit <- .zcurve_EMc_fit_fast_w_RCpp(x, xw, lb, ub, w, mu, 1, 1, a, b, .05, 1000, 1e-13)
  expect_equal(fit$prop_high, opt$maximum, tolerance = 1e-6)
  expect_equal(fit$Q, opt$objective, tolerance = 1e-10)
  # An open report can support a tail even with no observed high point.
  fit <- .zcurve_EMc_fit_fast_RCpp(2.5, rep(5.9, 8), rep(Inf, 8),
                                   mu, 1, 1, a, b, .05, 1000, 1e-12)
  expect_gt(fit$prop_high, .8)
  # 80% of [5.98, 6.08] is above b, so the high mass is .8 / 2.
  split <- .zcurve_EMc_fit_fast_RCpp(2.5, 5.98, 6.08, mu, 1, 1, a, b, .05, 100, 1e-12)
  expect_equal(split$prop_high, .4)
  infinite_range <- .zcurve_EMc_fit_fast_RCpp(2.5, 5.9, Inf, mu, 1, 1, a, Inf, .05, 100, 1e-12)
  expect_equal(infinite_range$prop_high, 0)
})

test_that("cluster resampling keeps a finite crossing together", {
  # Every article contains one near-cutoff report plus one low point.
  # Every cluster bootstrap draw therefore has exactly 1/4 high weight.
  n <- 16
  dat <- zcurve_data(rep(c("z = 6.0", "z = 2.50"), n), id = rep(seq_len(n), each = 2))
  for (method in c("w", "b")) {
    fit <- suppressWarnings(zcurve_clustered(dat, method, bootstrap = 3,
                                             control = list(fit_reps = 2L)))
    expect_equal(fit$fit$prop_high, .25)
    expect_equal(fit$boot$prop_high, rep(.25, 3))
  }
  ordinary <- suppressWarnings(zcurve(z.lb = rep(5.95, n), z.ub = rep(6.05, n),
                                      bootstrap = 4, control = list(fit_reps = 2L)))
  expect_equal(ordinary$boot$prop_high, rep(.5, 4))
})

test_that("the joint EM estimates the low mixture and the tail together", {
  a <- 2
  mu <- c(0, 3)
  x <- c(seq(2.01, 2.22, length.out = 30), seq(2.8, 4.5, length.out = 45), rep(7, 12))
  lb <- rep(3.3, 35)
  density <- cbind(sapply(mu, function(m) exp(.zdist_lpdf(x[x <= 6], m, 1, a, 6))), 0)
  tail_bin <- vapply(mu, function(m) exp(.zdist_cens_lpdf(3.3, 6, m, 1, a, 6)), numeric(1))
  density <- rbind(density, c(0, 0, 1), c(tail_bin, 1))
  counts <- c(rep(1, sum(x <= 6)), 12, length(lb))
  masses <- function(par) { w <- exp(c(par, 0)); w / sum(w) }
  nll <- function(par) -sum(counts * log(drop(density %*% masses(par))))
  ref <- optim(c(0, 0), nll, method = "BFGS", control = list(reltol = 1e-13))
  em <- .zcurve_EMc_fit_fast_RCpp(x, lb, rep(Inf, length(lb)), mu, c(1, 1),
                                  c(.5, .5), a, 6, .05, 10000, 1e-10)
  expect_equal(c((1 - em$prop_high) * em$weights, em$prop_high), masses(ref$par), tolerance = 1e-5)
  expect_equal(em$Q, -ref$value, tolerance = 1e-9)
})

test_that("iteration-limit warnings apply to the joint open-interval bootstrap", {
  z <- rep(seq(2.1, 5.9, length.out = 60), 6)
  ctrl <- list(fit_reps = 2L, max_iter_boot = 1L)
  capture_warnings <- function(expr) {
    messages <- character()
    withCallingHandlers(expr, warning = function(w){
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    messages
  }
  exact <- capture_warnings(zcurve(z, control = ctrl, bootstrap = 3))
  open <- capture_warnings(zcurve(z, z.lb = rep(3.3, 80), z.ub = rep(Inf, 80),
                                  control = ctrl, bootstrap = 3))
  expect_false(any(grepl("iteration limit", exact)))
  expect_true(any(grepl("iteration limit", open)))
})

test_that("component weights are NA when all probability lies above the fitting bound", {
  dat <- zcurve_data(rep("p < .001", 40))
  fits <- list(
    function() zcurve(data = dat, bootstrap = 4, control = list(fit_reps = 2L)),
    function() zcurve_clustered(dat, "w", bootstrap = 4, control = list(fit_reps = 2L)),
    function() zcurve_clustered(dat, "b", bootstrap = 4, control = list(fit_reps = 2L)))
  for(refit in fits){
    set.seed(1)
    expect_warning(fit <- refit(), "component weights are undefined")
    expect_equal(fit$fit$prop_high, 1)
    expect_equal(unname(fit$coefficients[c("ERR", "EDR")]), c(1, 1))
    expect_true(all(is.na(fit$fit$weights)) && all(is.na(fit$boot$weights)))
    expect_true(all(is.na(summary(fit, type = "parameters")$coefficients[, c("Weight", "l.CI", "u.CI")])))
    expect_equal(unname(summary(fit)$coefficients["EDR", ]), c(1, .95, 1))
    expect_error(plot(fit), "no estimated in-range mass")
  }
  # A bound just below b leaves a trace of in-range mass that the data cannot detect.
  expect_warning(trace <- zcurve(z.lb = rep(5.99, 50), z.ub = rep(Inf, 50), bootstrap = FALSE,
                                 control = list(fit_reps = 2L)), "component weights are undefined")
  expect_true(all(is.na(trace$fit$weights)))
})

test_that("a few repeated star categories flag weak identification", {
  dat <- zcurve_data(rep(c("<.05", "<.01", "<.001"), each = 120), p_graded = TRUE)
  expect_warning(zcurve(data = dat, bootstrap = FALSE, control = list(fit_reps = 2L)),
                 "Too few distinct censoring categories")
})

test_that("a cluster draw with only full-range reports preserves the point fit", {
  dat <- zcurve_data(c(rep("z = 2.60", 20), rep("p < .05", 9)),
                     id = c(rep(1, 20), 2:10))
  for(method in c("w", "b")){
    set.seed(222)
    messages <- character()
    fit <- withCallingHandlers(zcurve_clustered(dat, method, bootstrap = 8,
                                                control = list(fit_reps = 2L)),
      warning = function(w){
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    expect_true(any(grepl("without bootstrap intervals", messages)))
    expect_true(all(is.finite(fit$coefficients)))
    expect_null(fit$boot)
  }
})
