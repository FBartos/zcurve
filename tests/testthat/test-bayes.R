context("Bayesian nonparametric selection model")

# Small particle sets are sufficient for algebraic identities. An explicit
# all-null population gives an independent analytical reference for w.
null_fit <- function(z, ..., control = list()){
  zcurve(z, ..., method = "Bayes", control = c(
    list(prior_all_null = 1, particles = 128L), control))
}

small_bayes <- function(z, ..., control = list()){
  set.seed(135)
  suppressWarnings(zcurve(z, ..., method = "Bayes", control = c(
    list(particles = 48L, sweeps = 2L), control)))
}

test_that("the uniform EDR prior survives conditioning on uninformative reports", {
  # Each censored result is known only to be significant. Conditional on
  # significance it cannot update either the EDR or the population odds.
  set.seed(622)
  x <- suppressWarnings(zcurve(p.lb = 0, p.ub = .05, method = "Bayes",
    control = list(selection = "significant", particles = 384L, sweeps = 1L)))
  p <- x$fit$posterior
  expect_equal(sum(p$probability), 1, tolerance = 1e-10)
  expect_equal(unname(summary(x)$model$population), rep(1 / 3, 3), tolerance = .04)
  cdf <- vapply(c(.2, .5, .8), function(t)
    sum(p$probability[p$EDR <= .05 + .95 * t & p$population != "all_null"]) /
      sum(p$probability[p$population != "all_null"]), numeric(1))
  expect_equal(cdf, c(.2, .5, .8), tolerance = .06)
  expect_equal(unname(coef(x)["EDR"]), (.05 + 2 * .525) / 3, tolerance = .04)
  expect_null(p$w)
})

test_that("null and same-direction rates are exact at multiple significance levels", {
  for(alpha in c(.01, .05, .10)){
    x <- null_fit(c(1, 2, 3, 4), control = list(sig_level = alpha, weight = 1))
    expect_equal(unname(coef(x)), c(alpha / 2, alpha, 1, 1, 1))
    expect_equal(power_distribution(x, c(0, alpha, 1))$Estimate, c(0, 1, 1))
    expect_equal(x$fit$diagnostics[[1, "log_evidence"]], sum(log(2 * dnorm(1:4))))
    expect_equal(summary(x)$model$population[["all_null"]], 1)
    expect_equal(unname(summary(x)$coefficients["EDR", ]), rep(alpha, 3))
    expect_equal(summary(x, all = TRUE)$coefficients["Soric FDR", "Estimate"], 1)
  }
})

test_that("integrated reporting likelihood agrees with direct quadrature", {
  for(k in c(0, 1, 4, 10)) for(a in c(.3, 1, 2)){
    z <- c(rep(2.4, k), .3, 1, 1.8)
    l <- length(z) - k
    likelihood <- function(w) w^l / (.05 + .95 * w)^length(z)
    moment <- function(j) integrate(function(w) likelihood(w) * a * w^(a - 1 + j),
                                    0, 1, rel.tol = 1e-9)$value
    fit <- null_fit(z, control = list(weight_shape = a, prior_no_selection = .4))
    mass <- .4 + .6 * moment(0)
    expect_equal(fit$fit$diagnostics[[1, "log_evidence"]],
                 sum(log(2 * dnorm(z))) + log(mass), tolerance = 1e-7)
    expect_equal(summary(fit)$model$no_selection, .4 / mass, tolerance = 1e-7)
    expect_equal(coef(fit)[["w"]], (.4 + .6 * moment(1)) / mass, tolerance = .001)
  }
})

test_that("sampling design controls the information used", {
  z <- c(1, 1.3, 2, 2.4, 3.8, 4.2)
  above <- z[z > qnorm(.975)]
  sig <- small_bayes(z, control = list(selection = "significant"))
  zero <- small_bayes(above, control = list(weight = 0))
  expect_equal(coef(sig), coef(zero)[names(coef(sig))])
  expect_equal(included_n(sig)$N, 4)
  expect_equal(significant_n(sig)$N, 4)
  expect_equal(summary(sig)$model$N_all, 6)
  expect_false("w" %in% names(coef(sig)))
  counted <- small_bayes(z, control = list(selection = "counts"))
  other <- small_bayes(c(.1, .2, above), control = list(selection = "counts"))
  expect_equal(coef(counted), coef(other))
  expect_equal(included_n(counted)$N, 6)
  strata <- null_fit(z, control = list(selection = "strata"))
  expect_equal(strata$fit$diagnostics[[1, "log_evidence"]],
               sum(log(2 * dnorm(z))) - 4 * log(.05) - 2 * log(.95))
  expect_equal(null_fit(z, control = list(weight = 1))$coefficients[["w"]], 1)
  expect_warning(null_fit(above), "filtered by design")
})

test_that("signs, precise p-values and censoring use the folded sampling law", {
  z <- c(0, 1.4, qnorm(.975), 2.1, 2.8, 4)
  x <- null_fit(z)
  expect_equal(x$N_sig, 4)
  expect_equal(coef(x), coef(null_fit(-z)))
  y <- zcurve(p = 2 * pnorm(-z), method = "Bayes",
              control = list(prior_all_null = 1, particles = 128L))
  expect_equal(y$N_sig, 4)
  expect_equal(coef(x), coef(y))
  d <- zcurve_data(c("p > .05", "p < .05", "z = 2.71", "p < .01"), rounded = FALSE)
  bounds <- zcurve(data = d, method = "Bayes",
                   control = list(weight = .25, prior_all_null = 1, particles = 32L))
  ref <- log(.95 * .25) + log(.05) + log(.01) + log(2 * dnorm(2.71)) - 4 * log(.05 + .95 * .25)
  expect_equal(bounds$fit$diagnostics[[1, "log_evidence"]], ref)
  expect_equal(bounds$N_sig, 3)
  expect_equal(bounds$N_used, 4)
  exact <- null_fit(c(.5, 2.1), z.lb = c(1, 2.7), z.ub = c(1.7, Inf), control = list(weight = 1))
  expect_equal(exact$fit$diagnostics[[1, "log_evidence"]],
    sum(log(2 * dnorm(c(.5, 2.1)))) + log(2 * (pnorm(1.7) - pnorm(1))) + log(2 * pnorm(-2.7)))
})

test_that("posterior rates, distributions and intervals agree draw by draw", {
  z <- c(.31, .9, 1.5, 2, 2.2, 2.9, 3.2, 4.7, 5.1)
  x <- small_bayes(z)
  expect_true(is.zcurve(x))
  expect_null(x$boot)
  p <- x$fit$posterior
  f <- x$fit
  expect_equal(sum(p$probability), 1, tolerance = 1e-10)
  for(i in which(p$population == "mixed")[1:5]){
    j <- p$draw[i]
    mass <- c(p$pi0[i], (1 - p$pi0[i]) * f$mass[j, ])
    mu <- c(0, f$mu[j, ])
    plus <- pnorm(mu - qnorm(.975))
    minus <- pnorm(-mu - qnorm(.975))
    expect_equal(p$EDR[i], sum(mass * (plus + minus)), tolerance = 1e-9)
    expect_equal(p$ERR[i], sum(mass * (plus^2 + minus^2)) / p$EDR[i], tolerance = 1e-9)
    expect_equal(p$Z0[i], mass[1] * .05 / p$EDR[i])
  }
  expect_equal(coef(x), coef(small_bayes(z)))
  expect_equal(power_distribution(x, c(0, .05, 1))$Estimate, c(0, coef(x)[["pi0"]], 1))
  expect_true(all(diff(power_distribution(x)$Estimate) >= -1e-12))
  expect_equal(summary(x, type = "parameters")$coefficients, power_distribution(x))
  expect_equal(file_drawer_ration(x)$Estimate, sum(p$probability * (1 / p$EDR - 1)))
  expect_equal(EDR(x)$Estimate, coef(x)[["EDR"]])
  expect_equal(ERR(x)$Estimate, coef(x)[["ERR"]])
  expect_true(EDR(x)$l.CI >= .05 && ERR(x)$u.CI <= 1)
  expect_true(summary(x, conf.level = .80)$coefficients["EDR", "l.CI"] >= EDR(x)$l.CI)
  expect_output(print(summary(x)), "credible intervals")
  expect_s3_class(plot(x, plot_type = "ggplot", CI = TRUE, annotation = TRUE), "ggplot")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(x, CI = TRUE, extrapolate = TRUE))
})

test_that("unsupported or conflicting Bayesian requests fail explicitly", {
  z <- c(1, 2, 3)
  expect_error(null_fit(z, control = list(weight = 0)), "zero reporting")
  expect_error(null_fit(z, control = list(selection = "significant", weight = 1)), "Conditional")
  expect_error(null_fit(z, control = list(weight = .1, weight_shape = 1)), "fixed")
  expect_error(null_fit(z, control = list(weight_shape = 0)), "weight_shape")
  expect_error(null_fit(z, control = list(weight = 1.1)), "weight")
  expect_error(null_fit(z, control = list(selection = "auto")), "selection")
  expect_error(null_fit(z, control = list(unknown = 1)), "named Bayesian")
  expect_error(null_fit(z, bootstrap = 100), "bootstrap")
  expect_error(null_fit(z, z.lb = 1, z.ub = 2.2), "crosses")
  expect_error(null_fit(c(Inf, 2), control = list(b = Inf)), "finite")
  expect_error(null_fit(.1, control = list(selection = "significant")), "No test")
  dat <- zcurve_data(c("z=2.0", "z=2.3"), id = c(1, 1), rounded = FALSE)
  expect_error(zcurve(data = dat, method = "Bayes"), "cluster")
})

test_that("pooling preserves exact ties and repeated right-censored intervals", {
  obs <- zcurve:::.bayes_observations(c(6, 6, 3, 6, 3), c(Inf, 6, 3, Inf, 3))
  expect_equal(unname(obs), rbind(c(3, 3, 2), c(6, 6, 1), c(6, Inf, 2)))
  expect_identical(dim(zcurve:::.bayes_observations(numeric(), numeric())), c(0L, 3L))
})

test_that("a count of nonsignificant tests is a full lower interval", {
  a <- small_bayes(c(0, .1, .9, 2, 2.4, 3.8, 5.1), control = list(selection = "counts"))
  b <- small_bayes(c(2, 2.4, 3.8, 5.1), p.lb = rep(.05, 3), p.ub = rep(1, 3))
  expect_equal(coef(a), coef(b), tolerance = 1e-8)
  low <- null_fit(c(0, .1, .8), control = list(selection = "counts"))
  expect_true(is.finite(coef(low)[["w"]]))
  expect_equal(EDR(low)$Estimate, .05)
  expect_error(zcurve(p = c(.04, NA), method = "Bayes"), "non-missing")
})

test_that("the analytic model retains one entry per draw for widely separated scores", {
  control <- zcurve:::.zcurve_Bayes.control(list(
    prior_all_null = 1, weight = 1, b = Inf, particles = 32L
  ))
  z <- c(.5, 45)
  input <- zcurve:::.bayes_input(z, numeric(), numeric(), control)
  fit <- zcurve:::.bayes_run(input, control)$fits$all_null
  fields <- c("power", "joint", "pi0", "w", "point", "ancestors")
  expect_true(all(lengths(fit[fields]) == control$particles))
  expect_true(all(is.na(fit$ancestors)))
  expect_equal(fit$log_evidence, sum(log(2) + dnorm(z, log = TRUE)))
})

test_that("unbounded fits retain large scores and the model endpoint at zero null mass", {
  fit <- small_bayes(c(2.1, 2.2, 3.7, 4.4, 12, 20, 40),
                     control = list(selection = "significant", prior_all_null = 0, b = Inf))
  expect_true(all(is.finite(fit$fit$diagnostics)))
  expect_true(all(is.finite(coef(fit))))
  expect_equal(summary(fit)$model$population[["all_null"]], 0)
  expect_equal(fit$N_used, 7)
  expect_error(power_distribution(fit, at = -.1), "cutoffs")
})

test_that("population model weights reproduce averaged estimates in every sampling design", {
  z <- c(.4, 1.3, 1.8, 2.1, 2.2, 2.6, 3, 3.8)
  for(design in c("reported", "significant", "counts", "strata")){
    opts <- list(selection = design, prior_all_null = .2)
    if(design %in% c("reported", "counts")) opts$prior_no_selection <- .4
    x <- small_bayes(z, control = opts)
    before <- .Random.seed
    models <- summary(x, type = "models", all = TRUE)
    tab <- models$coefficients
    expect_equal(rownames(tab), c("all_null", "mixed", "all_alternative"))
    expect_equal(unname(tab[, "Prior"]), c(.2, .4, .4))
    expect_equal(tab[, "Posterior"], summary(x)$model$population)
    expect_equal(sum(tab[, "Posterior"]), 1)
    expect_equal("w" %in% colnames(tab), design %in% c("reported", "counts"))
    expect_equal(unname(tab[c("all_alternative", "all_null"), "pi0"]), c(0, 1))
    expect_equal(unname(tab["all_null", c("EDR", "ERR")]), c(.05, .025))
    est <- summary(x, all = TRUE)$coefficients[, "Estimate"]
    expect_equal(drop(crossprod(tab[, "Posterior"], tab[, names(est)])), est)
    for(m in rownames(tab)){
      s <- summary(x, model = m, all = TRUE, conf.level = .80)
      expect_equal(s$coefficients[, "Estimate"], tab[m, names(est)])
      expect_equal(s$model$population, models$model$population)
      expect_equal(power_distribution(x, at = .05, model = m)$Estimate, unname(tab[m, "pi0"]))
    }
    expect_equal(summary(x, type = "parameters", model = "mixed")$coefficients,
                 power_distribution(x, model = "mixed"))
    expect_identical(before, .Random.seed)
    expect_output(print(models), "conditional posterior means")
    expect_output(print(summary(x, model = "mixed")), "Mixed")
  }
})

test_that("conditional intervals normalize within a model even for tiny posterior weights", {
  x <- small_bayes(c(1.2, 2, 2.3, 3, 3.5))
  p <- x$fit$posterior
  mixed <- p[p$population == "mixed", ]
  prob <- mixed$probability / sum(mixed$probability)
  expect_equal(mixed$conditional_probability, prob)
  s <- summary(x, model = "mixed", conf.level = .80)$coefficients
  ix <- order(mixed$EDR)
  q <- vapply(c(.1, .9), function(t) mixed$EDR[ix[which(cumsum(prob[ix]) >= t)[1]]], numeric(1))
  expect_equal(unname(s["EDR", 2:3]), q)
  old <- x
  old$fit$posterior$conditional_probability <- NULL
  expect_equal(summary(old, type = "models")$coefficients, summary(x, type = "models")$coefficients)

  extreme <- small_bayes(c(2.1, 3.1, 5, 45), control = list(selection = "significant", b = Inf))
  tab <- summary(extreme, type = "models")$coefficients
  expect_equal(tab[["all_null", "Posterior"]], 0)
  expect_equal(tab[["all_null", "EDR"]], .05)
  expect_equal(summary(extreme, model = "all")$coefficients[["ERR", "Estimate"]], .025)
})

test_that("model selection respects excluded populations and rejects incompatible requests", {
  x <- null_fit(c(1, 2, 3))
  tab <- summary(x, type = "models")$coefficients
  expect_equal(rownames(tab), "all_null")
  expect_equal(unname(tab[1, c("Prior", "Posterior")]), c(1, 1))
  expect_error(summary(x, model = "no"), "No draws")
  expect_error(summary(x, model = "other"), "Use model")
  expect_error(summary(x, model = "mixed", type = "models"), "Omit")
  y <- small_bayes(c(.2, 2, 3), control = list(prior_all_null = 0))
  expect_equal(rownames(summary(y, type = "models")$coefficients), c("mixed", "all_alternative"))
  expect_error(power_distribution(y, model = "all"), "No draws")
  em <- suppressWarnings(zcurve(seq(2, 5, length.out = 30), bootstrap = FALSE))
  expect_error(summary(em, type = "models"), "Bayesian")
  expect_error(summary(em, model = "mixed"), "Bayesian")
})

test_that("counts can be supplied with only the significant scores", {
  z <- c(2.1, 2.3, 2.5, 2.8, 3, 4)
  x <- small_bayes(z, control = list(selection = "counts", n_nonsignificant = 5))
  y <- small_bayes(c(.1, .8, 1.1, 1.5, 1.9, z), control = list(selection = "counts"))
  expect_equal(summary(x, type = "models")$coefficients, summary(y, type = "models")$coefficients)
  expect_equal(summary(x, all = TRUE)$coefficients, summary(y, all = TRUE)$coefficients)
  expect_equal(ODR(x)$Estimate, 6 / 11)
  expect_equal(included_n(x)$N, 11)
  expect_equal(significant_n(x)$N, 6)
  expect_error(null_fit(c(1, z), control = list(selection = "counts", n_nonsignificant = 3)), "either")
  expect_error(null_fit(z, control = list(n_nonsignificant = 3)), "requires")
  overflow <- list(selection = "counts", n_nonsignificant = .Machine$integer.max)
  expect_error(null_fit(z, control = overflow), "Too many reports")
  for(n in list(-1, 1.5, NA_real_, Inf, c(1, 2)))
    expect_error(null_fit(z, control = list(selection = "counts", n_nonsignificant = n)), "n_nonsignificant")
})

test_that("Bayesian results follow the model and observed-count layout", {
  x <- null_fit(c(rep(.5, 162), rep(2.1, 403)))
  s <- summary(x)
  expect_identical(rownames(s$coefficients), c("ERR", "EDR"))
  expect_identical(rownames(summary(x, all = TRUE)$coefficients)[1:5], c("ERR", "EDR", "pi0", "Z0", "w"))
  expect_identical(names(s$model$population), c("all_null", "mixed", "all_alternative"))
  lines <- capture.output(print(s))
  expect_true("model: Bayesian non-parametric (reported)" %in% lines)
  expect_match(lines[match("Posterior population probabilities", lines) + 1],
               "All null +Mixed +All alternative")
  expect_equal(lines[length(lines) - 1L], "")
  expect_equal(lines[length(lines)],
    "z-values: 565 supplied, 403 significant (ODR = 0.71, 95% CI [0.67, 0.75]).")
  y <- zcurve(p = c(rep(.01, 10), rep(.2, 10)), method = "Bayes", control = list(prior_all_null = 1))
  expect_output(print(summary(y, conf.level = .90)), "p-values: 20 supplied, 10 significant .*90% CI")
  expect_output(print(summary(y, type = "models")), "All null")
  expect_false("w" %in% rownames(summary(null_fit(2:4, control = list(selection = "significant")),
                                          all = TRUE)$coefficients))
})

test_that("old population selectors and stored fits remain usable", {
  x <- small_bayes(c(1, 1.3, 1.9, 2, 2.1, 2.6, 3))
  old <- x
  old$fit$posterior$population <- c(all_null = "all", mixed = "mixed", all_alternative = "no")[
    x$fit$posterior$population]
  expect_equal(summary(old, type = "models")$coefficients, summary(x, type = "models")$coefficients)
  expect_equal(summary(old, model = "no")$coefficients, summary(x, model = "All alternative")$coefficients)
  expect_equal(summary(old, model = "all")$coefficients, summary(x, model = "all_null")$coefficients)
  expect_output(print(summary(old, type = "models")), "All alternative")
  expect_true(all(c("p_all_null", "p_mixed", "p_all_alternative") %in% colnames(summary(x)$diagnostics)))
})

test_that("NCP bins contain the population mass including the exact zero", {
  x <- small_bayes(c(.3, .5, 1.5, 2.1, 2.4, 2.5, 2.9, 3.8, 4.2), control = list(prior_no_selection = .4))
  for(m in list(NULL, "all_null", "mixed", "all_alternative")){
    d <- zcurve:::.bayes_distribution_bins(x, "ncp", .5, m)
    expect_equal(sum(d$Estimate), 1, tolerance = 1e-10)
    p <- power_distribution(x, at = .05, model = m)
    expect_equal(unname(unlist(d[1, c("Estimate", "l.CI", "u.CI")])),
                 unname(unlist(p[1, c("Estimate", "l.CI", "u.CI")])))
    expect_equal(sum(d$Estimate[d$hi <= 2]), power_distribution(x, at = z_to_power(2), model = m)$Estimate)
    expect_true(all(d$l.CI >= 0 & d$u.CI <= 1 + 1e-12))
  }
  expect_equal(nrow(zcurve:::.bayes_distribution_bins(x, "ncp", .5, "all_null")), 1)
  g <- plot(x, type = "ncp", plot_type = "ggplot", CI = TRUE, binwidth = .5, annotation = TRUE)
  expect_s3_class(g, "ggplot")
  expect_silent(invisible(ggplot2::ggplot_build(g)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(x, type = "NCP", CI = TRUE))
  expect_invisible(plot(x, type = "ncp", model = "all_null"))
  expect_error(plot(x, type = "ncp", binwidth = 0), "binwidth")
  expect_error(plot(x, type = "ncp", model = "other"), "Use model")
  expect_error(plot(x, type = "ncp", extrapolate = TRUE), "before selection")
  expect_error(plot(structure(list(method = "EM"), class = "zcurve"), type = "ncp"), "Bayesian")
})

test_that("study power transforms NCPs while EDR summarizes whole populations", {
  x <- small_bayes(c(.2, .8, 1.9, 2, 2.1, 2.5, 2.8, 3.8, 4.2),
                   control = list(sig_level = .10, prior_all_null = .2, prior_no_selection = .4))
  for(m in list(NULL, "all_null", "mixed", "all_alternative")){
    power <- zcurve:::.bayes_distribution_bins(x, "power", .2, m)
    edr <- zcurve:::.bayes_distribution_bins(x, "edr", .2, m)
    expect_equal(sum(power$Estimate), 1, tolerance = 1e-10)
    expect_equal(sum(edr$Estimate), 1, tolerance = 1e-10)
    expect_equal(sum(edr$Prior), 1, tolerance = 1e-10)
    expect_equal(edr$hi[length(edr$hi)], 1)
    expect_equal(power$lo[1], .10)
    expect_equal(edr$lo[1], .10)
    expect_equal(cumsum(power$Estimate), power_distribution(x, at = power$hi, model = m)$Estimate)
    expect_identical(summary(x, type = "parameters", model = m)$coefficients,
                     power_distribution(x, model = m))
    tab <- summary(x, model = m, all = TRUE)$coefficients
    expect_equal(power$Estimate[1], tab[["pi0", "Estimate"]])
    expect_equal(attr(edr, "interval"), tab["EDR", ])
    u <- (edr$hi - .10) / .90
    expected <- if(is.null(m)) .2 + .8 * u else switch(m,
      all_null = rep(1, length(u)), mixed = 1 - (1 - u)^2, all_alternative = u^2)
    expect_equal(cumsum(edr$Prior), expected, tolerance = 1e-10)
    if(is.null(m)){
      expect_equal(edr$Estimate[1], summary(x)$model$population[["all_null"]])
      p <- x$fit$posterior
      expect_equal(cumsum(edr$Estimate)[-1],
                   vapply(edr$hi[-1], function(t) sum(p$probability[p$EDR <= t]), numeric(1)))
    }
  }
})

test_that("EDR and power are available with both graphics systems without refitting", {
  x <- small_bayes(c(.8, 1, 1.5, 2.2, 3.1, 4, 4.2))
  before <- .Random.seed
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for(type in c("EDR", "power")){
    expect_invisible(plot(x, type = type, CI = TRUE, annotation = TRUE))
    g <- plot(x, type = type, plot_type = "ggplot", CI = TRUE, binwidth = .12, model = "All null")
    expect_s3_class(g, "ggplot")
    expect_silent(invisible(ggplot2::ggplot_build(g)))
    expect_error(plot(x, type = type, binwidth = 0), "binwidth")
    expect_error(plot(structure(list(method = "EM"), class = "zcurve"), type = type), "Bayesian")
  }
  expect_identical(before, .Random.seed)
})

test_that("ancestry variance recovers an exact small SMC variance", {
  # Enumerate two iid prior particles and their two independent offspring
  # for one fixed tempering step with identity mutation.
  outcomes <- expand.grid(x = 0:1, y = 0:1, a = 1:2, b = 1:2)
  exact <- apply(outcomes, 1, function(row){
    x <- row[1:2]
    g <- 1 + 2 * x
    parent <- row[3:4]
    prob <- prod(dbinom(x, 1, .4)) * prod((g / sum(g))[parent])
    h <- cbind(one = 1, contrast = x - 0.7)
    values <- mean(g) * h[parent, , drop = FALSE] / 2
    families <- rowsum(values, parent)
    c(prob, colSums(values), zcurve:::.bayes_family_variance(families, 2, 1))
  })
  pr <- exact[1, ]
  expect_equal(sum(pr), 1)
  avg <- drop(exact[2:3, ] %*% pr)
  expect_equal(drop(exact[4:5, ] %*% pr), drop(exact[2:3, ]^2 %*% pr) - avg^2,
               tolerance = 1e-12)
})

test_that("one run tracks numerical uncertainty separately from posterior intervals", {
  ctrl <- zcurve:::.zcurve_Bayes.control(NULL)
  expect_equal(ctrl$particles, 2048L)
  expect_false("runs" %in% names(ctrl))
  expect_error(zcurve:::.zcurve_Bayes.control(list(runs = 1)), "Remove 'runs'")
  expect_error(zcurve:::.zcurve_Bayes.control(list(runs = 4)), "Remove 'runs'")
  set.seed(87)
  x <- suppressWarnings(zcurve(c(.4, .8, 1.3, 1.7, 2, 2.1, 2.6, 3, 3.8, 4.2), method = "Bayes",
      control = list(particles = 512, sweeps = 2, prior_no_selection = .4)))
  s <- summary(x)
  expect_true(is.logical(s$converged) && !is.na(s$converged))
  expect_equal(nrow(s$diagnostics), 1)
  expect_equal(s$mcse, x$fit$mcse)
  expect_true(all(is.finite(s$mcse[c("ERR", "EDR")])))
  expect_true(all(s$mcse[c("ERR", "EDR")] > 0))
  fields <- c("w", "p_unbiased", "p_all_null", "p_mixed", "p_all_alternative", "log_evidence")
  expect_true(all(fields %in% names(s$mcse)))
  expect_true(all(s$diagnostics[1, c("families_mixed", "families_all_alternative")] > 1))
  expect_equal(sum(x$fit$posterior$probability), 1)
  expect_equal(EDR(x)$l.CI, s$coefficients[["EDR", "l.CI"]])
  expect_output(print(s), "Monte Carlo SE")
  expect_null(summary(x, model = "mixed")$mcse)
  expect_false(any(grepl("Monte Carlo SE", capture.output(print(summary(x, model = "mixed"))))))
  fixed <- zcurve(c(.1, 2, 3), method = "Bayes",
       control = list(particles = 64, prior_all_null = 1, prior_no_selection = .5))
  expect_true(all(summary(fixed)$mcse == 0))
  expect_true(fixed$converged)
})

test_that("family contributions pool reporting alternatives and propagate model weights", {
  family <- c(1L, 1L, 1L, 1L, 1L, 2L, 2L, 3L)
  make <- function(label, offset, q, edr){
    data.frame(draw = offset + seq_along(family), population = label, probability = q / 8,
               EDR = edr, ERR = .4, w = seq(.1, .8, by = .1))
  }
  no <- make("all_alternative", 0, .45, seq(.2, .9, by = .1))
  mix <- make("mixed", 8, .35, seq(.1, .45, by = .05))
  all <- make("all_null", 16, .20, .05)
  p <- rbind(no, mix, all)
  point <- p
  point$probability <- p$probability * .4
  point$w <- 1
  p$probability <- p$probability * .6
  p <- rbind(p, point)
  stats <- c(zcurve:::.bayes_means(p), p_all_null = .2, p_mixed = .35,
             p_all_alternative = .45, p_unbiased = .4)
  run <- list(post = p, stats = stats, fits = list(
    all_alternative = list(ancestors = family, stages = 1),
    mixed = list(ancestors = rev(family), stages = 2),
    all_null = list(ancestors = rep(NA_integer_, 8))))
  se <- zcurve:::.bayes_mcse(run)

  incomplete <- run
  incomplete$fits$all_null$ancestors <- NULL
  expect_error(zcurve:::.bayes_mcse(incomplete), "one ancestor entry")

  # Direct ordered-pair form of Lee & Whiteley (4), using the pooled mean.
  v <- function(values, ancestor, stages){
    different <- outer(ancestor, ancestor, "!=")
    mean(values)^2 - (8 / 7)^(stages + 1) * sum(outer(values, values) * different) / 64
  }
  total <- function(h1, h2) sqrt(.45^2 * v(h1, family, 1) + .35^2 * v(h2, rev(family), 2))
  expect_equal(se[["EDR"]], total(no$EDR - stats[["EDR"]], mix$EDR - stats[["EDR"]]))
  expect_equal(se[["w"]], total(.6 * no$w + .4 - stats[["w"]], .6 * mix$w + .4 - stats[["w"]]))
  expect_equal(se[["p_all_alternative"]], total(rep(.55, 8), rep(-.45, 8)))
  expect_equal(se[["log_evidence"]], total(rep(1, 8), rep(1, 8)))
  expect_equal(se[["p_all_null"]], .2 * se[["log_evidence"]])

  # A negative variance in one branch must not be hidden by the other.
  run$fits$all_alternative$ancestors <- 1:8
  run$fits$mixed$ancestors <- rep(1:2, each = 4)
  expect_true(is.na(zcurve:::.bayes_mcse(run)[["log_evidence"]]))
  run$fits$mixed$ancestors <- rep(1L, 8)
  expect_true(all(is.na(zcurve:::.bayes_mcse(run))))
})

test_that("a loss of particle families and unavailable MCSEs are flagged", {
  se <- c(EDR = .001, ERR = .002)
  diagnostics <- rbind(c(effective_families_mixed = 20, effective_families_all_alternative = 21))
  expect_null(zcurve:::.bayes_mcse_issue(se, diagnostics))
  diagnostics[1, 2] <- 7
  expect_match(zcurve:::.bayes_mcse_issue(se, diagnostics), "7.0 effective particle families")
  diagnostics[1, 2] <- 21
  issue <- zcurve:::.bayes_mcse_issue(c(EDR = NA_real_), diagnostics)
  expect_match(issue, "unavailable")
  expect_false(grepl("Estimates may be unreliable", issue, fixed = TRUE))
  fit <- small_bayes(c(1.1, 1.5, 2, 2.6, 3))
  expect_identical(fit$converged, is.null(zcurve:::.bayes_mcse_issue(fit$fit$mcse, fit$fit$diagnostics)))
})

test_that("old Bayesian objects remain printable without an MCSE", {
  fit <- small_bayes(c(.4, .8, 1.4, 2, 2.3, 2.6))
  fit$fit$mcse <- NULL
  fit$converged <- FALSE
  expect_output(print(summary(fit)), "diagnostics")
  expect_null(summary(fit)$mcse)
})

test_that("Bayesian scores above b contribute one tail probability apiece", {
  a <- .05
  for(b in c(4, 6)){
    z <- c(1, b, 15, -30)
    x <- null_fit(z, control = list(b = b, weight = .25))
    ll <- sum(log(2 * dnorm(c(1, b)))) + 2 * log(2 * pnorm(-b)) +
      log(.25) - length(z) * log(a + .25 * (1 - a))
    expect_equal(x$fit$diagnostics[[1, "log_evidence"]], ll, tolerance = 1e-10)
    expect_equal(x$N_high, 2)
    expect_equal(x$N_obs, 4)
    expect_equal(x$N_sig, 3)
    expect_equal(x$N_used, 4)
    expect_equal(x$data, abs(z))
    p <- zcurve(p = 2 * pnorm(-abs(z)), method = "Bayes",
                control = list(b = b, weight = .25, prior_all_null = 1, particles = 128L))
    expect_equal(p$N_high, 2)
    expect_equal(p$fit$diagnostics, x$fit$diagnostics)
    expect_output(print(summary(x)), "2 results above")
  }
  exact <- null_fit(c(1, 15, 30), control = list(b = Inf, weight = 1))
  expect_equal(exact$N_high, 0)
  expect_equal(exact$fit$diagnostics[[1, "log_evidence"]],
               sum(log(2 * dnorm(c(1, 15, 30)))))
  for(b in list(0, 1.5, qnorm(.025, lower.tail = FALSE), NA, NaN, c(6, 7), "6"))
    expect_error(null_fit(2:4, control = list(b = b)), "significance cutoff")
})

test_that("automatic tail coarsening agrees with explicit right censoring", {
  z <- c(.3, 1.2, 2.1, 2.9, 3.8, 6)
  for(mode in c("reported", "significant", "strata", "counts")){
    auto <- small_bayes(c(z, 15, 30), control = list(selection = mode))
    manual <- small_bayes(z, z.lb = c(6, 6), z.ub = c(Inf, Inf), control = list(selection = mode, b = Inf))
    expect_identical(auto$fit, manual$fit)
    expect_equal(auto$control$b, 6)
    expect_equal(auto$N_high, 2)
    expect_equal(auto$N_used, if(mode == "significant") 6 else 8)
  }
  ref <- small_bayes(c(z, 7, 8))
  expect_identical(small_bayes(c(z, 1e6, Inf))$fit, ref$fit)
  expect_identical(small_bayes(z, p = c(0, 0))$fit, ref$fit)
  expect_identical(small_bayes(z, z.lb = c(7, 15), z.ub = c(12, Inf))$fit, ref$fit)
  cross <- null_fit(z, z.lb = c(5, 5.5), z.ub = c(6, 6.1), control = list(weight = 1))
  expect_equal(cross$N_high, 0)
  expect_equal(cross$fit$diagnostics[[1, "log_evidence"]],
     sum(log(2 * dnorm(z))) + log(2 * (pnorm(-5) - pnorm(-6))) + log(2 * pnorm(-5.5)))
})

test_that("Bayesian histograms omit the tail without reallocating its probability", {
  x <- null_fit(c(.5, 2, 3, 6, 15, 30), control = list(weight = 1))
  g <- plot(x, plot_type = "ggplot")
  bars <- g$layers[[1]]$data
  expect_equal(max(bars$hi), 6)
  expect_equal(sum(bars$height * (bars$hi - bars$lo)), 4 / 6)
  expect_equal(max(g$layers[[3]]$data$z), 6)
  x$control$b <- NULL  # previously saved unbounded fit
  g <- plot(x, plot_type = "ggplot")
  expect_equal(max(g$layers[[1]]$data$hi), 30)
})

test_that("unstable fits warn and withhold misleading Monte Carlo errors", {
  set.seed(135)
  expect_warning(x <- zcurve(c(.4, .8, 1.3, 1.7, 2, 2.1, 2.6, 3, 3.8, 4.2), method = "Bayes",
                     control = list(particles = 32L, sweeps = 1L)), "effective particle families")
  expect_false(x$converged)
  expect_true(all(is.na(x$fit$mcse)))
  expect_output(print(summary(x, model = "mixed")), "compare another seed")
  expect_false(any(grepl("Approximate Monte Carlo SE", capture.output(print(summary(x))))))
  set.seed(9)
  expect_warning(y <- zcurve(c(2.1, 2.5, 3.8, 30), method = "Bayes",
                   control = list(b = Inf, selection = "significant", particles = 32L, sweeps = 1L)),
                 "Extreme scores retained")
  expect_false(y$converged)
  expect_true(all(is.na(y$fit$mcse)))
})

test_that("Bayesian intervals and population summaries coexist with profile intervals", {
  x <- small_bayes(c(.4, 1.3, 1.8, 2.1, 2.2, 2.6, 3, 3.8))
  expect_equal(summary(x, ci = "posterior")$coefficients, summary(x)$coefficients)
  expect_error(summary(x, ci = "profile"), "posterior")
  expect_error(summary(x, ci = "bootstrap"), "posterior")
  expect_equal(EDR(x, model = "mixed")$Estimate,
               summary(x, model = "mixed")$coefficients[["EDR", "Estimate"]])
  expect_equal(ERR(x, conf.level = .80)$l.CI, summary(x, conf.level = .80)$coefficients[["ERR", "l.CI"]])
  expect_equal(included_n(x)$N, 8)
})

test_that("large retained scores do not break the incremental likelihood updates", {
  fit <- function(z, ...) suppressWarnings(zcurve(z, method = "Bayes", control = list(
    b = Inf, prior_all_null = 0, particles = 128, sweeps = 2, ...)))
  set.seed(1)
  expect_true(is.finite(fit(c(2, 2.1, 2.5, 3, 20), selection = "significant")$coefficients[["EDR"]]))
  expect_true(is.finite(fit(rep(10, 5), selection = "counts", n_nonsignificant = 1)$coefficients[["EDR"]]))
})
