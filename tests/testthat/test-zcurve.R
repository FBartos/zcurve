context("z-curve")
skip_on_cran()

# EM fits converge in a few steps, so the last iteration count, and the seventh digit,
# depend on platform roundoff. Compare printed output without them.
stable_output <- function(...) {
  out <- capture_output_lines(...)
  out <- sub("converged in [0-9]+ \\+ [0-9]+ iterations", "converged in N + N iterations", out)
  gsub("([0-9]\\.[0-9]{6})[0-9]", "\\1", out)
}

test_that("z-curve EM can be fitted and reproduces OSC results", {

  # set seed for reproducibility 
  set.seed(666)
  
  # fit the EM method
  fit.EM  <- suppressWarnings(zcurve(OSC.z))

  # print
  expect_equal(
    stable_output(print(fit.EM), print = TRUE, width = 150),
    c("Call:"               ,
      "zcurve(z = OSC.z)"   ,
      ""                    , 
      "Estimates:"          , 
      "      ERR       EDR ",
      "0.618245 0.387005 "    
    ))
  
  # basic summary: profile likelihood intervals by default
  expect_equal(
    stable_output(summary(fit.EM), print = TRUE, width = 150),
    c("Call:"                                                                                   ,
      "zcurve(z = OSC.z)"                                                                       ,
      ""                                                                                        ,
      "model: EM via EM"                                                                        ,
      ""                                                                                        ,
      "    Estimate  l.CI  u.CI"                                                                ,
      "ERR    0.618 0.466 0.754"                                                                ,
      "EDR    0.387 0.114 0.742"                                                                ,
      ""                                                                                        ,
      "Model converged in N + N iterations"                                                  ,
      "z-values: 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).",
      "Q = -95.21, 95% CI[-105.68, -79.58]",
      "ERR and EDR 95% CIs: profile likelihood."
    ))

  # adjusted bootstrap intervals on request
  expect_equal(
    stable_output(summary(fit.EM, ci = "bootstrap"), print = TRUE, width = 150),
    c("Call:"                                                                                   ,
      "zcurve(z = OSC.z)"                                                                       ,
      ""                                                                                        ,
      "model: EM via EM"                                                                        ,
      ""                                                                                        ,
      "    Estimate  l.CI  u.CI"                                                                ,
      "ERR    0.618 0.441 0.742"                                                                ,
      "EDR    0.387 0.072 0.703"                                                                ,
      ""                                                                                        ,
      "Model converged in N + N iterations"                                                  ,
      "z-values: 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).",
      "Q = -95.21, 95% CI[-105.68, -79.58]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
    
  # additional summary
  expect_equal(
    stable_output(summary(fit.EM, all = TRUE), print = TRUE, width = 150),
    c("Call:"                                                                                   ,
      "zcurve(z = OSC.z)"                                                                       ,
      ""                                                                                        ,
      "model: EM via EM"                                                                        ,
      ""                                                                                        ,
      "              Estimate  l.CI  u.CI"                                                      ,
      "ERR              0.618 0.466 0.754"                                                      ,
      "EDR              0.387 0.114 0.742"                                                      ,
      "Soric FDR        0.083 0.018 0.411"                                                      ,
      "File Drawer R    1.584 0.348 7.810"                                                      ,
      "Expected N         220   115   749"                                                      ,
      "Missing N          130    25   659"                                                      ,
      ""                                                                                        ,
      "Model converged in N + N iterations"                                                  ,
      "z-values: 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).",
      "Q = -95.21, 95% CI[-105.68, -79.58]",
      "ERR and EDR 95% CIs: profile likelihood."
    ))
  
  # plot: the converged fit stops at a 1e-6 score bound, so the last plotted
  # digit can differ between platforms and -O0 coverage builds; compare on Linux
  skip_on_os(c("mac", "windows"))
  skip_on_covr()
  vdiffr::expect_doppelganger("z-curve EM", function()plot(fit.EM, main = "OSC (with EM)", annotation = TRUE, CI = TRUE))
  vdiffr::expect_doppelganger("z-curve EM (ggplot)", suppressWarnings(plot(fit.EM, main = "OSC (with EM)", annotation = TRUE, CI = TRUE, plot_type = "ggplot")))

})
test_that("z-curve KD2 can be fitted and reproduces OSC results", {

  # set seed for reproducibility 
  set.seed(666)
  skip_on_os("mac")
  
  # fit the EM method
  fit.KD2 <- suppressWarnings(zcurve(OSC.z, method = "density", bootstrap = 10))

  # Round fitted results to remove small numerical differences across platforms
  # and R versions (KD2 relies on stats::density() and nlminb()).
  fit.KD2$coefficients <- round(fit.KD2$coefficients, 3)
  fit.KD2$fit$weights <- round(fit.KD2$fit$weights, 3)
  
  # print
  expect_equal(
    stable_output(print(fit.KD2), print = TRUE, width = 150),
    c("Call:"                                                  ,
      "zcurve(z = OSC.z, method = \"density\", bootstrap = 10)",
      ""                                                       ,
      "Estimates:"                                             ,
      "  ERR   EDR "                                             ,
      "0.613 0.506 "
    ))
  
  # basic summary
  expect_equal(
    stable_output(summary(fit.KD2), print = TRUE, width = 150),
    c("Call:"                                                                                   ,
      "zcurve(z = OSC.z, method = \"density\", bootstrap = 10)"                                 ,
      ""                                                                                        ,
      "model: KD2 via density"                                                                  ,
      ""                                                                                        ,
      "    Estimate  l.CI  u.CI"                                                                ,
      "ERR    0.613 0.495 0.745"                                                                ,
      "EDR    0.506 0.141 0.714"                                                                ,
      ""                                                                                        ,
      "Model converged in 46 iterations"                                                        ,
      "z-values: 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).",
      "RMSE = 0.11, 95% CI[0.09, 0.19]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
  
  # plot
  vdiffr::expect_doppelganger("z-curve KD2", function()plot(fit.KD2))
  vdiffr::expect_doppelganger("z-curve KD2 (ggplot)", plot(fit.KD2, plot_type = "ggplot"))
  
})
test_that("z-curve EM censoring works", {
  
  set.seed(1)
  z    <- runif(100, 2, 7)
  z.lb <- runif(100, 2, 7)
  z.ub <- z.lb + runif(100, 0, 1)
  
  # mixed censored / normal fit
  fit.mixed  <- suppressWarnings(zcurve(z = z, z.lb = z.lb, z.ub = z.ub))
  
  # summary
  expect_equal(
    stable_output(summary(fit.mixed), print = TRUE, width = 150),
    c("Call:"                                                                                      ,
      "zcurve(z = z, z.lb = z.lb, z.ub = z.ub)"                                                    ,
      ""                                                                                           ,
      "model: EM via EM"                                                                           ,
      ""                                                                                           ,
      "    Estimate  l.CI  u.CI"                                                                   ,
      "ERR    0.962 0.904 1.000"                                                                   ,
      "EDR    0.959 0.694 1.000"                                                                   ,
      ""                                                                                           ,
      "Model converged in N + N iterations"                                                     ,
      "z-values: 200 supplied, 200 significant (ODR = 1.00, 95% CI [0.98, 1.00]).",
      "Q = -406.57, 95% CI[-426.60, -385.03]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
  
  # plot
  vdiffr::expect_doppelganger("z-curve mixed EM", function()plot(fit.mixed, CI = TRUE))
  vdiffr::expect_doppelganger("z-curve mixed EM (ggplot)", plot(fit.mixed, CI = TRUE, plot_type = "ggplot"))
  
  
  # censoring only
  fit.cens  <- suppressWarnings(zcurve(z.lb = z.lb, z.ub = z.ub))
  
  # summary
  expect_equal(
    stable_output(summary(fit.cens), print = TRUE, width = 150),
    c("Call:"                                                                                    ,
      "zcurve(z.lb = z.lb, z.ub = z.ub)"                                                         ,
      ""                                                                                         ,
      "model: EM via EM"                                                                         ,
      ""                                                                                         ,
      "    Estimate  l.CI  u.CI"                                                                 ,
      "ERR    0.972 0.903 1.000"                                                                 ,
      "EDR    0.969 0.857 1.000"                                                                 ,
      ""                                                                                         ,
      "Model converged in N + N iterations"                                                    ,
      "z-values: 100 supplied, 100 significant (ODR = 1.00, 95% CI [0.95, 1.00]).",
      "Q = -246.77, 95% CI[-263.73, -226.42]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
  
  # plot
  vdiffr::expect_doppelganger("z-curve cens EM", function()plot(fit.cens, CI = TRUE))
  vdiffr::expect_doppelganger("z-curve cens EM (ggplot)", plot(fit.cens, CI = TRUE, plot_type = "ggplot"))
})
test_that("z-curve clustered works", {
  
  set.seed(1)
  z    <- abs(c(rnorm(300, 3, 1), rnorm(200, 1, 1)))
  id   <- sample(500, 500, TRUE)
  
  # rounded
  data <- paste0("z = ",round(z, 2))
  data <- zcurve_data(data, id)
  fitb <- suppressWarnings(zcurve_clustered(data = data, method = "b", bootstrap = 20))
  fitw <- suppressWarnings(zcurve_clustered(data = data, method = "w", bootstrap = 20))
  
  expect_equal(
    stable_output(summary(fitb), print = TRUE, width = 150),
    c("Call:"                                                                                                ,
      "zcurve_clustered(data = data, method = \"b\", bootstrap = 20)"                                        ,
      ""                                                                                                     ,
      "model: EM via EM (bootstrapped)"                                                                      ,
      ""                                                                                                     ,
      "    Estimate  l.CI  u.CI"                                                                             ,
      "ERR    0.787 0.687 0.845"                                                                             ,
      "EDR    0.757 0.531 0.844"                                                                             ,
      ""                                                                                                     ,
      "Model converged in N + N iterations"                                                                  ,
      "Test results: 500 supplied, 300 significant (ODR = 0.60, 95% CI [0.56, 0.64]).",
      "Q = -372.67, 95% CI[-407.01, -333.93]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
  
  expect_equal(
    stable_output(summary(fitw), print = TRUE, width = 150),
    c("Call:"                                                                                                ,
      "zcurve_clustered(data = data, method = \"w\", bootstrap = 20)"                                        ,
      ""                                                                                                     ,
      "model: EM via EM (weighted)"                                                                          ,
      ""                                                                                                     ,
      "    Estimate  l.CI  u.CI"                                                                             ,
      "ERR    0.766 0.655 0.870"                                                                             ,
      "EDR    0.730 0.393 0.882"                                                                             ,
      ""                                                                                                     ,
      "Model converged in N + N iterations"                                                               ,
      "Test results: 500 supplied, 300 significant (ODR = 0.60, 95% CI [0.56, 0.64]).",
      "Q = -236.38, 95% CI[-264.88, -224.62]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
  
  vdiffr::expect_doppelganger("z-curve clustered rounded", function(){
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mfrow = oldpar[["mfrow"]]))
    par(mfrow = c(1, 2))
    plot(fitb)
    plot(fitw)
  })

    
  # precise
  data <- paste0("z = ",z)
  data <- zcurve_data(data, id)
  fitb <- suppressWarnings(zcurve_clustered(data = data, method = "b", bootstrap = 20))
  fitw <- suppressWarnings(zcurve_clustered(data = data, method = "w", bootstrap = 20))
  
  expect_equal(
    stable_output(summary(fitb), print = TRUE, width = 150),
    c("Call:"                                                                                                ,
      "zcurve_clustered(data = data, method = \"b\", bootstrap = 20)"                                        ,
      ""                                                                                                     ,
      "model: EM via EM (bootstrapped)"                                                                      ,
      ""                                                                                                     ,
      "    Estimate  l.CI  u.CI"                                                                             ,
      "ERR    0.788 0.720 0.846"                                                                             ,
      "EDR    0.758 0.356 0.844"                                                                             ,
      ""                                                                                                     ,
      "Model converged in N + N iterations"                                                               ,
      "Test results: 500 supplied, 299 significant (ODR = 0.60, 95% CI [0.55, 0.64]).",
      "Q = -321.87, 95% CI[-350.26, -300.19]",
      "ERR and EDR 95% CIs: cluster-robust profile likelihood."
    ))
  
  expect_equal(
    stable_output(summary(fitw), print = TRUE, width = 150),
    c("Call:"                                                                                                ,
      "zcurve_clustered(data = data, method = \"w\", bootstrap = 20)"                                        ,
      ""                                                                                                     ,
      "model: EM via EM (weighted)"                                                                          ,
      ""                                                                                                     ,
      "    Estimate  l.CI  u.CI"                                                                             ,
      "ERR    0.766 0.684 0.827"                                                                             ,
      "EDR    0.730 0.603 0.819"                                                                             ,
      ""                                                                                                     ,
      "Model converged in N + N iterations"                                                               ,
      "Test results: 500 supplied, 299 significant (ODR = 0.60, 95% CI [0.55, 0.64]).",
      "Q = -199.94, 95% CI[-218.65, -184.41]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
  
  vdiffr::expect_doppelganger("z-curve clustered precise", function(){
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mfrow = oldpar[["mfrow"]]))
    par(mfrow = c(1, 2))
    plot(fitb)
    plot(fitw)
  })
  
  
  # mixed
  data <- paste0("z = ",c(round(z[1:100], 1), round(z[101:200], 2), z[201:500]))
  data <- zcurve_data(data, id)
  fitb <- suppressWarnings(zcurve_clustered(data = data, method = "b", bootstrap = 20))
  fitw <- suppressWarnings(zcurve_clustered(data = data, method = "w", bootstrap = 20))
  
  expect_equal(
    stable_output(summary(fitb), print = TRUE, width = 150),
    c("Call:"                                                                                                ,
      "zcurve_clustered(data = data, method = \"b\", bootstrap = 20)"                                        ,
      ""                                                                                                     ,
      "model: EM via EM (bootstrapped)"                                                                      ,
      ""                                                                                                     ,
      "    Estimate  l.CI  u.CI"                                                                             ,
      "ERR    0.788 0.710 0.873"                                                                             ,
      "EDR    0.758 0.650 0.862"                                                                             ,
      ""                                                                                                     ,
      "Model converged in N + N iterations"                                                               ,
      "Test results: 500 supplied, 300 significant (ODR = 0.60, 95% CI [0.56, 0.64]).",
      "Q = -520.30, 95% CI[-555.41, -477.13]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
  
  expect_equal(
    stable_output(summary(fitw), print = TRUE, width = 150),
    c("Call:"                                                                                                ,
      "zcurve_clustered(data = data, method = \"w\", bootstrap = 20)"                                        ,
      ""                                                                                                     ,
      "model: EM via EM (weighted)"                                                                          ,
      ""                                                                                                     ,
      "    Estimate  l.CI  u.CI"                                                                             ,
      "ERR    0.768 0.657 0.831"                                                                             ,
      "EDR    0.732 0.595 0.825"                                                                             ,
      ""                                                                                                     ,
      "Model converged in N + N iterations"                                                               ,
      "Test results: 500 supplied, 300 significant (ODR = 0.60, 95% CI [0.56, 0.64]).",
      "Q = -319.69, 95% CI[-348.61, -292.23]",
      "ERR and EDR 95% CIs: bootstrap."
    ))
  
  vdiffr::expect_doppelganger("z-curve clustered mixed", function(){
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mfrow = oldpar[["mfrow"]]))
    par(mfrow = c(1, 2))
    plot(fitb)
    plot(fitw)
  })
  
  vdiffr::expect_doppelganger("z-curve clustered mixed (ggplot-1)", plot(fitb, plot_type = "ggplot"))
  vdiffr::expect_doppelganger("z-curve clustered mixed (ggplot-2)", plot(fitw, plot_type = "ggplot"))
})
