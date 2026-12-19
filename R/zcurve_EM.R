.zcurve_EM          <- function(z, lb, ub, control){

  # get starting value z-curves
  if(control$type == 1){
    fit_start <- .zcurve_EM_start_fast_RCpp(x           = z,
                                            K           = control$K,
                                            mu          = control$mu,
                                            sigma       = control$sigma,
                                            mu_alpha    = control$mu_alpha,
                                            mu_max      = control$mu_max,
                                            theta_alpha = control$theta_alpha,
                                            a           = control$a,
                                            b           = control$b,
                                            sig_level   = control$sig_level,
                                            fit_reps    = control$fit_reps,
                                            max_iter    = control$max_iter_start,
                                            criterion   = control$criterion_start)
  }else if(control$type == 2){
    fit_start <- .zcurve_EM_start_RCpp(x           = z,
                                       type        = control$type,
                                       K           = control$K,
                                       mu          = control$mu,
                                       sigma       = control$sigma,
                                       mu_alpha    = control$mu_alpha,
                                       mu_max      = control$mu_max,
                                       theta_alpha = control$theta_alpha,
                                       a           = control$a,
                                       b           = control$b,
                                       sig_level   = control$sig_level,
                                       fit_reps    = control$fit_reps,
                                       max_iter    = control$max_iter_start,
                                       criterion   = control$criterion_start)
  }else if(control$type == 3){
    fit_start <- .zcurve_EMc_start_fast_RCpp(x           = z,
                                             lb          = lb,
                                             ub          = ub,
                                             K           = control$K,
                                             mu          = control$mu,
                                             sigma       = control$sigma,
                                             mu_alpha    = control$mu_alpha,
                                             mu_max      = control$mu_max,
                                             theta_alpha = control$theta_alpha,
                                             a           = control$a,
                                             b           = control$b,
                                             sig_level   = control$sig_level,
                                             fit_reps    = control$fit_reps,
                                             max_iter    = control$max_iter_start,
                                             criterion   = control$criterion_start)
  }

  # fit final z-curve
  if(control$type == 1){
    fit  <- .zcurve_EM_fit_fast_RCpp(x          = z,
                                     mu         = fit_start$mu[which.max(fit_start$Q),],
                                     sigma      = control$sigma,
                                     theta      = fit_start$weights[which.max(fit_start$Q),],
                                     a          = control$a,
                                     b          = control$b,
                                     sig_level  = control$sig_level,
                                     max_iter   = control$max_iter,
                                     criterion  = control$criterion)
  }else if(control$type == 2){
    fit  <- .zcurve_EM_fit_RCpp(x          = z,
                                type       = control$type,
                                mu         = fit_start$mu[which.max(fit_start$Q),],
                                sigma      = control$sigma,
                                theta      = fit_start$weights[which.max(fit_start$Q),],
                                a          = control$a,
                                b          = control$b,
                                sig_level  = control$sig_level,
                                max_iter   = control$max_iter,
                                criterion  = control$criterion)
  }else if(control$type == 3){
    

    fit  <- .zcurve_EMc_fit_fast_RCpp(x          = z,
                                      lb         = lb,
                                      ub         = ub,
                                      mu         = fit_start$mu[which.max(fit_start$Q),],
                                      sigma      = control$sigma,
                                      theta      = fit_start$weights[which.max(fit_start$Q),],
                                      a          = control$a,
                                      b          = control$b,
                                      sig_level  = control$sig_level,
                                      max_iter   = control$max_iter,
                                      criterion  = control$criterion)
  }

  return(
    list(
      "mu"         = fit$mu,
      "weights"    = fit$weights,
      "prop_high"  = fit$prop_high,
      "Q"          = fit$Q,
      "iter"       = fit$iter,
      "iter_start" = fit_start$iter[which.max(fit_start$Q)]
    )
  )

}
.zcurve_EM_boot     <- function(z, lb, ub, control, fit, bootstrap){

  if(control$type == 1){
    fit_boot <- .zcurve_EM_boot_fast_RCpp(x    = z,
                                     mu        = fit$mu,
                                     sigma     = control$sigma,
                                     theta     = fit$weights,
                                     a         = control$a,
                                     b         = control$b,
                                     sig_level = control$sig_level,
                                     bootstrap = bootstrap,
                                     prop_boot = control$bootstrap_prop,
                                     max_iter  = control$max_iter_boot,
                                     criterion = control$criterion_boot
                                     )
  }else if(control$type == 2){
    fit_boot <- .zcurve_EM_boot_RCpp(x         = z,
                                     type      = control$type,
                                     mu        = fit$mu,
                                     sigma     = control$sigma,
                                     theta     = fit$weights,
                                     a         = control$a,
                                     b         = control$b,
                                     sig_level = control$sig_level,
                                     bootstrap = bootstrap,
                                     prop_boot = control$bootstrap_prop,
                                     criterion = control$criterion_boot,
                                     max_iter  = control$max_iter_boot)
  }else if(control$type == 3){
    
    indx <- c(
      if(length(z)  > 0) 1:length(z),
      if(length(lb) > 0) (-length(lb)):-1
    )
    
    
    fit_boot <- .zcurve_EMc_boot_fast_RCpp(x         = z,
                                           lb        = lb,
                                           ub        = ub,
                                           indx      = indx,
                                           mu        = fit$mu,
                                           sigma     = control$sigma,
                                           theta     = fit$weights,
                                           a         = control$a,
                                           b         = control$b,
                                           sig_level = control$sig_level,
                                           bootstrap = bootstrap,
                                           prop_boot = control$bootstrap_prop,
                                           criterion = control$criterion_boot,
                                           max_iter  = control$max_iter_boot)
  }
  return(
    list(
      "mu"        = fit_boot$mu,
      "weights"   = fit_boot$weights,
      "Q"         = fit_boot$Q,
      "prop_high" = fit_boot$prop_high,
      "iter"      = fit_boot$iter
    )
  )

}
.zcurve_EM_boot.par <- function(z, lb, ub, control, fit, bootstrap){
  
  core_load    <- .bootstrap_core_load(bootstrap)
  cores        <- length(core_load)
  initial_seed <- sample(.Machine$integer.max, 1)

  cl <- parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, {library("zcurve")})
  parallel::clusterExport(cl, c("z", "lb", "ub", "control", "fit", "bootstrap", "core_load", "initial_seed"), envir = environment())
  fit_boot <- parallel::parLapplyLB(cl, 1:cores, function(i){
    set.seed(initial_seed + i)
    return(.zcurve_EM_boot(z, lb, ub, control, fit, core_load[i]))
  })

  
  return(
    list(
      "mu"        = do.call(rbind, lapply(fit_boot, function(x) x$mu)),
      "weights"   = do.call(rbind, lapply(fit_boot, function(x) x$weights)),
      "Q"         = do.call(c, lapply(fit_boot, function(x) x$Q)),
      "prop_high" = do.call(c, lapply(fit_boot, function(x) x$prop_high)),
      "iter"      = do.call(c, lapply(fit_boot, function(x) x$iter))
    )
  )
}

#' @name control_EM
#' @title Control settings for the zcurve EM algorithm
#' @description All these settings are passed to the Expectation Maximization
#' fitting algorithm. All unspecified settings are set to the default value.
#' Setting \code{model = "EM"} sets all settings to the default
#' value irrespective of any other setting and fits z-curve as described in
#' \insertCite{zcurve2;textual}{zcurve}
#' 
#' @section Control options:
#' Supply these settings as a named list to the \code{control} argument of
#' [zcurve()].
#' \describe{
#' \item{model}{A type of model to be fitted, defaults to \code{"EM"}
#' for a z-curve with 7 z-scores centered components.}
#'
#' \item{sig_level}{An alpha level of the test statistics, defaults to
#' \code{.05}}
#'
#' \item{a}{A beginning of fitting interval, defaults to
#' \code{qnorm(sig_level/2,lower.tail = F)}}
#'
#' \item{b}{An end of fitting interval, defaults to \code{5}}
#'
#' \item{mu}{Means of the components, defaults to
#' \code{0:6}}
#'
#' \item{sigma}{A standard deviation of the components, defaults to
#' \code{rep(1, length(mu))}}
#'
#' \item{theta_alpha}{A vector of alpha parameters of a Dirichlet distribution
#' for generating random starting values for the weights, defaults to
#' \code{rep(.5, length(mu))}}
#'
#' \item{theta_max}{Upper limits for weights, defaults to
#' \code{rep(1,length(mu))}}
#'
#' \item{criterion}{Tolerance for the fit, default \code{1e-6}. A fit stops
#' when both the change in log-likelihood and the bound on the remaining
#' improvement given by the component scores are below this tolerance, so it
#' does not stop early where the mixture likelihood is nearly flat. The type 2
#' model, which also estimates the component means, checks only the change in
#' log-likelihood.}
#'
#' \item{criterion_start}{A criterion to terminate the starting phase
#' of the EM algorithm, defaults to \code{1e-3}}
#'
#' \item{criterion_boot}{A criterion to terminate the bootstrapping phase
#' of the EM algorithm, defaults to \code{1e-5}}
#'
#' \item{max_iter}{A maximum number of iterations of the EM algorithm
#' (not including the starting iterations) defaults to \code{10000}}
#'
#' \item{max_iter_start}{A maximum number of iterations for the
#' starting phase of EM algorithm, defaults to \code{100}}
#'
#' \item{max_iter_boot}{A maximum number of iterations for the
#' booting phase of EM algorithm, defaults to \code{100}}
#'
#' \item{bootstrap_prop}{A proportion of the sample size to be used for the
#' bootstrapping, defaults to \code{1.0} (i.e., N-out-of-N bootstrap)}
#'
#' \item{fit_reps}{A number of starting fits to get the initial
#' position for the EM algorithm, defaults to \code{100}}
#'
#' \item{estimator}{How ERR and EDR are estimated. \code{"EM"}, the default,
#' uses the fitted mixture. \code{"average"} uses the population average
#' described below. \code{model = "EM"} does not reset this setting or the four
#' that follow.}
#'
#' \item{bank_size}{Number of simulated populations for
#' \code{estimator = "average"}, defaults to \code{500000} (about 0.14 GB,
#' kept in memory for the session). Larger banks make the estimates depend
#' less on the seed.}
#'
#' \item{bank_seed}{Seed for the simulated populations, defaults to
#' \code{101}. The averaging neither uses nor changes the user's random number
#' state. The EM fit and its bootstrap still use it, as for other fits.}
#'
#' \item{ess}{Targeted draws stop when the average rests on at least this many
#' effective populations, defaults to \code{1000}}
#'
#' \item{max_draws}{Largest number of targeted draws, made in batches of 1000,
#' defaults to \code{100000}. A warning is given when the limit is reached with
#' fewer than 100 effective populations.}
#' }
#'
#' @section Population average estimates:
#' The EM estimates are the rates of the single best-fitting mixture, although
#' quite different populations can fit a small set of results almost equally
#' well. \code{estimator = "average"} averages over such populations instead.
#' Each simulated population has one to five effect sizes, with or without true
#' null effects, and is weighted by the cube of its likelihood for the selected
#' z-scores and by a prior that spreads the EDR over its whole range (a
#' Beta(.5, .5) distribution on .05 to 1). Further populations are then drawn around those
#' with the most weight. EDR is averaged on the logit scale and ERR
#' arithmetically, with the same weights. As in the EM fit, results above
#' \code{b} are assumed to have power 1.
#'
#' The fitted mixture is still used for the plotted curve, the component weights
#' and the profile intervals of [summary.zcurve()], which are widened where
#' needed to include the estimate. Bootstrap intervals are not available for
#' these estimates. The estimator requires exact, unclustered results and the
#' default \code{sig_level}, \code{a}, \code{b}, \code{type} and \code{sigma}.
#' Censored results that do not affect the fitted mixture, such as \code{p < .05},
#' are accepted and only counted, and those known to lie above \code{b} count as
#' results above \code{b}.
#'
#' Use exact test statistics rather than rounded p-values where possible.
#' P-values rounded to three decimals bias the EDR upward in both the EM and the
#' population average estimates, and more so in the latter: by 3 and 6 percentage
#' points on average in simulations with 1,000 significant results. Z-scores
#' rounded to two decimals have little effect.
#'
#' @references
#' \insertAllCited{}
#' 
#' @examples # to increase the number of starting fits
#' # and change the means of the mixture components
#' 
#' ctrl <- list(
#'    fit_reps  = 50,
#'    mu = c(0, 1.5, 3, 4.5, 6)
#' )
#' \dontrun{zcurve(OSC.z, method = "EM", control = ctrl)}
#' 
#' @seealso [zcurve()], [control_density]
NULL

.zcurve_EM.control  <- function(control){
  estimator <- control[["estimator"]]
  if(is.null(estimator)) estimator <- "EM"
  if(!identical(estimator, "EM") && !identical(estimator, "average"))
    stop("'estimator' must be \"EM\" or \"average\".", call. = FALSE)
  control <- .zcurve_EM.settings(control)
  control$estimator <- estimator
  control
}

.zcurve_EM.settings <- function(control){
  #if(is.null(control)){
  #  control$sig_level       <- .05
  #  control$a               <- stats::qnorm(control$sig_level/2,lower.tail = F)
  #  control$b               <- 5
  #  control$type            <- 1 # legacy from z-curve with estimated means
  #  control$mu              <- c(0, 1.11, 1.71, 2.21, 2.80, 3.9, 5)
  #  control$sigma           <- rep(1, length(control$mu))
  #  control$K               <- length(control$mu) # legacy from z-curve with estimated means
  #  control$theta_alpha     <- rep(.5, length(control$mu))
  #  control$mu_alpha        <- 2:(control$K+1) # legacy from z-curve with estimated means
  #  control$mu_max          <- control$b + 2   # legacy from z-curve with estimated means
  #  control$criterion       <- 1e-5
  #  control$max_iter        <- 1000
  #  control$criterion_start <- 1e-3
  #  control$max_iter_start  <- 100
  #  control$fit_reps        <- 20
  #  control$model           <- "EM7p"
  #  return(control)
  #}
  if(is.null(control)){
    control$sig_level       <- .05
    control$a               <- stats::qnorm(control$sig_level/2,lower.tail = F)
    control$b               <- 6
    control$type            <- 1
    control$mu              <- 0:6
    control$sigma           <- rep(1, length(control$mu))
    control$K               <- length(control$mu)
    control$theta_alpha     <- rep(.5, length(control$mu))
    control$mu_alpha        <- 2:(control$K+1)
    control$mu_max          <- control$b + 2
    control$criterion       <- 1e-6
    control$max_iter        <- 10000
    control$criterion_boot  <- 1e-5
    control$max_iter_boot   <- 1000
    control$criterion_start <- 1e-3
    control$max_iter_start  <- 100
    control$fit_reps        <- 100
    control$model           <- "EM"
    control$bootstrap_prop  <- 1
    return(control)
  }
  if(!is.null(control[["model"]])){
    if(control$model == "EM"){
      control$sig_level       <- .05
      control$a               <- stats::qnorm(control$sig_level/2,lower.tail = F)
      control$b               <- 6
      control$type            <- 1
      control$mu              <- 0:6
      control$sigma           <- rep(1, length(control$mu))
      control$K               <- length(control$mu)
      control$theta_alpha     <- rep(.5, length(control$mu))
      control$mu_alpha        <- 2:(control$K+1)
      control$mu_max          <- control$b + 2
      control$criterion       <- 1e-6
      control$max_iter        <- 10000
      control$criterion_boot  <- 1e-5
      control$max_iter_boot   <- 1000
      control$criterion_start <- 1e-3
      control$max_iter_start  <- 100
      control$fit_reps        <- 100
      control$model           <- "EM"
      control$bootstrap_prop  <- 1
      return(control)
    }
  }
  if(is.null(control[["sig_level"]])){
    control$sig_level       <- .05
  }
  if(is.null(control[["a"]])){
    control$a               <- stats::qnorm(control$sig_level/2,lower.tail = F)
  }
  if(is.null(control[["b"]])){
    control$b               <- 6
  }
  if(is.null(control[["type"]])){
    control$type            <- 1
  }
  if(is.null(control[["mu"]])){
    control$mu              <- 0:6
  }
  if(is.null(control[["sigma"]])){
    control$sigma           <- rep(1, length(control$mu))
  }
  if(is.null(control[["K"]])){
    control$K               <- ifelse(control$type == 1, length(control$mu), 4)
  }
  if(is.null(control[["theta_alpha"]])){
    control$theta_alpha     <- rep(.5, length(control$mu))
  }
  if(is.null(control[["mu_alpha"]])){
    control$mu_alpha        <- 2:(control$K+1)
  }
  if(is.null(control[["mu_max"]])){
    control$mu_max          <- control$b + 2
  }
  if(is.null(control[["criterion"]])){
    control$criterion       <- 1e-6
  }
  if(is.null(control[["max_iter"]])){
    control$max_iter        <- 10000
  }
  if(is.null(control[["criterion_boot"]])){
    control$criterion_boot  <- 1e-5
  }
  if(is.null(control[["max_iter_boot"]])){
    control$max_iter_boot   <- 1000
  }
  if(is.null(control[["criterion_start"]])){
    control$criterion_start <- 1e-3
  }
  if(is.null(control[["max_iter_start"]])){
    control$max_iter_start  <- 100
  }
  if(is.null(control[["fit_reps"]])){
    control$fit_reps        <- 100
  }
  if(is.null(control[["model"]])){
    control$model           <- NULL
  }
  if (is.null(control[["bootstrap_prop"]])) {
    control$bootstrap_prop  <- 1
  }
  return(control)
}

# The 95% intervals are stored with the fit, other levels are computed on request.
.get_profile_CI <- function(object, conf.level){
  if(!is.null(object$version) && isTRUE(all.equal(conf.level, .95)))
    return(object$profile_CI)
  .zcurve_EM_profile(object, conf.level)
}

# Profile likelihood intervals for EDR and ERR from exact scores, on means 0, 0.25, ..., b
# (or the means set by the user) with unit SDs and the class above b as its own component
# (power 1). Cluster bootstrap fits (zcurve_clustered, method "b") get the article-level
# adjustment below. Returns NULL for other fits (censored or weighted ones among them).
.zcurve_EM_profile <- function(object, conf.level = 0.95){

  if(length(conf.level) != 1 || !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1)
    stop("'conf.level' must be a single number between 0 and 1.", call. = FALSE)

  clustered <- identical(object$method, "EM (bootstrapped)")
  if(!identical(object$method, "EM") && !clustered)
    return(NULL)
  # Older versions stored the data, the fitting range or the target differently.
  if(is.null(object$version))
    stop("This z-curve was fitted with an older version of the package. Refit it to obtain profile ",
         "likelihood intervals, or use summary(..., ci = \"bootstrap\") for the stored bootstrap intervals.", call. = FALSE)

  control <- object$control
  if(control$type != 1 || nrow(object$data_censoring) > 0)
    return(NULL)
  if(!is.null(control$sigma) && any(control$sigma != 1))
    return(NULL)
  # The quarter grid needs a finite upper cutoff, and ERR and EDR are linear in the
  # weights only when the fitting cutoff a is the significance cutoff.
  if(!is.finite(control$b) || !isTRUE(all.equal(control$a, stats::qnorm(control$sig_level/2, lower.tail = FALSE))))
    return(NULL)
  # The truncated density subtracts lower-tail CDFs, which lose the tail above a > 5.
  if(control$a > 5)
    return(NULL)

  # The default means are refined to a quarter grid that contains them, so effects between
  # whole numbers are covered. Means set by the user define the model and are used as they are.
  # The dense Newton solve needs a small grid (b = 14.75 gives 60 means).
  mu <- control$mu
  if(isTRUE(all.equal(mu, 0:6))){
    if(control$b < 6 || control$b > 14.75)
      return(NULL)
    mu <- seq(0, control$b, by = .25)
  }
  if(length(mu) > 60)
    return(NULL)

  # Censored intervals starting at b are known to lie above it.
  x <- object$data
  x[object$tail_at_b] <- Inf

  # Both tails directly: 1 - pnorm() cancels to zero for strict cutoffs.
  power1 <- c(stats::pnorm(control$a - mu, lower.tail = FALSE), 1)  # significant, same sign
  power2 <- power1 + c(stats::pnorm(-control$a - mu), 0)
  coef   <- cbind(EDR = 1 / power2, ERR = (power1^2 + (power2 - power1)^2) / power2)
  if(clustered)
    return(.zcurve_EM_profile_clustered(x, object$data_id, mu, control, coef, conf.level))
  fit    <- .zcurve_EM_profile_RCpp(x = x, mu = mu, a = control$a, b = control$b,
                                    coef = coef, cutoff = stats::qchisq(conf.level, 1),
                                    tol = 1e-6, max_iter = 1000L)
  # 1/EDR is the linear target, so its bounds swap.
  rbind(ERR = c(fit$lower[2], fit$upper[2]),
        EDR = c(1 / fit$upper[1], 1 / fit$lower[1]))
}

# Cluster-robust profile intervals. The likelihood treats results as independent, so the
# profile statistic of a target is approximately S times an F(1, df) variable: S is the
# article-level sandwich design effect along the target (computed on the components with
# positive fitted weight), and df the Bell-McCaffrey degrees of freedom of that sandwich
# under a working model with perfectly correlated results within an article. ERR uses the
# cutoff qf(conf.level, 1, df) * S. EDR uses qchisq(conf.level, 1) * S: its profile statistic
# falls below the chi-square reference in most simulated populations, so that cutoff is
# already conservative and the F correction only widened the interval.
# Neither cutoff goes below qchisq(conf.level, 1), so the interval is never narrower than the
# unclustered one. Articles with offsetting results have nearly equal score totals, S close to
# zero, and the interval would otherwise collapse around the estimate.
.zcurve_EM_profile_clustered <- function(x, id, mu, control, coef, conf.level){

  a   <- control$a
  b   <- control$b
  sig <- x > a
  x   <- x[sig]
  id  <- match(id[sig], unique(id[sig]))
  # Simulations: with one article holding 40% or more of the significant results, worst-case
  # coverage of these intervals fell to 86-92%; below that it stayed near nominal. The warning
  # starts at 10%, which is already unusual for a literature.
  share <- max(tabulate(id)) / length(id)
  if(share >= .1)
    warning(sprintf(paste0("One article contributes %.0f%% of the significant results. ",
                           "Cluster-robust intervals can undercover when a single article dominates."), 100 * share),
            call. = FALSE)
  if(max(id) < 2)
    return(NULL)

  # profile maximum only (no targets)
  fit <- .zcurve_EM_profile_RCpp(x = x, mu = mu, a = a, b = b, coef = coef[, 0, drop = FALSE],
                                 cutoff = stats::qchisq(conf.level, 1), tol = 1e-6, max_iter = 1000L)
  adj <- .profile_cluster_adjustment(x, id, mu, a, b, fit$weights, coef)
  # S at roundoff level (e.g. articles with identical results): the unclustered cutoff applies
  flat <- !is.finite(adj["S", ]) | adj["S", ] <= 1e-8
  # tr(K)^2 / tr(K^2) >= 1 for any K, so a df below 1 or not finite means roundoff in a degenerate K
  # and no usable sandwich: keep the bootstrap
  if(any(!flat & !(is.finite(adj["df", ]) & adj["df", ] >= 1 - 1e-8)))
    return(NULL)
  # targets in the order of coef: EDR, ERR
  unclustered <- stats::qchisq(conf.level, 1)
  cutoff      <- rep(unclustered, 2)
  if(!flat[1]) cutoff[1] <- max(unclustered, unclustered * adj["S", 1])
  if(!flat[2]) cutoff[2] <- max(unclustered, stats::qf(conf.level, 1, max(adj["df", 2], 1)) * adj["S", 2])

  ci <- sapply(1:2, function(j){
    f <- .zcurve_EM_profile_RCpp(x = x, mu = mu, a = a, b = b, coef = coef[, j, drop = FALSE],
                                 cutoff = cutoff[j], tol = 1e-6, max_iter = 1000L)
    c(f$lower, f$upper)
  })
  out <- rbind(ERR = ci[, 2], EDR = 1 / rev(ci[, 1]))
  # Simulations with 10 or 15 articles: EDR coverage was 85% below this limit and 99% above it,
  # and most misses had the true EDR above the interval.
  if(max(id) <= 15 && out["EDR", 2] < .30)
    warning(paste0("Few articles and a low EDR: the EDR interval may be too narrow, ",
                   "and the true EDR may be above its upper limit."), call. = FALSE)
  attr(out, "cluster") <- adj
  out
}

# Design effect S and Bell-McCaffrey df for each column of coef (a linear target in the
# weights w on the means mu plus the class above b), with articles id = 1..G.
.profile_cluster_adjustment <- function(x, id, mu, a, b, w, coef){

  G   <- max(id)
  low <- x <= b
  ll  <- vapply(mu, function(m) .zdist_lpdf(x[low], m, 1, a, b), numeric(sum(low)))
  f   <- matrix(0, length(x), length(w))
  f[low, seq_along(mu)] <- exp(ll - apply(ll, 1, max))  # row scale cancels in the scores
  f[!low, length(w)]    <- 1

  # Scores of the active weights in a basis of directions that keep sum(w) = 1, whitened by
  # the outer-product information so that crossprod(R) is the identity.
  # At a vertex (one positive weight) the active face has no free direction: use all
  # components and do not let the design effect fall below one (see S below).
  active <- which(w > 1e-6)
  vertex <- length(active) < 2
  if(vertex)
    active <- seq_along(w)
  d        <- length(active)
  contrast <- qr.Q(qr(cbind(1, diag(d)[, -d, drop = FALSE])))[, -1, drop = FALSE]
  score    <- (f[, active, drop = FALSE] %*% contrast) / drop(f %*% w)
  e        <- eigen(crossprod(score), symmetric = TRUE)
  keep     <- e$values > max(e$values) * 1e-8
  V        <- sweep(e$vectors[, keep, drop = FALSE], 2, sqrt(e$values[keep]), "/")
  R        <- score %*% V
  R_g      <- rowsum(R, id, reorder = FALSE)

  apply(coef, 2, function(c){
    u   <- drop(R %*% crossprod(V, crossprod(contrast, c[active])))  # influence of each result
    U   <- drop(rowsum(u, id, reorder = FALSE))
    S   <- G / (G - 1) * sum((U - mean(U))^2) / sum(u^2)
    # influences that do not vary across results (e.g. identical scores) leave S as a ratio of roundoff
    if(sum((u - mean(u))^2) <= 1e-10 * sum(u^2))
      S <- 0
    if(vertex && S > 1e-8)  # leave a roundoff-level S for the caller to reject
      S <- max(S, 1)
    c(S = S, df = .bell_mccaffrey_df(U, rowsum(u * R, id, reorder = FALSE), R_g))
  })
}

# Satterthwaite df tr(K)^2 / tr(K^2) of K = C M M' C, where M = diag(U) - A t(R_g) and C
# centres over articles. Up to 500 articles K is formed directly; beyond that, K is a diagonal plus a low-rank matrix, which avoids G x G products.
.bell_mccaffrey_df <- function(U, A, R_g, dense = length(U) <= 500){
  G  <- length(U)
  if(dense){
    # direct form: numerically stable; the low-rank expansion below can cancel when scores are tightly concentrated
    BZ <- diag(U, G) - A %*% t(R_g)
    K  <- tcrossprod(sweep(BZ, 2, colMeans(BZ)))
    return(sum(diag(K))^2 / sum(K^2))
  }
  d  <- U^2
  # M M' = diag(d) + P0 Q0'
  P0 <- cbind(-U * R_g, -A, A %*% crossprod(R_g))
  Q0 <- cbind(A, U * R_g, A)
  centre <- function(X) sweep(X, 2, colMeans(X))
  # C diag(d) C = diag(d) - d 1'/G - 1 d'/G + sum(d)/G^2 1 1'
  one <- rep(1, G)
  P  <- cbind(d, one, one * sum(d) / G^2, centre(P0))
  Q  <- cbind(-one / G, -d / G, one, centre(Q0))
  trK  <- sum(d) + sum(P * Q)
  trK2 <- sum(d^2) + 2 * sum(d * rowSums(P * Q)) + sum(crossprod(P) * crossprod(Q))
  trK^2 / trK2
}
