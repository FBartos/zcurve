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
#' }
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
# (power 1). Returns NULL when the fit is not an unclustered exact-score fixed-means EM fit.
.zcurve_EM_profile <- function(object, conf.level = 0.95){

  if(length(conf.level) != 1 || !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1)
    stop("'conf.level' must be a single number between 0 and 1.", call. = FALSE)

  if(!identical(object$method, "EM"))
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
  fit    <- .zcurve_EM_profile_RCpp(x = x, mu = mu, a = control$a, b = control$b,
                                    coef = coef, cutoff = stats::qchisq(conf.level, 1),
                                    tol = 1e-6, max_iter = 1000L)
  # 1/EDR is the linear target, so its bounds swap.
  rbind(ERR = c(fit$lower[2], fit$upper[2]),
        EDR = c(1 / fit$upper[1], 1 / fit$lower[1]))
}
