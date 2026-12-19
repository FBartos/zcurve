#' @title Fit a z-curve
#' 
#' @description \code{zcurve} is used to fit z-curve models. The function
#' takes input of z-statistics or two-sided p-values and returns object of
#' class \code{"zcurve"} that can be further interrogated by summary and plot
#' function. It default to EM model, but different version of z-curves can
#' be specified using the \code{method} and \code{control} arguments. See
#' 'Examples' and 'Details' for more information.
#' 
#' @param z a vector of z-scores.
#' @param p a vector of two-sided p-values, internally transformed to 
#' z-scores.
#' @param data an object created with [zcurve_data()] function.
#' @param z.lb a vector with start of censoring intervals of censored z-scores.
#' @param z.ub a vector with end of censoring intervals of censored z-scores.
#' @param p.lb a vector with start of censoring intervals of censored two-sided p-values.
#' @param p.ub a vector with end of censoring intervals of censored two-sided p-values.
#' @param method the method to be used for fitting. Possible options are
#' Expectation Maximization \code{"EM"} (default), \code{"density"}, and
#' Bayesian selection modeling \code{"Bayes"}. See [control_Bayes].
#' @param bootstrap the number of bootstraps for estimating CI. To skip
#' bootstrap specify \code{FALSE}. Bayesian fits use posterior intervals
#' and skip the bootstrap by default.
#' @param parallel  whether the bootstrap should be performed in parallel.
#' Defaults to \code{FALSE}. The implementation is not completely stable
#' and might cause a connection error.
#' @param control additional options for the fitting algorithm more details in
#' [control_EM], [control_density] or [control_Bayes].
#'
#' @details The function returns the EM method by default and changing 
#' \code{method = "density"} gives the KD2 version of z-curve as outlined in
#' \insertCite{zcurve2;textual}{zcurve}. For the original z-curve 
#' \insertCite{zcurve1}{zcurve}, referred to as KD1, specify 
#'  \code{'control = "density", control = list(model = "KD1")'}. Specifying 
#'  the lower and upper bounds of z-scores or p-values will fit the censored 
#'  version of z-curve described in \insertCite{zcurve3}{zcurve}.
#'
#' The EM fit combines the mixture on the fitting interval with the probability
#' of exceeding its upper bound \code{b}. An open-ended report contributes its
#' in-range probability plus the entire upper-tail probability. A report covering
#' the whole selected range counts toward the descriptive totals and provides no
#' information for estimating the mixture. A finite interval crossing \code{b}
#' is split in proportion to its width on either side on the absolute z scale.
#' This local uniformity approximation assigns half of a rounded observation
#' centered at \code{b} to each side. Its two contributions stay together in
#' bootstrap samples. The reported EM objective includes the tail probability.
#'  
#' @references
#' \insertAllCited{}
#'
#' @return The fitted z-curve object
#' @export zcurve
#'
#' @examples
#' # load data from OSC 2015 reproducibility project
#' OSC.z
#'
#' # fit an EM z-curve (with disabled bootstrap due to examples times limits)
#' m.EM <- zcurve(OSC.z, method = "EM", bootstrap = FALSE)
#' # a version with 1000 boostraped samples would looked like:
#' \donttest{m.EM <- zcurve(OSC.z, method = "EM", bootstrap = 1000)}
#' 
#' # or KD2 z-curve (use larger bootstrap for real inference)
#' m.D <- zcurve(OSC.z, method = "density", bootstrap = FALSE)
#'
#' # inspect the results
#' summary(m.EM)
#' summary(m.D)
#' # see '?summary.zcurve' for more output options
#' 
#' # plot the results
#' plot(m.EM)
#' plot(m.D)
#' # see '?plot.zcurve' for more plotting options
#'
#' # to specify more options, set the control arguments
#' # ei. increase the maximum number of iterations and change alpha level
#' ctr1 <- list(
#'   "max_iter" = 9999,
#'   "alpha"    = .10
#'   )
#' \dontrun{m1.EM <- zcurve(OSC.z, method = "EM", bootstrap = FALSE, control = ctr1)}
#' # see '?control_EM' and '?control_density' for more information about different
#' # z-curves specifications
#' @seealso [summary.zcurve()], [plot.zcurve()], [control_EM], [control_density]
zcurve       <- function(z, z.lb, z.ub, p, p.lb, p.ub, data, method = "EM", bootstrap = 1000, parallel = FALSE, control = NULL){
  
  if(!method %in% c("EM", "density", "Bayes"))
    stop("Wrong method, select a supported option")

  if(method == "Bayes"){
    if(!missing(bootstrap) && !identical(bootstrap, FALSE) && !isTRUE(bootstrap == 0))
      stop("Bayesian fits use posterior intervals. Omit 'bootstrap' or set it to FALSE.", call. = FALSE)
    if(!identical(parallel, FALSE))
      stop("'parallel' applies only to the bootstrap.", call. = FALSE)
    if(!missing(data) && (!missing(z) || !missing(p) || !missing(z.lb) ||
                          !missing(z.ub) || !missing(p.lb) || !missing(p.ub)))
      stop("Supply 'data' or individual Bayesian inputs, not both.", call. = FALSE)
    if((!missing(p) && anyNA(p)) || (!missing(p.lb) && anyNA(p.lb)) ||
       (!missing(p.ub) && anyNA(p.ub)))
      stop("Bayesian fits require non-missing p-values and bounds.", call. = FALSE)
  }
  
  # set bootstrap
  if(!is.numeric(bootstrap)){
    bootstrap <- FALSE
  }else if(bootstrap <= 0){
    bootstrap <- FALSE
  }
  
  if(missing(data)){
    # check input
    input_type <- NULL
    if((!missing(z.lb) & missing(z.ub)) | (!missing(z.ub) & missing(z.lb)))
      stop("Both lower and upper bound for z-scores needs to be supplied.")
    if((!missing(p.lb) & missing(p.ub)) | (!missing(p.ub) & missing(p.lb)))
      stop("Both lower and upper bound for p-values needs to be supplied.")
    if(missing(z) & missing(p) & missing(z.lb) & missing(p.lb))
      stop("No data input")
    if(!missing(z)){
      if(length(z) == 0)
        stop("An empty input was passed as z-scores.")
      if(!is.numeric(z))
        stop("Wrong z-scores input: Data are not nummeric.")
      if(!is.vector(z))
        stop("Wrong z-scores input: Data are not a vector.")
      if(method != "Bayes" && all(z <= 1 & z >= 0))
        stop("It looks like you are entering p-values rather than z-scores. To use p-values, explicitly name your argument 'zcurve(p = [vector of p-values])'.")
    }
    if(!missing(p)){
      if(length(p) == 0)
        stop("An empty input was passed as p-values.")
      if(!is.numeric(p))
        stop("Wrong p-values input: Data are not nummeric.")
      if(!is.vector(p))
        stop("Wrong p-values input: Data are not a vector.") 
    }
    if(!missing(z) || !missing(z.lb)) input_type <- c(input_type, "z")
    if(!missing(p) || !missing(p.lb)) input_type <- c(input_type, "p")
  }else if(inherits(data, "zcurve_data")){
    input_type <- "zcurve-data"
  }else{
    stop("The 'data' input must be created by the `zcurve_data()` function. See `?zcurve_data()` for more information.")
  }
  
  # create results object
  object            <- NULL
  object$call       <- match.call()
  object$method     <- method
  object$input_type <- input_type
  
  # create control
  if(method == "EM"){
    control <- .zcurve_EM.control(control)
  }else if(method == "density"){
    control <- .zcurve_density.control(control)
  }else if(method == "Bayes"){
    control <- .zcurve_Bayes.control(control)
  }
  
  # significance cutoff for counting significant results (independent of the fitting range)
  z_sig <- stats::qnorm(control$sig_level/2, lower.tail = FALSE)
  
  ### prepare data
  if(missing(data)){
    
    # get point estimates on the same scale
    if(!missing(z)){
      z <- abs(z)
    }else{
      z <- numeric()   
    }
    if(!missing(p)){
      z <- c(z, .p_to_z(p))
    }
    # get censoring on the same scale
    if(!missing(z.lb)){
      lb          <- abs(z.lb)
      ub          <- abs(z.ub)
    }else{
      lb          <- NULL
      ub          <- NULL
    }
    if(!missing(p.lb)){
      lb          <- c(lb, .p_to_z(p.ub))
      ub          <- c(ub, .p_to_z(p.lb))
    }
    
    # get the total number of observations before removal for fitting purposes
    N_obs <- length(z) + length(lb)
    N_sig <- sum(.snap_z_cutoff(z, z_sig) >= z_sig) + sum(.snap_z_cutoff(lb, z_sig) >= z_sig)
    
  }else{
    z  <- .p_to_z(data$precise$p)
    bounds <- .censored_z_bounds(data$censored)
    lb <- bounds$lb
    ub <- bounds$ub
    N_obs <- length(z) + length(lb)
    N_sig <- sum(.snap_z_cutoff(z, z_sig) >= z_sig) +
      sum(.snap_z_cutoff(bounds$reported, z_sig) >= z_sig)
  }

  if(method == "Bayes"){
    if(!missing(data) && anyDuplicated(c(data$precise$id, data$censored$id)))
      stop("Bayesian z-curve requires independent tests. Repeated cluster IDs are unsupported.", call. = FALSE)
    return(.zcurve_Bayes(object, z, lb, ub, control))
  }

  prepared <- .prepare_censoring(z, lb, ub, control)
  object$data <- prepared$z
  object$tail_at_b <- prepared$tail_at_b
  # These rows have already contributed to the descriptive counts. Omitting
  # likelihood-one rows also makes exact-only starts and bootstraps invariant.
  object$data_censoring <- prepared$intervals[prepared$informative, , drop = FALSE]
  if(nrow(object$data_censoring)){
    if(method == "density") stop("Censoring is not available for the density algorithm.")
    if(control$type == 2) stop("Censored EM requires fixed component means.")
    control$type <- 3
  }
  object$control <- control
  object$N_obs <- N_obs
  object$N_sig <- N_sig
  if(method == "EM") object$N_used <- sum(prepared$z > control$a) + sum(prepared$informative)
  .check_fitting_sample(prepared, control, N_obs, N_sig)
  # use appropriate algorithm
  if(method == "EM"){
    fit <- .zcurve_EM(z = prepared$fit_z, lb = object$data_censoring$lb, ub = object$data_censoring$ub, control = control)
  }else if(method == "density"){
    fit <- .zcurve_density(z = prepared$fit_z, control = control)
  }
  object$fit <- fit
  
  if (object$N_sig < 300) {
    warning("The z-curve method is meant for large samples of test statistics. It might produce undercoverage and biased estimates of EDR in small sample sizes.", call. = FALSE, immediate. = TRUE)
  }
  if (method == "EM" && .has_in_range_mass(object) && any(fit$weights > .90)) {
    warning("The z-curve method placed > 90% of weight into a single component. The high weight concentration might be indicative of unreliable EDR estimates (e.g., the model is unable to estimate components of low power).", call. = FALSE, immediate. = TRUE)
  }

  
  # check convergence
  if(method == "EM"){
    object$converged <- ifelse(fit$iter < control$max_iter, TRUE, FALSE)
  }else if(method == "density"){
    object$converged <- fit$converged
    if(fit$message == "singular convergence (7)")
      object$converged <- TRUE
    if(fit$message == "both X-convergence and relative convergence (5)")
      object$converged <- TRUE
  }
  if(object$converged == FALSE)
    warning("Model did not converge.")
  
  
  # do bootstrap
  if(bootstrap != FALSE){
    # use apropriate algorithm
    if(method == "EM"){
      if(parallel){
        fit_boot <- .zcurve_EM_boot.par(z = prepared$fit_z, lb = object$data_censoring$lb, ub = object$data_censoring$ub, control = control, fit = fit, bootstrap = bootstrap)
      }else{
        fit_boot <- .zcurve_EM_boot(z = prepared$fit_z, lb = object$data_censoring$lb, ub = object$data_censoring$ub, control = control, fit = fit, bootstrap = bootstrap)
      }
    }else if(method == "density"){
      if(parallel){
        fit_boot <- .zcurve_density_boot.par(z = prepared$fit_z, control = control, bootstrap = bootstrap)
      }else{
        fit_boot <- .zcurve_density_boot(z = prepared$fit_z, control = control, bootstrap = bootstrap)
      }
    }
    limit <- if(any(is.infinite(object$data_censoring$ub))) control$max_iter_boot else Inf
    object$boot <- if(method == "EM") .check_bootstrap_draws(fit_boot, limit) else fit_boot
  }
  
  
  # estimates
  object$coefficients <- .get_estimates(mu = fit$mu, weights = fit$weights, prop_high = fit$prop_high, sig_level = control$sig_level, a = control$a)
  
  
  # boot estimates
  if(!is.null(object$boot)){
    object$coefficients_boot <- data.frame(t(sapply(1:bootstrap, function(i){
      .get_estimates(mu = fit_boot$mu[i,], weights = fit_boot$weights[i,], prop_high = fit_boot$prop_high[i], sig_level = control$sig_level, a = control$a)
    })))
  }
  
  
  if(method == "EM") object <- .drop_undefined_weights(object)
  
  # fits without a version predate the stored profile intervals
  object$version    <- unname(getNamespaceVersion("zcurve"))
  object$profile_CI <- .zcurve_EM_profile(object)
  
  class(object) <- "zcurve"
  return(object)
}

# The weights are conditional on Z <= b. Without estimated mass there (less than a
# millionth of a result, which the likelihood cannot tell from zero) they are
# undefined, and the fitter hands back its random starting values or roundoff.
.has_in_range_mass <- function(object) object$N_used * (1 - object$fit$prop_high) > 1e-6

.drop_undefined_weights <- function(object){
  if(.has_in_range_mass(object)) return(object)
  warning("The fit places all probability above the upper fitting bound, so the component weights are undefined and reported as NA. ERR and EDR equal 1 only because results above the bound are assumed to have power 1.",
          call. = FALSE)
  object$fit$weights[] <- NA_real_
  if(!is.null(object$boot)) object$boot$weights[] <- NA_real_
  object
}

.snap_z_cutoff <- function(x, cutoff){
  # qnorm(.975) and qnorm(.025, lower.tail = FALSE) differ by one ulp.
  # Similarly a z -> p -> z round trip can put an exact six above the cutoff.
  if(is.finite(cutoff)){
    near <- abs(x - cutoff) <= 4 * .Machine$double.eps * max(1, abs(cutoff))
    x[near] <- cutoff
  }
  x
}

# Preserve both bounds through the fit and bootstrap. In particular, clipping
# Inf to b makes a significance-only report falsely exclude the entire tail.
.prepare_censoring <- function(z, lb, ub, control, z_id = NULL, b_id = NULL){
  if(length(lb) != length(ub) || anyNA(lb) || anyNA(ub) || any(lb >= ub))
    stop("Censoring intervals require paired lower and upper bounds with lower < upper.", call. = FALSE)
  for(cutoff in c(control$a, control$b)){
    z <- .snap_z_cutoff(z, cutoff)
    l <- .snap_z_cutoff(lb, cutoff)
    u <- .snap_z_cutoff(ub, cutoff)
    # Preserve the width of genuinely narrow intervals straddling a cutoff.
    keep_width <- l < u
    lb[keep_width] <- l[keep_width]
    ub[keep_width] <- u[keep_width]
  }
  below <- lb < control$a
  straddles <- below & ub > control$a
  if(any(straddles))
    warning(sum(straddles), " censored results excluded because their interval straddles the lower fitting bound.", call. = FALSE)
  high <- lb >= control$b
  # A continuous interval beginning exactly at b is wholly high, whereas an
  # exact z = b is an in-range point. Inf represents known membership only.
  tail_at_b <- length(z) + which(lb[high] == control$b)
  z <- c(z, lb[high])
  fit_z <- z
  fit_z[tail_at_b] <- Inf
  keep <- !below & !high
  intervals <- data.frame(lb = as.numeric(lb[keep]), ub = as.numeric(ub[keep]))
  if(!is.null(b_id)) intervals$id <- b_id[keep]
  list(z = z, fit_z = fit_z, tail_at_b = tail_at_b, z_id = c(z_id, b_id[high]), intervals = intervals,
       informative = !(intervals$lb == control$a & is.infinite(intervals$ub)))
}

.check_fitting_sample <- function(prepared, control, N_obs, N_sig){
  n <- sum(prepared$fit_z > control$a & prepared$fit_z <= control$b) + sum(prepared$informative)
  if(!n && any(!prepared$informative) && !any(prepared$z > control$a))
    stop(sprintf("%d supplied, %d significant. No informative selected results; ERR and EDR cannot be estimated.",
                 N_obs, N_sig), call. = FALSE)
  if(n < 10)
    stop("There must be at least 10 informative z-scores in the fitting range but a much larger number is recommended.", call. = FALSE)
  if(!any(prepared$fit_z > control$a & prepared$fit_z <= control$b) && !is.null(control$mu)){
    bins <- unique(prepared$intervals[prepared$informative, c("lb", "ub"), drop = FALSE])
    # K+1 selected masses have K free parameters. Repeated reports of the
    # same star bin increase its count without identifying another contrast.
    classes <- nrow(bins) + as.integer(any(prepared$fit_z > control$b) ||
                                       any(is.finite(bins$ub) & bins$ub > control$b))
    if(nrow(bins) && classes < length(control$mu))
      warning("Too few distinct censoring categories to identify all mixture weights. Different fits may give the same likelihood and different ERR or EDR.",
              call. = FALSE)
  }
}

.check_bootstrap_draws <- function(fit_boot, max_iter){
  missing <- sum(!is.finite(fit_boot$prop_high))
  if(missing){
    # Discarding only the undefined draws would condition the intervals on
    # sampling an informative result, changing the bootstrap distribution.
    warning(sprintf("%d of %d bootstrap samples contained no informative selected results. Returning point estimates without bootstrap intervals.",
                    missing, length(fit_boot$prop_high)), call. = FALSE)
    return(NULL)
  }
  capped <- sum(fit_boot$iter >= max_iter)
  if(capped)
    warning(sprintf("%d of %d bootstrap fits reached the iteration limit. Check convergence before interpreting the intervals.",
                    capped, length(fit_boot$iter)), call. = FALSE)
  fit_boot
}

### methods
#' Prints a fitted z-curve object
#' @param x Fitted z-curve object
#' @param ... Additional arguments
#' @export  print.zcurve
#' @rawNamespace S3method(print, zcurve)
#' @seealso [zcurve()]
print.zcurve         <- function(x, ...){
  cat("Call:\n")
  print(x$call)
  cat("\nEstimates:\n")
  print(x$coefficients[1:2])
}

#' Summarize fitted z-curve object
#'
#' @param object A fitted z-curve object.
#' @param type Return \code{"results"} (default), \code{"parameters"} or,
#' for Bayesian fits, \code{"models"} to compare population models.
#' @param model For Bayesian fits, condition on \code{"all_null"} (All null),
#' \code{"mixed"} (Mixed) or \code{"all_alternative"} (All alternative).
#' The default \code{NULL}
#' averages over the population models. Supply this argument by name.
#' @param all Whether additional results, such as file drawer 
#' ration, expected and missing number of studies, and Soric FDR 
#' be returned. Defaults to \code{FALSE}
#' @param ERR.adj Confidence intervals adjustment for ERR, used only with
#' bootstrap intervals. Defaults to \code{.03} as proposed by Bartos &
#' Schimmack (in preparation).
#' @param EDR.adj Confidence intervals adjustment for EDR, used only with
#' bootstrap intervals. Defaults to \code{.05} as proposed by Bartos &
#' Schimmack (in preparation).
#' @param round.coef To how many decimals should the coefficient 
#' be rounded. Defaults to \code{3}.
#' @param conf.level Confidence level for the confidence intervals. Note 
#' that the \code{ERR.adj} and \code{EDR.adj} arguments were calibrated 
#' for a 95% CI and might not be appropriate for other confidence levels.
#' @param ci For Bayesian fits, omit this argument or use \code{"posterior"}.
#' For other fits, the ERR and EDR confidence interval method. \code{"profile"}
#' (default) inverts the profile likelihood ratio test for each rate, refitting the
#' model with the share of scores above \code{b} as its own component. The default
#' component means are refined to 0, 0.25, ..., \code{b}. Means set in \code{control}
#' are used as they are. It is available for EM fits of exact z-scores with fixed
#' component means, unit standard deviations, the default fitting cutoff \code{a} (up to
#' 5) and a finite \code{b} (from 6 to 14.75 with the default means), and does not need
#' bootstrap samples. Cluster bootstrap fits from \code{zcurve_clustered(method = "b")}
#' get cluster-robust profile intervals (see Details). Other fits, and
#' \code{ci = "bootstrap"}, use percentile bootstrap intervals widened by
#' \code{ERR.adj} and \code{EDR.adj}.
#' @param ... Additional arguments
#'
#' @details Profile intervals contain every rate whose constrained fit lowers the
#' log-likelihood by at most \code{qchisq(conf.level, 1) / 2}. With the default means they
#' are computed on a finer grid than the point estimate, so in rare cases the
#' estimate would fall outside its interval. The nearer bound is then moved to the
#' estimate, which can only widen the interval, and a warning is given.
#'
#' The 95% profile intervals are computed when the model is fitted. Other levels are
#' computed on request. Fits created by versions before 2.6.2 (2.6.3 for clustered fits) do
#' not contain what profile intervals need: refit them, or use \code{ci = "bootstrap"}.
#'
#' For clustered fits the likelihood still treats results as independent, so the
#' cutoff is adjusted for each rate. It is multiplied by an article-level sandwich
#' design effect along that rate, computed on the components with positive fitted
#' weight. For the ERR, \code{qchisq(conf.level, 1)} is also replaced by
#' \code{qf(conf.level, 1, df)}, which widens the interval when few articles carry the
#' information. The degrees of freedom \code{df} are those of Bell and McCaffrey for that
#' sandwich, under a working model in which results within an article are perfectly
#' correlated. The EDR keeps the chi-square cutoff, which was already conservative for it
#' in simulations. Neither cutoff goes below \code{qchisq(conf.level, 1)}, so the intervals
#' are never narrower than those of an unclustered fit. Without this limit they would shrink
#' towards a single value when results within articles offset each other.
#' The intervals target the rates of the significant results (each result counts once),
#' as the point estimate does. They assume that each result was selected for its own
#' significance. If articles are selected as a whole (e.g., only when a focal test is
#' significant), the ERR interval can undercover, increasingly so in large datasets.
#' The intervals can also undercover when one article dominates, so a
#' warning is given when one article contributes 10% or more of the significant results.
#' A warning is also given when 15 or fewer articles contribute and the upper limit of the
#' EDR interval is below .30, where the EDR interval covered less often in simulations.
#'
#' For Bayesian fits, \code{conf.level} sets the probability
#' of posterior credible intervals. Use \code{type = "parameters"} for
#' the cumulative distribution of study power. The default table shows
#' ERR and EDR. Set \code{all = TRUE} for the population null fraction
#' \code{pi0}, the null fraction among significant tests \code{Z0} and
#' the relative reporting probability \code{w} when applicable, along
#' with the derived measures. Set \code{model} for
#' conditional results or power distributions without refitting.
#'
#' \code{type = "models"} returns one row per population model with
#' positive prior probability. The \code{Prior} and \code{Posterior}
#' columns give the averaging weights before and after observing the data.
#' The remaining columns are posterior means within each model. These
#' average over reporting uncertainty when applicable. \code{w} is the
#' relative reporting probability, distinct from the model weights.
#' See [control_Bayes].
#'
#' @return Summary of a z-curve object
#' 
#' @method summary zcurve
#' @export summary.zcurve
#' @rawNamespace S3method(summary, zcurve)
#' @seealso [zcurve()]
summary.zcurve       <- function(object, type = "results", all = FALSE, ERR.adj = .03, EDR.adj = .05, round.coef = 3, conf.level = 0.95, ci = "profile", ..., model = NULL){

  if(object$method == "Bayes"){
    if(!missing(ci) && !identical(ci, "posterior"))
      stop("Bayesian fits use posterior intervals. Omit ci or use ci = \"posterior\".", call. = FALSE)
    if(!missing(ERR.adj) || !missing(EDR.adj))
      stop("Bootstrap adjustments do not apply to posterior intervals.", call. = FALSE)
    return(.summary_Bayes(object, type, all, round.coef, conf.level, model))
  }
  if(!is.null(model) || type %in% c("model","models"))
    stop("Population model summaries require a Bayesian fit.", call. = FALSE)

  ci_requested <- !missing(ci)
  ci <- match.arg(ci, c("profile", "bootstrap"))

  if(substr(object$method, 1, 2) == "EM"){
    if(!is.null(object$boot)){
      fit_index <- c(object$fit$Q, unname(stats::quantile(object$boot$Q, probs = 0.5 + c(-conf.level/2, conf.level/2 ))))
    }else{
      fit_index <- c(object$fit$Q)
    }
    method_text <- object$method
    iter_text   <- paste(c(object$fit$iter_start," + ",object$fit$iter), collapse = "")
    fit_stat    <- "Q"
  }else if(object$method == "density"){
    if(!is.null(object$boot)){
      fit_index <- c(object$fit$objective, unname(stats::quantile(object$boot$objective, probs = 0.5 + c(-conf.level/2, conf.level/2 ))))
    }else{
      fit_index <- c(object$fit$objective)
    }
    if(object$control$version == 1){
      method_text <- paste(c(object$method, " (version 1)"), collapse = "")
      fit_stat    <- "MAE (*1e3)"
      fit_index   <- fit_index*1e3
    }else{
      method_text <- object$method
      fit_stat    <- "RMSE"
    }
    iter_text <- object$fit$iter
  }
  
  temp_N_sig     <- object$N_sig
  temp_N_obs     <- object$N_obs
  bounds <- object$data_censoring
  # Older saved objects reported only rows used for the in-range mixture.
  temp_N_used <- object$N_used
  if(is.null(temp_N_used))
    temp_N_used <- sum(object$data > object$control$a & object$data < object$control$b) +
      sum(bounds$lb > object$control$a & bounds$lb < object$control$b)
  model <- list(
    "method"    = method_text,
    "model"     = ifelse(is.null(object$control$model), "custom", object$control$model),
    "fit_index" = fit_index,
    "fit_stat"  = fit_stat,
    "iter"      = iter_text,
    "input_type"= object$input_type,
    "N_all"     = temp_N_obs,
    "N_sig"     = temp_N_sig,
    "N_used"    = temp_N_used,
    "N_crossing" = sum(is.finite(bounds$ub) & bounds$lb < object$control$b & bounds$ub > object$control$b)
  )
  
  if(type == "results" | substr(type,1,3) == "res"){
    
    profile_CI <- if(ci == "profile") .get_profile_CI(object, conf.level) else NULL
    if(is.null(profile_CI) && ci == "profile" && ci_requested)
      warning("Profile likelihood intervals are not available for this fit. Returning ",
              if(is.null(object$boot)) "estimates without intervals." else "bootstrap intervals.", call. = FALSE)
    if(!is.null(profile_CI) && (!missing(ERR.adj) || !missing(EDR.adj)))
      warning("'ERR.adj' and 'EDR.adj' apply only to bootstrap intervals (ci = \"bootstrap\") and were ignored.", call. = FALSE)
    if(!is.null(profile_CI)){
      ci_type <- if(is.null(attr(profile_CI, "cluster"))) "profile likelihood" else "cluster-robust profile likelihood"
      # The interval and the estimate use different grids: stretch it to include the estimate.
      estimate <- stats::coef(object)[1:2]
      outside  <- estimate < profile_CI[, 1] - 1e-6 | estimate > profile_CI[, 2] + 1e-6
      if(any(outside))
        warning(sprintf(paste0("The %s estimate is outside its profile likelihood interval, which uses a finer grid of ",
                               "component means. The interval was extended to include the estimate."),
                        paste(names(estimate)[outside], collapse = " and ")), call. = FALSE)
      l.CI <- pmin(profile_CI[, 1], estimate)
      u.CI <- pmax(profile_CI[, 2], estimate)
    }else if(!is.null(object$boot)){
      ci_type <- "bootstrap"
      l.CI <- c(stats::quantile(object$coefficients_boot$ERR, probs = 0.5 - conf.level/2),
                stats::quantile(object$coefficients_boot$EDR, probs = 0.5 - conf.level/2))
      u.CI <- c(stats::quantile(object$coefficients_boot$ERR, probs = 0.5 + conf.level/2),
                stats::quantile(object$coefficients_boot$EDR, probs = 0.5 + conf.level/2))
    }else{
      ci_type <- NULL
      l.CI <- NULL
      u.CI <- NULL
    }
    model$ci_type <- ci_type
    
    TAB <- cbind(Estimate = stats::coef(object)[1:2],
                 l.CI     = unname(l.CI),
                 u.CI     = unname(u.CI))
    
    # adjust bootstrap CIs
    if(identical(ci_type, "bootstrap")){
      TAB["ERR", "l.CI"] <- ifelse(TAB["ERR", "l.CI"] - ERR.adj < object$control$sig_level/2, object$control$sig_level/2, TAB["ERR", "l.CI"] - ERR.adj)
      TAB["ERR", "u.CI"] <- ifelse(TAB["ERR", "u.CI"] + ERR.adj > 1, 1, TAB["ERR", "u.CI"] + ERR.adj)
      TAB["EDR", "l.CI"] <- ifelse(TAB["EDR", "l.CI"] - EDR.adj < object$control$sig_level, object$control$sig_level, TAB["EDR", "l.CI"] - EDR.adj)
      TAB["EDR", "u.CI"] <- ifelse(TAB["EDR", "u.CI"] + EDR.adj > 1, 1, TAB["EDR", "u.CI"] + EDR.adj)
    }
    
    # additional stats
    if(all){
      
      temp_sig_level <- object$control$sig_level
      
      if(!is.null(ci_type)){
        TAB <- rbind(
          TAB,
          "Soric FDR"     = c(
            "Estimate"     = .get_Soric_FDR(TAB["EDR","Estimate"], temp_sig_level),
            "l.CI"         = .get_Soric_FDR(TAB["EDR","u.CI"],     temp_sig_level),
            "u.CI"         = .get_Soric_FDR(TAB["EDR","l.CI"],     temp_sig_level)),
          "File Drawer R" = c(
            "Estimate"     = .get_file_drawer_R(TAB["EDR","Estimate"]),
            "l.CI"         = .get_file_drawer_R(TAB["EDR","u.CI"]),
            "u.CI"         = .get_file_drawer_R(TAB["EDR","l.CI"])),
          "Expected N"    = c(
            "Estimate"     = .get_expected_N(TAB["EDR","Estimate"], temp_N_sig),
            "l.CI"         = .get_expected_N(TAB["EDR","u.CI"],     temp_N_sig),
            "u.CI"         = .get_expected_N(TAB["EDR","l.CI"],     temp_N_sig)),
          "Missing N"     = c(
            "Estimate"     = .get_missing_N(TAB["EDR","Estimate"], temp_N_sig, temp_N_obs),
            "l.CI"         = .get_missing_N(TAB["EDR","u.CI"],     temp_N_sig, temp_N_obs),
            "u.CI"         = .get_missing_N(TAB["EDR","l.CI"],     temp_N_sig, temp_N_obs))
        )
      }else{
        TAB <- rbind(
          TAB,
          "Soric FDR"     = c("Estimate" = .get_Soric_FDR(TAB["EDR","Estimate"], temp_sig_level)),
          "File Drawer R" = c("Estimate" = .get_file_drawer_R(TAB["EDR","Estimate"])),
          "Expected N"    = c("Estimate" = .get_expected_N(TAB["EDR","Estimate"], temp_N_sig)),
          "Missing N"     = c("Estimate" = .get_missing_N(TAB["EDR","Estimate"], temp_N_sig, temp_N_obs)))
      }
    }
    
    if(object$method == "density"){
      if(object$control$version == 1){
        TAB <- as.data.frame(TAB[1,,drop=FALSE])
      }
    }
    
    
  }else if(type == "parameters" | substr(type,1,3) == "par"){
    
    if(!is.null(object$boot)){
      
      if(object$method == "density"){
        if(object$control$version == 1){
          M_l.CI <- apply(object$boot$mu,2,stats::quantile, probs = 0.5 - conf.level/2)
          M_u.CI <- apply(object$boot$mu,2,stats::quantile, probs = 0.5 + conf.level/2)
        }else{
          M_l.CI <- NULL
          M_u.CI <- NULL
        }
      }else{
        M_l.CI <- NULL
        M_u.CI <- NULL
      }

      # na.rm only matters for undefined weights, which are NA in every draw
      W_l.CI <- apply(object$boot$weights,2,stats::quantile, probs = 0.5 - conf.level/2, na.rm = TRUE)
      W_u.CI <- apply(object$boot$weights,2,stats::quantile, probs = 0.5 + conf.level/2, na.rm = TRUE)
      
    }else{
      M_l.CI <- NULL
      M_u.CI <- NULL
      W_l.CI <- NULL
      W_u.CI <- NULL
    }
    
    TAB <- cbind('Mean '  = object$fit$mu,
                 'l.CI'   = M_l.CI,
                 'u.CI '  = M_u.CI,
                 'Weight' = object$fit$weights,
                 'l.CI'   = W_l.CI,
                 'u.CI'   = W_u.CI)
    rownames(TAB) <- as.character(1:length(object$fit$mu))
    
  }
  
  res <- list(call         = object$call,
              coefficients = TAB,
              model        = model,
              converged    = object$converged,
              round.coef   = round.coef)
  attr(res, "conf.level") <- conf.level
  class(res) <- "summary.zcurve"
  return(res)
}

#' Prints summary object for z-curve method
#' @param x Summary of a z-curve object
#' @param ... Additional arguments
#' @method print.summary zcurve
#' @export print.summary.zcurve
#' @rawNamespace S3method(print, summary.zcurve)
#' @seealso [zcurve()]
print.summary.zcurve <- function(x, ...){
  if(identical(x$model$method, "Bayes")) return(.print_Bayes(x))
  
  cat("Call:\n")
  print(x$call)
  cat("\n")
  cat(paste(c("model: ",x$model$model, " via ", x$model$method, "\n"), collapse = ""))
  cat("\n")
  
  #stats::printCoefmat(x$coefficients, digits = 2,
  #                    cs.ind  = c(1:ncol(x$coefficients)), tst.ind = integer(), zap.ind = integer())
  temp_to_int  <- !rownames(x$coefficients) %in% c("Expected N", "Missing N")
  temp_coef    <- x$coefficients
  
  # confidence interval label
  # adding default value because of stored summary objects in CoTiMa's test...
  conf.level <- if(is.null(attr(x, "conf.level"))) 0.95 else attr(x, "conf.level") 
  CI_label   <- paste0(format(conf.level * 100), "%")
  
  if(length(temp_to_int) != 0){
    temp_coef[temp_to_int,]  <- apply(as.data.frame(x$coefficients[temp_to_int,]), 2, function(p).rXd(p, X = x$round.coef))
    temp_coef[!temp_to_int,] <- round(x$coefficients[!temp_to_int,])
  }

  print(temp_coef,quote = FALSE, right = T)
  
  if(length(x$model$fit_index) > 1){
    fit_index_CI <- paste(c(", ", CI_label, " CI[", .r2d(x$model$fit_index[2]), ", ", .r2d(x$model$fit_index[3]),"]"), collapse = "")
  }else{
    fit_index_CI <- NULL
  }
  cat("\n")
  
  if(x$converged){
    cat(paste(c("Model converged in ", x$model$iter, " iterations", "\n"), collapse = ""))
  }else{
    cat(paste(c("\033[0;31m", "Model did not converge in ", x$model$iter, " iterations", "\033[0m", "\n"), collapse = ""))
  }
  
  .print_zcurve_input(x$model, conf.level)
  cat(paste(c(x$model$fit_stat," = " , .r2d(x$model$fit_index[1]), fit_index_CI, "\n"), collapse = ""))
  if(!is.null(x$model$ci_type))
    cat(paste0(paste(intersect(c("ERR", "EDR"), rownames(x$coefficients)), collapse = " and "), " ", CI_label, " CIs: ", x$model$ci_type, ".\n"))

}

.print_zcurve_input <- function(model, conf.level){
  # Only the observed proportion and its score interval are used here.
  obs_proportion <- suppressWarnings(stats::prop.test(model$N_sig, model$N_all, conf.level = conf.level))
  CI_label <- paste0(format(conf.level * 100), "%")
  input_type <- model$input_type
  input_label <- if(!length(input_type) || identical(input_type, "zcurve-data")){
    "Test results"
  }else{
    paste(paste0(input_type, "-values"), collapse = " and ")
  }
  cat(paste0(input_label, ": ", model$N_all, " supplied, ", model$N_sig,
             " significant (ODR = ", .r2d(obs_proportion$estimate), ", ", CI_label,
             " CI [", .r2d(obs_proportion$conf.int[1]), ", ", .r2d(obs_proportion$conf.int[2]), "]).\n"))
}

#' Plot fitted z-curve object
#'
#' @param x Fitted z-curve object
#' @param annotation Add annotation to the plot. Defaults 
#' to \code{FALSE}.
#' @param CI Plot confidence intervals for the estimated z-curve. Defaults 
#' to \code{FALSE}.
#' @param extrapolate Scale the chart to the extrapolated area. Defaults 
#' to \code{FALSE}.
#' @param plot_type Type of plot to by produced. Defaults to \code{"base"} 
#' for th base plotting function. An alternative is \code{"ggplot"} for a 
#' ggplot2.
#' @param type What to plot. The default \code{"zcurve"} displays the
#' fitted z-curve. For Bayesian fits, \code{"ncp"} and \code{"power"}
#' show the distribution of absolute noncentrality parameters or power
#' across studies before selection. \code{"edr"} compares the prior
#' and posterior distributions of population mean power. Supply by name.
#' @param model Optional population model for Bayesian distribution plots,
#' as in [summary.zcurve()]. Defaults to averaging over population models.
#' @param binwidth Interval width for distribution plots. Defaults to 0.25
#' for NCPs and 0.05 for power and EDR. This only affects the display.
#' @param y.anno A vector of length 8 specifying the y-positions
#'   of the individual annotation lines relative to the figure's height.
#'   Defaults to \code{c(.95, .88, .78, .71, .61, .53, .43, .35)}
#' @param x.anno A number specifying the x-position of the block
#'   of annotations relative to the figure's width.
#' @param cex.anno A number specifying the size of the annotation text.
#' @param ... Additional arguments including \code{main}, \code{xlab},
#' \code{ylab}, \code{xlim}, \code{ylim}, \code{cex.axis}, \code{cex.lab}
#'
#' @method plot zcurve
#' @details For Bayesian fits the solid curve is the posterior mean
#' density under the sampling design. \code{CI = TRUE} adds pointwise
#' 95 percent credible intervals. \code{extrapolate = TRUE} continues
#' the significant density below the cutoff with a dashed line. Histograms
#' are omitted for interval data. The significant-only and count-only
#' designs display the fitted density above the cutoff. The Bayesian
#' z-curve ends at a finite upper bound \code{b}. Scores above it count
#' toward the normalization but do not appear in the last bin.
#'
#' NCP and power bars show the posterior mean fraction of studies in
#' each interval. The point mass of true nulls is displayed separately at
#' zero NCP or at power equal to the significance level. Use \code{CI = TRUE}
#' for pointwise 95 percent credible intervals for these fractions.
#'
#' EDR bars show the posterior probability that mean power falls in each
#' interval. The prior uses the same intervals. A separate point at the
#' significance level represents the All null population. With \code{CI = TRUE}
#' the horizontal line and dot show the 95 percent equal-tailed credible
#' interval and posterior mean of EDR. See [control_Bayes] for the prior.
#' Intervals are open on the left and closed on the right. The last interval
#' ends at one for power and EDR. Use \code{plot_type} to select the graphics
#' system for any plot.
#' @export plot.zcurve
#' @rawNamespace S3method(plot, zcurve)
#' 
#' @examples \dontrun{
#' # simulate some z-statistics and fit a z-curve
#' z <- abs(rnorm(300,3))
#' m.EM <- zcurve(z, method = "EM", bootstrap = 100)
#' 
#' # plot the z-curve
#' plot(m.EM)
#' 
#' # add annotation text and model fit CI
#' plot(m.EM, annotation = TRUE, CI = TRUE)
#' 
#' # change the location of the annotation to the left
#' plot(m.EM, annotation = TRUE, CI = TRUE, x_text = 0)
#' }
#' @seealso [zcurve()]
plot.zcurve          <- function(x, annotation = FALSE, CI = FALSE, extrapolate = FALSE, plot_type = "base",
                                 y.anno = c(.95, .88, .78, .71, .61, .53, .43, .35), x.anno = .6, cex.anno = 1, ...,
                                 type = "zcurve", model = NULL, binwidth = .25){
 
  if(is.null(x$boot) && x$method != "Bayes")
    CI <- FALSE
  
  if(substr(tolower(plot_type), 1, 1) == "b"){
    plot_type <- "base"
  }else if(substr(tolower(plot_type), 1, 1) == "g"){
    plot_type <- "ggplot"
  }else{
    stop("Unrecognized `plot_type` argument. The possibly options are `base` and `ggplot`.")
  }
  
  additional <- list(...)
  type <- match.arg(tolower(type), c("zcurve","ncp","power","edr"))
  if(type != "zcurve"){
    if(x$method != "Bayes") stop("Distribution plots require a Bayesian fit.", call. = FALSE)
    if(extrapolate) stop("These distributions already represent the population before selection.", call. = FALSE)
    if(missing(binwidth) && type != "ncp") binwidth <- .05
    return(.plot_bayes_distribution(x, type, plot_type, CI, model, binwidth, additional,
                                    annotation, x.anno, y.anno, cex.anno))
  }
  if(!is.null(model) || !missing(binwidth))
    stop("'model' and 'binwidth' apply only to distribution plots.", call. = FALSE)
  if(is.null(additional$main)){
    main <- paste(c("z-curve (", ifelse(is.null(x$control$model), "custom", x$control$model), " via ", x$method, ")"), collapse = "")
  }else{
    main <- additional$main
  }
  if(is.null(additional$xlab)){
    xlab <- "z-scores"
  }else{
    xlab <- additional$xlab
  }
  if(is.null(additional$ylab)){
    ylab <- "Density"
  }else{
    ylab <- additional$ylab
  }
  if(is.null(additional$xlim)){
    xlim <- NULL
  }else{
    xlim <- additional$xlim
  }
  if(is.null(additional$ylim)){
    ylim <- NULL
  }else{
    ylim <- additional$ylim
  }
  if(is.null(additional$cex.axis)){
    cex.axis <- 1
  }else{
    cex.axis <- additional$cex.axis
  }
  if(is.null(additional$cex.lab)){
    cex.lab <- 1
  }else{
    cex.lab <- additional$cex.lab
  }
  
  if(x$method == "Bayes"){
    if(is.null(additional$main)) main <- paste0("Bayesian z-curve (", x$control$selection, ")")
    if(is.null(additional$xlab)) xlab <- "Absolute z-score"
    return(.plot_Bayes(x, plot_type, CI, extrapolate, annotation, main, xlab, ylab,
                       xlim, ylim, cex.axis, cex.lab, x.anno, y.anno, cex.anno))
  }

  if(anyNA(x$fit$weights)) stop("There is no estimated in-range mass to plot.", call. = FALSE)
  
  # set breaks for the histogram
  br1 <- seq(x$control$a, x$control$b, .20)
  br2 <- seq(0, x$control$a, .20)
  # change the last break accordingly to the cut points
  br1[length(br1)] <- x$control$b
  br2[length(br2)] <- x$control$a
  
  # use histograms to get counts in each bin
  exact <- x$data
  exact[x$tail_at_b] <- Inf
  h1 <- graphics::hist(exact[exact > x$control$a & exact <= x$control$b], breaks = br1, plot = F)

  # add censored observations to the histogram
  if(nrow(x$data_censoring) != 0){
    # Spread the in-range share across overlapping bins. A right-censored
    # report can also belong to the tail, which is outside this histogram.
    cen_counts <- do.call(rbind, lapply(1:nrow(x$data_censoring), function(i){
      lb <- x$data_censoring$lb[i]
      ub <- x$data_censoring$ub[i]
      b <- x$control$b
      overlap <- pmax(0, pmin(br1[-1], ub) - pmax(br1[-length(br1)], lb))
      if(lb == x$control$a && is.infinite(ub)) return(numeric(length(overlap)))
      share <- 1
      if(is.infinite(ub)){
        h <- x$fit$prop_high
        mass <- vapply(seq_along(x$fit$mu), function(k)
          exp(.zdist_cens_lpdf(lb, b, x$fit$mu[k], x$control$sigma[k], x$control$a, b)), numeric(1))
        low <- (1 - h) * sum(x$fit$weights * mass)
        share <- low / (low + h)
      }else if(ub > b){
        share <- (b - lb) / (ub - lb)
      }
      share * overlap / sum(overlap)
    }))
    cen_counts <- apply(cen_counts, 2, sum)
    
    # add the counts and standardize the density
    h1$counts  <- h1$counts + cen_counts
    if(sum(h1$counts) == 0) stop("There is no estimated in-range mass to plot.", call. = FALSE)
    h1$density <- h1$counts / (sum(h1$counts) * diff(br1))
  }
  
  # add histogram for non-sig results
  if(length(x$data[x$data < x$control$a])){
    h2 <- graphics::hist(x$data[x$data < x$control$a], breaks = br2, plot = F)
    # Use the same denominator on both sides, including fractional counts.
    h2$density <- h2$counts / (sum(h1$counts) * diff(br2))
  }else{
    h2 <- NULL
  }
  

  # compute fitted z-curve density
  x_seq <- seq(0, x$control$b, .01)
  y_den <- sapply(1:length(x$fit$mu), function(i){
    x$fit$weights[i]*exp(.zdist_lpdf(x_seq, x$fit$mu[i], 1, x$control$a, x$control$b))
  })
  y_den <- apply(y_den, 1, sum)
  # and the piecewise confidence intervals
  if(CI & !is.null(x$boot)){
    y_den_boot <- sapply(1:nrow(x$boot$mu),function(b){
      y_den <- sapply(1:length(x$boot$mu[b,]), function(i){
        x$boot$weights[b,i]*exp(.zdist_lpdf(x_seq, x$boot$mu[b,i], 1, x$control$a, x$control$b))
      })
      y_den <- apply(y_den, 1, sum)
    })
    y_den_l.CI <- apply(y_den_boot, 1, stats::quantile, prob = .025)
    y_den_u.CI <- apply(y_den_boot, 1, stats::quantile, prob = .975)
  }
  
  ### setting of the axis and values for text allignment
  x_max  <- x$control$b
  x.anno <- x_max*x.anno
  
  if(extrapolate){
    y_max  <- max(c(y_den, h1$density, h2$density))
  }else{
    y_max <-  max(c(h1$density, h2$density))
  }
  
  # adjusting the height of the chart so the text is higher than the highest ploted thing in the x-range of the text
  if(annotation & CI){
    y_max <- ifelse(max(c(y_den_u.CI[x.anno < x_seq], h1$density[x.anno < h1$breaks[-length(h1$density)]])) > y_max*(y.anno[length(y.anno)] - .025),
                    max(c(y_den_u.CI[x.anno < x_seq], h1$density[x.anno < h1$breaks[-length(h1$density)]]))/(y.anno[length(y.anno)] - .025), y_max)
  }else if(annotation & !CI){
    y_max <- ifelse(max(c(y_den[x.anno < x_seq], h1$density[x.anno < h1$breaks[-length(h1$density)]])) > y_max*(y.anno[length(y.anno)] - .025),
                    max(c(y_den[x.anno < x_seq], h1$density[x.anno < h1$breaks[-length(h1$density)]]))/(y.anno[length(y.anno)] - .025), y_max)
  }
  
  
  # overwrite xmin, xmax, ymin, ymax if xlim and ylim are specified
  if(!is.null(ylim)){
    y_min <- ylim[1]
    y_max <- ylim[2]
  }else{
    y_min <- 0
  }
  if(!is.null(xlim)){
    x_min <- xlim[1]
    x_max <- xlim[2]
  }else{
    x_min <- 0
  }
  
  
  if(plot_type == "base"){
    
    # plot z-scores used for fitting
    graphics::plot(h1,
                   freq = FALSE, density = 0, angle = 0, border = "blue",
                   xlim = c(x_min, x_max),
                   ylim = c(y_min, y_max),
                   ylab = ylab,
                   xlab = xlab,
                   main = main,
                   cex.lab = cex.lab,
                   cex.axis = cex.axis,
                   lwd = 1, las = 1)
    # and un-used z-scores
    if(!is.null(h2)){
      graphics::par(new=TRUE)
      graphics::plot(h2,
                     freq = FALSE, density = 0, angle = 0, border ="grey30",
                     xlim = c(x_min, x_max),
                     ylim = c(y_min, y_max),
                     axes = FALSE, ann = FALSE, lwd = 1, las = 1)  
    }
    # add the density estimate if the model was estimated by density
    if(x$method == "density"){
      graphics::lines(x$fit$density$x, x$fit$density$y, lty = 1, col = "grey60", lwd = 4)
    }
    # significance line
    if(x.anno*x_max < x$control$a){
      graphics::lines(rep(x$control$a,2),                                             c(0, (min(y.anno) - .025)*y_max), col = "blue", lty = 2, lwd = 1)
      graphics::lines(rep(stats::qnorm(x$control$sig_level/2, lower.tail = FALSE),2), c(0, (min(y.anno) - .025)*y_max), col = "red",  lty = 1, lwd = 2)    
    }else{
      graphics::abline(v = x$control$a,                                             col = "blue", lty = 2, lwd = 1)
      graphics::abline(v = stats::qnorm(x$control$sig_level/2, lower.tail = FALSE), col = "red",  lty = 1, lwd = 2) 
    }
    # predicted densities
    graphics::lines(x_seq, y_den, lty = 1, col = "blue", lwd = 5)
    if(CI & !is.null(x$boot)){
      graphics::lines(x_seq, y_den_l.CI, lty = 3, col = "blue", lwd = 3)
      graphics::lines(x_seq, y_den_u.CI, lty = 3, col = "blue", lwd = 3)
    }
    # add annotation
    if(annotation){
      x_summary <- summary(x)
      
      graphics::text(x.anno, y_max*y.anno[1] , paste0("Range: ",.r2d(min(x$data))," to ",.r2d(max(x$data))),
                     adj = c(0, 0), cex = cex.anno)
      
      graphics::text(x.anno, y_max*y.anno[2] , paste0(x_summary$model$N_all, " tests, ", x_summary$model$N_sig, " significant"),
                     adj = c(0, 0), cex = cex.anno)
      
      obs_proportion <- stats::prop.test(x_summary$model$N_sig, x_summary$model$N_all)
      graphics::text(x.anno, y_max*y.anno[3] , paste0("Observed discovery rate:"),
                     adj = c(0, 0), cex = cex.anno)
      graphics::text(x.anno, y_max*y.anno[4] , paste0(.r2d(obs_proportion$estimate), "  95% CI [", .r2d(obs_proportion$conf.int[1]), " ,",
                                                      .r2d(obs_proportion$conf.int[2]), "]"),
                     adj = c(0, 0), cex = cex.anno)
      
      if("l.CI" %in% colnames(x_summary$coefficients)){
        graphics::text(x.anno, y_max*y.anno[5] , paste0("Expected discovery rate:"),
                       adj = c(0, 0), cex = cex.anno)
        graphics::text(x.anno, y_max*y.anno[6] , paste0(.r2d(x_summary$coefficients["EDR","Estimate"]), "  95% CI [", .r2d(x_summary$coefficients["EDR","l.CI"]), " ,",
                                                        .r2d(x_summary$coefficients["EDR","u.CI"]), "]"),
                       adj = c(0, 0), cex = cex.anno)
        
        graphics::text(x.anno, y_max*y.anno[7] , paste0("Expected replicability rate:"),
                       adj = c(0, 0), cex = cex.anno)
        graphics::text(x.anno, y_max*y.anno[8] , paste0(.r2d(x_summary$coefficients["ERR","Estimate"]), "  95% CI [", .r2d(x_summary$coefficients["ERR","l.CI"]), " ,",
                                                        .r2d(x_summary$coefficients["ERR","u.CI"]), "]"),
                       adj = c(0, 0), cex = cex.anno)
      }else{
        graphics::text(x.anno, y_max*y.anno[5] , paste0("Expected discovery rate:"),
                       adj = c(0, 0), cex = cex.anno)
        graphics::text(x.anno, y_max*y.anno[6] , paste0(.r2d(x_summary$coefficients["EDR","Estimate"])),
                       adj = c(0, 0), cex = cex.anno)
        
        graphics::text(x.anno, y_max*y.anno[7] , paste0("Expected replicability rate:"),
                       adj = c(0, 0), cex = cex.anno)
        graphics::text(x.anno, y_max*y.anno[8] , paste0(.r2d(x_summary$coefficients["ERR","Estimate"])),
                       adj = c(0, 0), cex = cex.anno)
      }
    }
    
    return(invisible())
    
  }else if(plot_type == "ggplot"){
    
    out <- ggplot2::ggplot() + 
      ggplot2::scale_x_continuous(
        name   = xlab,
        breaks = pretty(c(x_min, x_max)),
        limits = c(x_min, x_max)) + 
      ggplot2::scale_y_continuous(
        name   = ylab,
        breaks = pretty(c(y_min, y_max)),
        limits = c(y_min, y_max)) + 
      ggplot2::ggtitle(main) +
      ggplot2::theme_classic()

    # add significant z-scores
    out <- out + ggplot2::geom_rect(
        data = data.frame(
          xmin = h1$breaks[-length(h1$breaks)],
          xmax = h1$breaks[-1],
          ymin = 0,
          ymax = h1$density), 
        mapping = ggplot2::aes(
          xmin = .data[["xmin"]],
          xmax = .data[["xmax"]],
          ymin = .data[["ymin"]],
          ymax = .data[["ymax"]]),
        fill = "white", col = "blue")
    
    # add non-significant z-scores (if any)
    if(!is.null(h2)){
      out <- out + ggplot2::geom_rect(
        data = data.frame(
          xmin = h2$breaks[-length(h2$breaks)],
          xmax = h2$breaks[-1],
          ymin = 0,
          ymax = h2$density), 
        mapping = ggplot2::aes(
          xmin = .data[["xmin"]],
          xmax = .data[["xmax"]],
          ymin = .data[["ymin"]],
          ymax = .data[["ymax"]]),
        fill = "white", col = "grey")
    }
    
    # add the density estimate if the model was estimated by density
    if(x$method == "density"){
      out <- out + ggplot2::geom_line(
        data    = data.frame(
          x = x$fit$density$x,
          y = x$fit$density$y
        ),
        mapping = ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]]
        ),
        linewidth = 1, col = "grey60", linetype = 4)
    }
    
    # significance line
    if(x.anno*x_max < x$control$a){
      
      #do not overdraw the annotation in case it is in the way
      out <- out + ggplot2::geom_line(
        data    = data.frame(
          x = rep(x$control$a,2),
          y = c(0, (min(y.anno) - .025)*y_max)
        ),
        mapping = ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]]
        ),
        linewidth = 1, col = "blue", linetype = 1)
      out <- out + ggplot2::geom_line(
        data    = data.frame(
          x = rep(stats::qnorm(x$control$sig_level/2, lower.tail = FALSE),2),
          y = c(0, (min(y.anno) - .025)*y_max)
        ),
        mapping = ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]]
        ),
        linewidth = 1.5, col = "red", linetype = 2)

      
    }else{
      
      out <- out + ggplot2::geom_vline(
        xintercept = x$control$a,
        linewidth = 1, col = "blue", linetype = 1)
      out <- out + ggplot2::geom_vline(
        xintercept = stats::qnorm(x$control$sig_level/2, lower.tail = FALSE),
        linewidth = 1.5, col = "red", linetype = 2)
      
    }
    
    # predicted densities
    out <- out + ggplot2::geom_line(
      data    = data.frame(
        x = x_seq,
        y = y_den
      ),
      mapping = ggplot2::aes(
        x = .data[["x"]],
        y = .data[["y"]]
      ),
      linewidth = 2, col = "blue", linetype = 1)
    
    if(CI & !is.null(x$boot)){
      out <- out + ggplot2::geom_line(
        data    = data.frame(
          x = x_seq,
          y = y_den_l.CI
        ),
        mapping = ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]]
        ),
        linewidth = 1.75, col = "blue", linetype = 3)
      out <- out + ggplot2::geom_line(
        data    = data.frame(
          x = x_seq,
          y = y_den_u.CI
        ),
        mapping = ggplot2::aes(
          x = .data[["x"]],
          y = .data[["y"]]
        ),
        linewidth = 1.75, col = "blue", linetype = 3)
    }
    
    # add annotation
    if(annotation){
      
      x_summary         <- summary(x)
      obs_proportion    <- stats::prop.test(x_summary$model$N_sig, x_summary$model$N_all)
      ggplot2_base_size <- 5
      
      out <- out + ggplot2::geom_text(
        data    = data.frame(
          x     = x.anno,
          y     = y_max*y.anno[1:4],
          label = c(
            paste0("Range: ",.r2d(min(x$data))," to ",.r2d(max(x$data))),
            paste0(x_summary$model$N_all, " tests, ", x_summary$model$N_sig, " significant"),
            paste0("Observed discovery rate:"),
            paste0(.r2d(obs_proportion$estimate), "  95% CI [", .r2d(obs_proportion$conf.int[1]), " ,",
                   .r2d(obs_proportion$conf.int[2]), "]")
            )
        ),
        mapping = ggplot2::aes(
          x     = .data[["x"]],
          y     = .data[["y"]],
          label = .data[["label"]]), 
        hjust = 0, vjust = 0, size = ggplot2_base_size*cex.anno)
      
      if("l.CI" %in% colnames(x_summary$coefficients)){
        out <- out + ggplot2::geom_text(
          data    = data.frame(
            x     = x.anno,
            y     = y_max*y.anno[5:8],
            label = c(
              paste0("Expected discovery rate:"),
              paste0(.r2d(x_summary$coefficients["EDR","Estimate"]), "  95% CI [", .r2d(x_summary$coefficients["EDR","l.CI"]), " ,",
                     .r2d(x_summary$coefficients["EDR","u.CI"]), "]"),
              paste0("Expected replicability rate:"),
              paste0(.r2d(x_summary$coefficients["ERR","Estimate"]), "  95% CI [", .r2d(x_summary$coefficients["ERR","l.CI"]), " ,",
                     .r2d(x_summary$coefficients["ERR","u.CI"]), "]")
            )
          ),
          mapping = ggplot2::aes(
            x     = .data[["x"]],
            y     = .data[["y"]],
            label = .data[["label"]]),
          hjust = 0, vjust = 0, size = ggplot2_base_size*cex.anno)
      }else{
        out <- out + ggplot2::geom_text(
          data    = data.frame(
            x     = x.anno,
            y     = y_max*y.anno[5:8],
            label = c(
              paste0("Expected discovery rate:"),
              paste0(.r2d(x_summary$coefficients["EDR","Estimate"])),
              paste0("Expected replicability rate:"),
              paste0(.r2d(x_summary$coefficients["ERR","Estimate"]))
            )
          ),
          mapping = ggplot2::aes(
            x     = .data[["x"]],
            y     = .data[["y"]],
            label = .data[["label"]]),
          hjust = 0, vjust = 0, size = ggplot2_base_size*cex.anno)
      }
    }
    
    return(out)
  }
  
}

#' @title Z-scores from subset of original studies featured in OSC 2015 
#' reproducibility project
#' 
#' @description The dataset contains z-scores from subset of original
#'  studies featured in psychology reproducibility project 
#'  \insertCite{osc}{zcurve}. Only z-scores from studies with unambiguous 
#' original outcomes are supplied (eliminating 7 studies with marginally 
#' significant results). The real replication rate for those studies is 
#' 35/90 (the whole project reports 36/97).
#'
#' @format A vector with 90 observations
#' 
#' @references
#' \insertAllCited{}
"OSC.z"

# cleaning
.onUnload <- function (libpath) {
  library.dynam.unload("zcurve", libpath)
}
