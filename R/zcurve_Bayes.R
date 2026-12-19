#' Bayesian z-curve on the power scale
#'
#' Fit a Bayesian nonparametric distribution of population power with
#' \code{zcurve(method = "Bayes")}. The observation model is a mixture
#' of folded unit-variance normals with a single reporting step at the
#' significance threshold. Supply absolute or signed z-scores, two-sided
#' p-values, or independent [zcurve_data()] reports. No effect size or
#' standard error is required.
#'
#' @section Sampling design:
#' Specify options in a named \code{control} list. Choose the design based
#' on how the sample was obtained. Let \eqn{D} be the population expected
#' discovery rate and \eqn{w} the probability of reporting a nonsignificant
#' result relative to a significant one. The probability of significance
#' among reports is \eqn{D/(D+w(1-D))}.
#'
#' \describe{
#' \item{\code{selection = "reported"}}{Default. Use all supplied scores and
#' their frequencies. Assumes independent reports and constant reporting
#' probability within each side of the threshold. Preferential reporting
#' just below the threshold can substantially bias this fit. Compare
#' with \code{"significant"} as a sensitivity analysis.}
#' \item{\code{selection = "significant"}}{Condition on significance and
#' use only significant scores. Use this when the sample was deliberately
#' filtered. The reporting weight cancels and is not estimated.}
#' \item{\code{selection = "counts"}}{Use significant scores and the count
#' of nonsignificant reports. This models an average relative reporting
#' probability below the cutoff. The count alone cannot separate power
#' from reporting.}
#' \item{\code{n_nonsignificant}}{For \code{"counts"}, supply this count
#' alongside significant scores if the individual nonsignificant scores
#' are unavailable. Otherwise omit it and the fit counts the supplied
#' nonsignificant reports. These inputs are mutually exclusive.}
#' \item{\code{selection = "strata"}}{Condition on the numbers above and
#' below the cutoff and use both conditional distributions. Appropriate
#' for sampling separately within each stratum. No weight is estimated.}
#' }
#'
#' Scores exactly at the cutoff count as significant. Interval reports
#' contribute integrated probabilities. Intervals crossing the cutoff
#' and repeated cluster IDs are unsupported. The fit does not assume
#' that a replication is selected.
#'
#' @section Prior and integration options:
#' \describe{
#' \item{\code{sig_level}}{Two-sided significance level, default 0.05.}
#' \item{\code{b}}{Upper bound for exact absolute z-scores, default 6.
#' Must exceed the significance cutoff. For a score above \code{b}, the
#' likelihood uses the probability of exceeding \code{b} under the same
#' mixture. Each such result still counts once. An exact score at the
#' bound retains its density. Intervals wholly above the bound become
#' open upper tails starting at \code{b}. An interval crossing \code{b}
#' keeps its lower limit and becomes open above. Use \code{b = Inf} to
#' keep the original magnitudes and interval bounds. With a finite bound,
#' infinite z-scores and zero p-values denote known upper-tail membership.
#' For a rounded p-value, supply its actual reporting interval instead.}
#' \item{\code{weight}}{Optional fixed reporting ratio between 0 and 1.
#' Use 1 for equal reporting. A fixed zero requires that all reports
#' are significant. Only for \code{"reported"} and \code{"counts"}.}
#' \item{\code{weight_shape}}{Positive shape \eqn{a} of the continuous
#' Beta(a, 1) prior for \eqn{w}, default 1. Smaller values such as 0.3
#' favor stronger selection. Only for an estimated reporting weight.}
#' \item{\code{prior_no_selection}}{Prior probability of equal reporting
#' (a separate point at \eqn{w=1}), default 0. Use a value strictly
#' between 0 and 1 to average over selection and equal reporting.
#' Incompatible with a fixed weight or conditional design.}
#' \item{\code{prior_all_null}}{Probability of an entirely null population,
#' default 1/3. The remaining probability is split equally between no
#' true nulls and a mixture with a uniform population null fraction.}
#' \item{\code{particles}}{Number of candidate power distributions tracked
#' per continuous population model, default 2048, minimum 32.}
#' \item{\code{sweeps}}{Passes of Metropolis updates per particle at
#' each stage, default 6, minimum 1. After resampling, these updates
#' allow copies of a candidate population to explore different values.
#' Use [set.seed()] for reproducibility.}
#' }
#'
#' @section Population model:
#' Write \eqn{\alpha} for \code{sig_level}. Non-null power is represented
#' on the unit interval by \eqn{X=(P-\alpha)/(1-\alpha)}. Start with a Dirichlet
#' process of concentration 1/2 and Beta(1/2, 1/2) base on X. Its mean Y
#' is uniform (James, 2005, p. 13 in the preprint). Weight the law of each
#' random measure by \eqn{2Y}. The resulting mean has density \eqn{2y}.
#' In the mixed case the rescaled EDR is Y times an independent uniform
#' non-null fraction, giving density \eqn{2(1-y)}. Equal mixing therefore
#' gives a uniform EDR between \eqn{\alpha} and 1 conditional on some
#' non-null studies. The all-null case adds a point at \eqn{\alpha}.
#' This prior can favor true nulls over very weak effects.
#'
#' For each power value the model solves for the nonnegative normal mean
#' giving that two-sided power. If the two rejection tails have probabilities
#' \eqn{p} and \eqn{q}, EDR is the population mean of \eqn{p+q}. ERR is
#' the population mean of \eqn{p^2+q^2} divided by EDR. This is the chance
#' that an independent replication with the same power is significant in
#' the original direction, given original significance.
#'
#' @section Results and diagnostics:
#' [summary.zcurve()] reports posterior means and equal-tailed credible
#' intervals. Use \code{all = TRUE} to also report the following measures.
#' \code{pi0} is the population null fraction, \code{Z0} is
#' the fraction among significant results, and \code{w} is the reporting
#' ratio when applicable. \code{summary(fit)$model$population} gives the
#' posterior probabilities for All null, Mixed and All alternative, in that order.
#' \code{summary(fit, type = "models")} compares their prior and posterior
#' weights and conditional means. Use \code{summary(fit, model = "mixed")}
#' for credible intervals within the mixed population or
#' [power_distribution()] to summarize the population distribution.
#' With \code{all = TRUE}, the usual additional z-curve indices are
#' transformed draw by draw. The expected and missing counts are
#' extrapolations from significant results, not estimates of absolute
#' reporting probabilities.
#'
#' Integration uses continuous stick breaking, folding a remainder below
#' \eqn{10^{-12}} into the last atom. The reporting weight is integrated
#' out during fitting and recovered conditionally. The weighted joint
#' posterior is in \code{fit$fit$posterior}. Use its \code{probability}
#' column as weights. No bootstrap or interval adjustment is applied.
#'
#' @section Numerical precision:
#' Each continuous population model uses one sequential Monte Carlo
#' calculation with multinomial resampling. The All null calculation
#' is deterministic. \code{summary(fit)$mcse} gives approximate Monte Carlo
#' standard errors for the model-averaged posterior means, model probabilities
#' and log evidence. They quantify numerical uncertainty, separate from the
#' posterior credible intervals. They do not cover interval endpoints,
#' conditional estimates or the power distribution.
#'
#' The estimator groups particles by their original ancestor and propagates
#' uncertainty in each model's evidence through model averaging. It uses
#' the corrected Lee and Whiteley formula and is approximate for adaptive
#' temperature steps. A negative variance estimate in either model
#' makes the numerical precision check fail.
#'
#' \code{summary(fit)$diagnostics} includes the number of surviving families
#' and their effective number (one divided by the sum of squared family
#' shares). The fit warns and sets \code{fit$converged} to \code{FALSE} if
#' errors are unavailable or a continuous model has fewer than 20 effective
#' families. Very large retained magnitudes can make the sampler miss
#' substantial posterior mass even with many surviving families. If the
#' fitting bound allows an exact score or lower limit of 20 or more, the
#' fit also warns. Both cutoffs are practical safeguards. When a check
#' fails, Monte Carlo errors are withheld and estimates may be unstable.
#' Check the upper fitting bound, increase \code{particles} and compare
#' another seed for difficult fits.
#'
#' @references
#' Lee, A. and Whiteley, N. (2018). Variance estimation in the particle
#' filter. \doi{10.1093/biomet/asy028}. Correction (2020),
#' \doi{10.1093/biomet/asaa001}.
#'
#' James, L. F. (2005). Functionals of Dirichlet processes, the
#' Cifarelli-Regazzini identity and Beta-Gamma processes.
#' \doi{10.1214/009053604000001237}.
#'
#' Andrews, I. and Kasy, M. (2019). Identification of and correction for
#' publication bias. \doi{10.1257/aer.20180310}.
#'
#' @examples
#' \dontrun{
#' set.seed(42)
#' z <- rnorm(200, 1.5)
#' fit <- zcurve(z, method = "Bayes", control = list(selection = "reported"))
#' summary(fit)
#' summary(fit, type = "models")
#' summary(fit, model = "mixed")
#' summary(fit)$mcse
#' power_distribution(fit, at = c(.05, .2, .5, .8))
#' plot(fit, CI = TRUE)
#' plot(fit, type = "ncp", binwidth = .25, annotation = TRUE)
#' plot(fit, type = "power")
#' plot(fit, type = "edr", CI = TRUE, annotation = TRUE)
#' zcurve(z, method = "Bayes", control = list(selection = "significant"))
#' zcurve(z, method = "Bayes", control = list(selection = "strata"))
#' keep <- abs(z) >= qnorm(.975)
#' zcurve(z[keep], method = "Bayes",
#'        control = list(selection = "counts", n_nonsignificant = sum(!keep)))
#' }
#' @name control_Bayes
#' @seealso [zcurve()], [power_distribution()]
NULL

.zcurve_Bayes.control <- function(control){
  defaults <- list(
    selection          = "reported",
    n_nonsignificant   = NULL,
    sig_level          = .05,
    b                  = 6,
    weight             = NULL,
    weight_shape       = 1,
    prior_no_selection = 0,
    prior_all_null     = 1/3,
    particles          = 2048L,
    sweeps             = 6L
  )

  if(is.null(control)) control <- list()
  if("runs" %in% names(control))
    stop("Remove 'runs'. Bayesian fits use one run per continuous population model.", call. = FALSE)
  if(!is.list(control) || length(names(control)) != length(control) ||
     anyDuplicated(names(control)) || any(!names(control) %in% names(defaults)))
    stop("Supply unique, named Bayesian options. See ?control_Bayes.", call. = FALSE)

  x <- defaults
  x[names(control)] <- lapply(control, unname)
  modes <- c("reported", "significant", "counts", "strata")
  if(!is.character(x$selection) || length(x$selection) != 1L || !x$selection %in% modes)
    stop("'selection' must be 'reported', 'significant', 'counts' or 'strata'.", call. = FALSE)

  check <- function(key, lower, upper, whole = FALSE){
    value <- x[[key]]
    if(!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
       value < lower || value > upper || (whole && value != floor(value)))
      stop("Invalid Bayesian control '", key, "'. See ?control_Bayes.", call. = FALSE)
  }
  check("particles", 32, .Machine$integer.max, TRUE)
  check("sweeps", 1, .Machine$integer.max, TRUE)
  check("sig_level", .Machine$double.eps, 1 - .Machine$double.eps)
  check("prior_all_null", 0, 1)
  check("prior_no_selection", 0, 1)
  check("weight_shape", .Machine$double.eps, Inf)
  if(!is.null(x$n_nonsignificant)){
    if(x$selection != "counts")
      stop("'n_nonsignificant' requires selection = 'counts'.", call. = FALSE)
    check("n_nonsignificant", 0, .Machine$integer.max, TRUE)
  }

  if(!is.null(x$weight)) check("weight", 0, 1)
  has_prior <- any(c("weight_shape", "prior_no_selection") %in% names(control))
  if(!.bayes_uses_weight(x) && ("weight" %in% names(control) || has_prior))
    stop("Conditional sampling removes the reporting weight. Omit weight options.", call. = FALSE)
  if(!is.null(x$weight) && has_prior)
    stop("A fixed 'weight' cannot be combined with a reporting prior.", call. = FALSE)
  if(x$selection == "significant") x$weight <- 0
  if(x$selection == "strata" || x$prior_no_selection == 1) x$weight <- 1

  x$a <- stats::qnorm(x$sig_level / 2, lower.tail = FALSE)
  if(!is.numeric(x$b) || length(x$b) != 1L || is.na(x$b) || x$b <= x$a)
    stop("Bayesian 'b' must exceed the significance cutoff.", call. = FALSE)
  x
}

# The two conditional designs remove the relative reporting probability.
.bayes_uses_weight <- function(control){
  control$selection %in% c("reported", "counts")
}

# Equal bounds denote an exact score. Pool only identical observations.
.bayes_observations <- function(lower, upper){
  if(!length(lower)) return(matrix(numeric(), nrow = 0, ncol = 3))
  index <- order(lower, upper)
  lower <- lower[index]
  upper <- upper[index]
  # Compare adjacent values directly so repeated infinite endpoints match.
  n <- length(lower)
  first <- which(c(TRUE, lower[-1L] != lower[-n] | upper[-1L] != upper[-n]))
  cbind(lower[first], upper[first], diff(c(first, n + 1L)))
}

# Classify before conditioning. A full-range report in a stratum can still
# inform its relative frequency even though its conditional likelihood is one.
.bayes_input <- function(z, lb, ub, control){
  a <- control$a
  b <- control$b
  if(anyNA(z) || (is.infinite(b) && any(!is.finite(z))))
    stop("Bayesian fits require non-missing scores and finite scores when b = Inf.", call. = FALSE)

  z <- .snap_z_cutoff(.snap_z_cutoff(z, a), b)
  lb <- .snap_z_cutoff(lb, a)
  ub <- .snap_z_cutoff(ub, a)
  if(length(lb) != length(ub) || anyNA(lb) || anyNA(ub) || any(lb >= ub))
    stop("Censoring intervals require paired lower and upper bounds with lower < upper.", call. = FALSE)
  if(any(lb < a & ub > a))
    stop("A Bayesian censoring interval crosses the significance cutoff. ",
         "Supply bounds on one side.", call. = FALSE)

  # Protect a p-to-z round trip at b without collapsing narrow intervals.
  lower_b <- .snap_z_cutoff(lb, b)
  upper_b <- .snap_z_cutoff(ub, b)
  snap <- lower_b < upper_b
  lb[snap] <- lower_b[snap]
  ub[snap] <- upper_b[snap]

  # Coarsen observations, never the population distribution. Keep the
  # original data on the fit and integrate tail events as ordinary intervals.
  lower <- c(z, lb)
  upper <- c(z, ub)
  high <- lower >= b & upper > b
  lower[high] <- b
  upper[upper > b] <- Inf

  significant <- lower >= a
  n_obs <- length(lower)
  n_sig <- sum(significant)
  if(!is.null(control$n_nonsignificant)){
    if(n_sig != n_obs)
      stop("Supply either nonsignificant reports or 'n_nonsignificant', not both.", call. = FALSE)
    if(control$n_nonsignificant > .Machine$integer.max - n_obs)
      stop("Too many reports.", call. = FALSE)
    n_obs <- n_obs + control$n_nonsignificant
  }
  if(!n_obs || (!n_sig && control$selection == "significant"))
    stop("No test statistics available for the requested Bayesian fit.", call. = FALSE)

  n_low <- if(control$selection == "significant") 0L else n_obs - n_sig
  if(isTRUE(control$weight == 0) && n_low > 0)
    stop("A zero reporting weight is incompatible with nonsignificant reports. ",
         "To condition on significance use selection = 'significant'.", call. = FALSE)
  if(!n_low && .bayes_uses_weight(control) && is.null(control$weight))
    warning("All reports are significant. If filtered by design, use selection = 'significant'.",
            call. = FALSE)

  # The counts design retains the frequency below the cutoff but drops
  # individual magnitudes. The significant design drops both.
  keep <- significant | !control$selection %in% c("significant", "counts")
  list(
    obs        = .bayes_observations(lower[keep], upper[keep]),
    z          = z,
    intervals  = data.frame(lb = as.numeric(lb), ub = as.numeric(ub)),
    n_obs      = n_obs,
    n_sig      = n_sig,
    n_low      = n_low,
    high       = sum(high),
    count_only = if(control$selection == "counts") n_low else 0L
  )
}

# Gauss-Legendre on [0,1] for samples with too few significant results
# for the incomplete-beta identity in the marginal reporting likelihood.
.bayes_quadrature <- function(n = 32L){
  i <- seq_len(n - 1L)
  a <- matrix(0, n, n)
  a[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(a + t(a), symmetric = TRUE)
  list(nodes = (e$values + 1) / 2, weights = e$vectors[1, ]^2)
}

.bayes_means <- function(post){
  fields <- intersect(c("ERR", "EDR", "Z0", "pi0", "w"), names(post))
  vapply(post[fields], stats::weighted.mean, numeric(1), w = post$probability)
}

.bayes_population_prior <- function(control){
  other <- (1 - control$prior_all_null) / 2
  c(all_null = control$prior_all_null, mixed = other, all_alternative = other)
}

.bayes_population_probs <- function(post){
  vapply(names(.bayes_labels), function(model){
    sum(post$probability[post$population == model])
  }, numeric(1))
}

# A draw indexes one row in the stacked atom matrices. The two possible
# reporting mechanisms for that draw share its atoms and its SMC ancestor.
.bayes_draws <- function(fit, model, draw, weight, control){
  alpha <- control$sig_level
  post <- data.frame(
    draw        = draw,
    probability = 1 / length(draw),
    population  = model,
    ERR         = fit$joint / fit$power,
    EDR         = fit$power,
    pi0         = fit$pi0,
    Z0          = alpha * fit$pi0 / fit$power
  )
  if(.bayes_uses_weight(control)){
    post$w <- fit$w
    if(control$prior_no_selection > 0 && control$prior_no_selection < 1){
      equal <- post
      equal$w <- 1
      equal$probability <- post$probability * fit$point
      post$probability <- post$probability * (1 - fit$point)
      post <- rbind(post, equal)
    }
  }

  # Save the within-model mass even when the posterior model weight
  # underflows. Conditional summaries remain available in that case.
  post <- post[post$probability > 0, , drop = FALSE]
  post$conditional_probability <- post$probability
  post$probability <- weight * post$probability
  post
}

# Report continuous models in display order. All null has no SMC diagnostics.
.bayes_sampled_models <- function(fits){
  intersect(c("mixed", "all_alternative"), names(fits))
}

.bayes_diagnostics <- function(fits, post, estimates, log_evidence){
  probs <- .bayes_population_probs(post)
  names(probs) <- paste0("p_", names(probs))
  stats <- c(estimates, probs, log_evidence = log_evidence)
  if("w" %in% names(post))
    stats <- c(stats, p_unbiased = sum(post$probability[post$w == 1]))

  for(model in .bayes_sampled_models(fits)){
    fit <- fits[[model]]
    n <- length(fit$ancestors)
    counts <- tabulate(fit$ancestors, n)
    stats[paste0("log_evidence_", model)]       <- fit$log_evidence
    stats[paste0("stages_", model)]             <- fit$stages
    stats[paste0("acceptance_", model)]         <- fit$acceptance
    stats[paste0("families_", model)]           <- sum(counts > 0)
    stats[paste0("effective_families_", model)] <- 1 / sum((counts / n)^2)
  }
  stats
}

.bayes_run <- function(x, control){
  # Sample All alternative before Mixed for reproducibility. All null is analytic.
  prior <- rev(.bayes_population_prior(control))
  prior <- prior[prior > 0]
  sampler <- c(control, .bayes_quadrature())
  fits <- lapply(names(prior), function(model){
    .zcurve_bayes_RCpp(x$obs, x$n_sig, x$n_low, x$count_only, sampler, model)
  })
  names(fits) <- names(prior)

  # Normalize the prior-weighted evidences on the log scale.
  log_mass <- log(prior) + vapply(fits, "[[", numeric(1), "log_evidence")
  weights <- exp(log_mass - max(log_mass))
  log_evidence <- max(log_mass) + log(sum(weights))
  weights <- weights / sum(weights)

  n <- control$particles
  posts <- lapply(seq_along(fits), function(i){
    draw <- (i - 1L) * n + seq_len(n)
    .bayes_draws(fits[[i]], names(fits)[i], draw, weights[[i]], control)
  })
  post <- do.call(rbind, posts)
  rownames(post) <- NULL
  estimates <- .bayes_means(post)
  stats <- .bayes_diagnostics(fits, post, estimates, log_evidence)
  list(fits = fits, post = post, estimates = estimates, stats = stats)
}

# Models may retain different numbers of atoms. Pad the shorter matrices
# with zero mass so the same draw index addresses both locations and masses.
.bayes_stack <- function(fits, field){
  matrices <- lapply(fits, "[[", field)
  width <- max(vapply(matrices, ncol, integer(1)))
  padded <- lapply(matrices, function(x){
    cbind(x, matrix(0, nrow(x), width - ncol(x)))
  })
  do.call(rbind, padded)
}

.zcurve_Bayes <- function(object, z, lb, ub, control){
  x <- .bayes_input(z, lb, ub, control)
  run <- .bayes_run(x, control)

  object$control        <- control
  object$data           <- x$z
  object$data_censoring <- x$intervals
  object$N_obs          <- x$n_obs
  object$N_sig          <- x$n_sig
  object$N_high         <- x$high
  object$N_used         <- x$n_sig + x$n_low
  object$fit <- list(
    mu          = .bayes_stack(run$fits, "mu"),
    mass        = .bayes_stack(run$fits, "mass"),
    posterior   = run$post,
    diagnostics = rbind(run$stats),
    mcse        = .bayes_mcse(run)
  )

  object$coefficients <- run$estimates
  object$fit$issue <- .bayes_mcse_issue(object$fit$mcse, object$fit$diagnostics, max(0, x$obs[, 1]))
  object$converged <- is.null(object$fit$issue)
  if(!object$converged){
    object$fit$mcse[] <- NA_real_
    warning(object$fit$issue, call. = FALSE)
  }
  class(object) <- "zcurve"
  object
}

# Lee & Whiteley (2018), equation 4. For N initial particles, t resampling
# steps and one row per surviving family, F contains the sums of weighted
# contributions. The correction accounts for t+1 generations, including
# initialization. This is an approximation for adaptive temperature steps.
.bayes_family_variance <- function(F, n, stages){
  correction <- expm1(-(stages + 1) * log1p(-1 / n))
  squares <- colSums(F^2)
  squares + correction * (squares - colSums(F)^2)
}

.bayes_mcse <- function(run){
  p <- run$post
  measures <- p[intersect(c("ERR", "EDR", "pi0", "Z0", "w"), names(p))]
  for(m in names(.bayes_labels))
    measures[[paste0("p_", m)]] <- as.numeric(p$population == m)
  if("w" %in% names(p)) measures$p_unbiased <- as.numeric(p$w == 1)

  # Linearize the ratio of the sum of unnormalized model integrals to
  # the total evidence. Center at the pooled mean to include uncertainty
  # in model probabilities and its covariance with within-model estimates.
  values <- sweep(as.matrix(measures), 2, run$stats[names(measures)], "-")
  values <- cbind(values, log_evidence = 1) * p$probability
  # A small but representable model probability can underflow when squared.
  scale <- apply(abs(values), 2, max)
  scale[scale == 0] <- 1
  values <- sweep(values, 2, scale, "/")
  variance <- stats::setNames(numeric(ncol(values)), colnames(values))
  # The ancestor vector uses the same stacked draw indices as mu and mass.
  families <- lapply(run$fits, "[[", "ancestors")
  n <- length(families[[1]])
  if(!n || any(lengths(families) != n))
    stop("Expected one ancestor entry per Bayesian draw in every model.", call. = FALSE)
  ancestors <- unlist(families, use.names = FALSE)
  for(model in .bayes_sampled_models(run$fits)){
    fit <- run$fits[[model]]
    rows <- which(p$population == model)
    family <- ancestors[p$draw[rows]]
    F <- rowsum(values[rows, , drop = FALSE], family, reorder = FALSE)
    if(nrow(F) < 2L) return(variance * NA_real_)
    component <- .bayes_family_variance(F, n, fit$stages)
    # Do not let a positive contribution hide a negative variance estimate
    # from another model.
    component[component < 0] <- NA_real_
    variance <- variance + component
  }
  scale * sqrt(variance)
}

# Family diversity is a diagnostic for the MCSE, not a precision target.
.bayes_mcse_issue <- function(mcse, diagnostics, largest = 0){
  effective <- diagnostics[, startsWith(colnames(diagnostics), "effective_families_")]
  if(length(effective) && largest >= 20){
    problem <- "Extreme scores retained in the likelihood. Consider the default upper bound b = 6."
  }else if(any(effective < 20)){
    problem <- sprintf("Only %.1f effective particle families in one model.", min(effective))
  }else if(anyNA(mcse)){
    return(paste("Monte Carlo standard errors are unavailable because a variance estimate was negative.",
                 "Increase 'particles' and compare another seed. See summary(fit)$diagnostics."))
  }else{
    return(NULL)
  }
  paste(problem, "Estimates may be unreliable. Monte Carlo errors withheld.",
        "Increase 'particles' and compare another seed. See summary(fit)$diagnostics.")
}
