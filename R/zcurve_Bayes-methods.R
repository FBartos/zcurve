# Summaries use the same normalized joint posterior for every functional.
.bayes_interval <- function(values, prob, level){
  index <- order(values)
  cumulative <- cumsum(prob[index])
  tail <- (1 - level) / 2
  targets <- c(tail, 1 - tail) * cumulative[length(cumulative)]
  limits <- vapply(targets, function(target){
    first <- which.max(cumulative >= target)
    values[index[first]]
  }, numeric(1))
  c(Estimate = sum(values * prob), l.CI = limits[1], u.CI = limits[2])
}

.bayes_level <- function(level){
  if(!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("'conf.level' must be between zero and one.", call. = FALSE)
}

.bayes_labels <- c(all_null = "All null", mixed = "Mixed", all_alternative = "All alternative")

.bayes_model <- function(model){
  if(is.null(model)) return(NULL)
  # Also accept display labels and the original "all" / "no" selectors.
  if(is.character(model) && length(model) == 1L && !is.na(model)){
    key <- chartr(" ", "_", tolower(model))
    if(key == "all") key <- "all_null"
    if(key == "no") key <- "all_alternative"
    if(key %in% names(.bayes_labels)) return(key)
  }
  stop("Use model = 'all_null', 'mixed' or 'all_alternative'.", call. = FALSE)
}

.bayes_posterior <- function(object){
  p <- object$fit$posterior
  # Read existing fits without refitting or changing their numerical results.
  p$population[p$population == "all"] <- "all_null"
  p$population[p$population == "no"] <- "all_alternative"
  p
}

.bayes_condition <- function(p, model){
  if(is.null(model)) return(p)
  p <- p[p$population == model, , drop = FALSE]
  if(!nrow(p)) stop("No draws for population model '", model, "' in this fit.", call. = FALSE)
  # Fits saved before conditional weights were stored have only joint weights.
  if(is.null(p$conditional_probability)){
    p$probability <- p$probability / sum(p$probability)
  }else{
    p$probability <- p$conditional_probability
  }
  p
}

.bayes_fields <- function(p, object, all){
  fields <- p[c("ERR", "EDR")]
  if(all){
    fields <- c(fields, p[intersect(c("pi0", "Z0", "w"), names(p))])
    fields[["Soric FDR"]] <- .get_Soric_FDR(p$EDR, object$control$sig_level)
    fields[["File Drawer R"]] <- .get_file_drawer_R(p$EDR)
    fields[["Expected N"]] <- .get_expected_N(p$EDR, object$N_sig)
    fields[["Missing N"]] <- .get_missing_N(p$EDR, object$N_sig, object$N_obs)
  }
  fields
}

.summary_Bayes <- function(object, type, all, round.coef, conf.level, model){
  .bayes_level(conf.level)
  prior <- .bayes_population_prior(object$control)
  model <- .bayes_model(model)
  p <- .bayes_posterior(object)
  cases <- .bayes_population_probs(p)

  if(type %in% c("model", "models")){
    if(!is.null(model)) stop("Omit 'model' when comparing all population models.", call. = FALSE)
    active <- names(prior)[prior > 0]
    means <- lapply(active, function(m){
      draws <- .bayes_condition(p, m)
      vapply(.bayes_fields(draws, object, all), stats::weighted.mean, numeric(1), w = draws$probability)
    })
    tab <- cbind(Prior = prior[active], Posterior = cases[active], do.call(rbind, means))
  }else{
    p <- .bayes_condition(p, model)
    if(startsWith(type, "res")){
      fields <- .bayes_fields(p, object, all)
      tab <- t(vapply(fields, .bayes_interval, numeric(3), prob = p$probability, level = conf.level))
    }else if(startsWith(type, "par")){
      tab <- .bayes_power_table(object, p, NULL, conf.level)
    }else{
      stop("Use type = 'results', 'parameters' or 'models'.", call. = FALSE)
    }
  }

  info <- list(
    method             = "Bayes",
    model              = object$control$selection,
    input_type         = object$input_type,
    N_all              = object$N_obs,
    N_high             = object$N_high,
    b                  = object$control$b,
    N_sig              = object$N_sig,
    N_used             = object$N_used,
    population         = cases,
    prior_population   = prior,
    conditional        = model,
    prior_no_selection = object$control$prior_no_selection,
    no_selection       = if("w" %in% names(p)) sum(p$probability[p$w == 1])
  )
  diagnostics <- object$fit$diagnostics
  if("p_no" %in% colnames(diagnostics)){
    # Original fits had names relative to the presence of nulls.
    cols <- sub("_no$", "_all_alternative", colnames(diagnostics))
    colnames(diagnostics) <- sub("^p_all$", "p_all_null", cols)
  }
  res <- list(
    call         = object$call,
    coefficients = tab,
    model        = info,
    converged    = object$converged,
    issue        = object$fit$issue,
    round.coef   = round.coef,
    diagnostics  = diagnostics
  )
  if(is.null(model) && !is.null(object$fit$mcse)) res$mcse <- object$fit$mcse
  attr(res, "conf.level") <- conf.level
  class(res) <- "summary.zcurve"
  res
}

.print_Bayes <- function(x){
  m <- x$model
  cat("Call:\n")
  print(x$call)
  cat("\nmodel: Bayesian non-parametric (", m$model, ")\n\n", sep = "")
  if(isTRUE(m$N_high > 0))
    cat(m$N_high, if(m$N_high == 1) " result" else " results",
        " above |z| = ", m$b, " treated as right-censored.\n\n", sep = "")
  tab <- round(x$coefficients, x$round.coef)
  compare <- "Posterior" %in% colnames(tab)
  if(compare){
    cat("Population model weights and conditional posterior means\n")
    rownames(tab) <- .bayes_labels[rownames(tab)]
    print(tab)
  }else{
    if(!is.null(m$conditional))
      cat("Population model: ", .bayes_labels[m$conditional], "\n", sep = "")
    if(is.data.frame(tab)) cat("Population probability of power at or below each cutoff\n")
    cat("Posterior means and ", format(100 * attr(x, "conf.level")), "% credible intervals\n", sep = "")
    print(tab)
    cat("\nPosterior population probabilities\n")
    cases <- m$population
    names(cases) <- .bayes_labels[names(cases)]
    print(round(cases, x$round.coef))
  }
  if(m$prior_no_selection > 0 && m$prior_no_selection < 1)
    cat("Posterior probability of equal reporting  ", round(m$no_selection, x$round.coef), "\n")
  if(isTRUE(x$converged) && !is.null(x$mcse) && !is.data.frame(tab)){
    se <- x$mcse[paste0("p_", names(.bayes_labels))]
    names(se) <- paste0("P(", .bayes_labels, ")")
    if(!compare) se <- c(x$mcse[c("ERR", "EDR")], se)
    cat("\nApproximate Monte Carlo SE\n")
    formatted <- formatC(se, format = "f", digits = max(4, x$round.coef))
    print(matrix(formatted, nrow = 1, dimnames = list("", names(se))), quote = FALSE, right = TRUE)
  }
  if(isFALSE(x$converged)){
    issue <- x$issue
    if(is.null(issue)) issue <- "Check the numerical diagnostics before interpreting this fit."
    cat("\n", issue, "\n", sep = "")
  }
  cat("\n")
  .print_zcurve_input(m, attr(x, "conf.level"))
  invisible(x)
}

#' Population distribution of study power
#'
#' Summarize the cumulative distribution of two-sided power before selection.
#' The distribution can have an atom at the significance level, corresponding
#' to true nulls. Cutoffs summarize the fitted continuous-location model.
#'
#' @param object A [zcurve()] fit using \code{method = "Bayes"}.
#' @param at Power cutoffs in the interval from zero to one. The default
#' includes the significance level.
#' @param conf.level Probability of the equal-tailed credible intervals.
#' @param model Optional population model, as in [summary.zcurve()].
#' @return A data frame of power cutoffs, posterior means and pointwise
#' credible limits for the population fraction with power at most each cutoff.
#' @seealso [control_Bayes]
#' @export
power_distribution <- function(object, at = NULL, conf.level = .95, model = NULL){
  if(!is.zcurve(object) || object$method != "Bayes")
    stop("A Bayesian z-curve fit is required.", call. = FALSE)
  .bayes_level(conf.level)
  p <- .bayes_condition(.bayes_posterior(object), .bayes_model(model))
  .bayes_power_table(object, p, at, conf.level)
}

# Both the CDF and the histogram use two-sided power before selection.
.bayes_atom_power <- function(object){
  mu <- object$fit$mu
  a <- object$control$a
  stats::pnorm(mu - a) + stats::pnorm(-mu - a)
}

# Each row of mass is conditional on a non-null study. Several posterior
# rows can point to that same distribution when reporting is averaged.
.bayes_alternative_mass <- function(p, mass, include){
  by_draw <- rowSums(mass * include)
  (1 - p$pi0) * by_draw[p$draw]
}

.bayes_power_table <- function(object, p, at, conf.level){
  alpha <- object$control$sig_level
  if(is.null(at)) at <- sort(unique(c(alpha, seq(.1, 1, .1))))
  if(!is.numeric(at) || !length(at) || any(!is.finite(at)) || any(at < 0 | at > 1))
    stop("Power cutoffs must lie in [0, 1].", call. = FALSE)

  power <- .bayes_atom_power(object)
  tab <- t(vapply(at, function(cutoff){
    if(cutoff < alpha){
      mass <- numeric(nrow(p))
    }else if(cutoff == alpha){
      mass <- p$pi0
    }else{
      mass <- p$pi0 + .bayes_alternative_mass(p, object$fit$mass, power <= cutoff)
    }
    .bayes_interval(mass, p$probability, conf.level)
  }, numeric(3)))
  data.frame(power = at, tab)
}
