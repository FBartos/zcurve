#' @title Fit a z-curve to clustered data
#' 
#' @description \code{zcurve_clustered} is used to fit z-curve models to 
#' clustered data. The function requires a data object created with the 
#' [zcurve_data()] function as the input (where id denotes clusters). 
#' Two different methods that account for clustering ar implemented via 
#' the EM model: \code{"w"} for down weighting the likelihood of the test 
#' statistics proportionately to the number of repetitions in the clusters, 
#' and \code{"b"} for a cluster bootstrap where clusters are resampled with 
#' replacement (keeping all of their test statistics) to estimate the CI.
#' The CI for \code{"w"} is also obtained with a cluster bootstrap that
#' resamples clusters with replacement. For \code{"b"}, [summary.zcurve()]
#' reports cluster-robust profile likelihood intervals where they are available
#' (exact z-scores, no censoring) and the cluster bootstrap intervals otherwise.
#' Censored reports use the same tail allocation as in [zcurve()]. For method
#' \code{"w"}, article size counts all precise reports and all censoring
#' intervals whose lower z bound reaches the start of the fitting range.
#' This includes significance-only intervals at the default cutoff, even
#' though those reports contribute zero to the conditional log-likelihood.
#'
#' Note that \code{"w"} gives each cluster the same total weight, so it
#' estimates the ERR and EDR of a typical cluster rather than of a typical
#' test. When the number of significant results in a cluster depends on its
#' power (e.g., high-powered articles report more significant results),
#' \code{"w"} underestimates the test-level ERR and EDR.
#' @param data an object created with [zcurve_data()] function.
#' @param method the method to be used for fitting. Possible options are
#' down weighting \code{"w"} and cluster bootstrap \code{"b"}. 
#' Defaults to \code{"w"}.
#' @param bootstrap the number of bootstraps for estimating CI. To skip
#' bootstrap specify \code{FALSE}.
#' @param parallel  whether the bootstrap should be performed in parallel.
#' Defaults to \code{FALSE}. The implementation is not completely stable
#' and might cause a connection error.
#' @param control additional options for the fitting algorithm more details in
#' \link[=control_EM]{control EM}.
#'
#'  
#' @references
#' \insertAllCited{}
#'
#' @return The fitted z-curve object
#'
#' @seealso [zcurve()], [summary.zcurve()], [plot.zcurve()], [control_EM], [control_density]
#' @export
zcurve_clustered <- function(data, method = "b", bootstrap = 1000, parallel = FALSE, control = NULL){
  
  warning("Please note that the clustering adjustment is an experimental feature.", immediate. = TRUE)
  
  if(!method %in% c("w", "b"))
    stop("Wrong method, select a supported option.")
  if(method == "b" && is.logical(bootstrap) && !bootstrap)
    stop("The cluster bootstrap method requires bootstrap.")
  
  # set bootstrap
  if(!is.numeric(bootstrap)){
    bootstrap <- FALSE
  }else if(bootstrap <= 0){
    bootstrap <- FALSE
  }
  
  if(!inherits(data, "zcurve_data")){
    stop("The 'data' input must be created by the `zcurve_data()` function. See `?zcurve_data()` for more information.")
  }
  
  data <- .fill_missing_id(data)
  
  # create results object
  object            <- NULL
  object$call       <- match.call()
  object$method     <- switch(method, "w" = "EM (weighted)", "b" = "EM (bootstrapped)")
  object$input_type <- "zcurve-data"
  
  # create control
  control <- .zcurve_EM.control(control)
  if(control$estimator == "average") stop("The population average estimator is not available for clustered fits.", call. = FALSE)
  if(control$type == 2) stop("Clustered EM requires fixed component means.", call. = FALSE)
  
  # significance cutoff for counting significant results (independent of the fitting range)
  z_sig <- stats::qnorm(control$sig_level/2, lower.tail = FALSE)
  
  ### prepare data
  z  <- .p_to_z(data$precise$p)
  bounds <- .censored_z_bounds(data$censored)
  lb <- bounds$lb
  ub <- bounds$ub
  object$N_obs <- length(z) + length(lb)
  object$N_sig <- sum(.snap_z_cutoff(z, z_sig) >= z_sig) +
    sum(.snap_z_cutoff(bounds$reported, z_sig) >= z_sig)

  prepared <- .prepare_censoring(z, lb, ub, control, data$precise$id, data$censored$id)
  object$N_used <- sum(prepared$z > control$a) + sum(prepared$informative)
  .check_fitting_sample(prepared, control, object$N_obs, object$N_sig)
  # Retain full-range rows here: article sizes set the weights and whole
  # articles are resampled. The shared EM kernel skips their likelihood terms.
  object$data <- prepared$z
  object$tail_at_b <- prepared$tail_at_b
  z <- prepared$fit_z
  object$data_id <- z_id <- prepared$z_id
  object$data_censoring <- prepared$intervals
  lb <- prepared$intervals$lb
  ub <- prepared$intervals$ub
  b_id <- prepared$intervals$id
  if(any(prepared$informative)) control$type <- 3
  object$control <- control
  # use appropriate algorithm
  if(method == "b"){
    fit_b <- .zcurve_EM_b(z = z, z_id = z_id, lb = lb, ub = ub, b_id = b_id, control = control, bootstrap = bootstrap, parallel = parallel)
    fit   <- fit_b$fit
  }else if(method == "w"){
    fit   <- .zcurve_EM_w(z = z, z_id = z_id, lb = lb, ub = ub, b_id = b_id, control = control)
  }
  object$fit <- fit
  
  # check convergence
  object$converged <- ifelse(fit$iter < control$max_iter, TRUE, FALSE)
  
  
  # do bootstrap
  if(bootstrap != FALSE){
    if(method == "b"){
      fit_boot <- fit_b$fit_boot
    }else if(method == "w"){
      if(parallel){
        fit_boot <- .zcurve_EM_w_boot.par(z = z, z_id = z_id, lb = lb, ub = ub, b_id = b_id, control = control, fit = fit, bootstrap = bootstrap) 
      }else{
        fit_boot <- .zcurve_EM_w_boot(z = z, z_id = z_id, lb = lb, ub = ub, b_id = b_id, control = control, fit = fit, bootstrap = bootstrap)  
      }
    }
    limit <- Inf
    if(any(is.infinite(ub) & prepared$informative))
      limit <- if(method == "b") control$max_iter else control$max_iter_boot
    object$boot <- .check_bootstrap_draws(fit_boot, limit)
  }
  
  
  # estimates
  object$coefficients <- .get_estimates(mu = fit$mu, weights = fit$weights, prop_high = fit$prop_high, sig_level = control$sig_level, a = control$a)
  
  
  # boot estimates
  if(!is.null(object$boot)){
    object$coefficients_boot <- data.frame(t(sapply(1:bootstrap, function(i){
      .get_estimates(mu = fit_boot$mu[i,], weights = fit_boot$weights[i,], prop_high = fit_boot$prop_high[i], sig_level = control$sig_level, a = control$a)
    })))
  }
  
  
  object <- .drop_undefined_weights(object)
  
  # fits without a version predate the stored profile intervals
  object$version    <- unname(getNamespaceVersion("zcurve"))
  object$profile_CI <- .zcurve_EM_profile(object)
  
  class(object) <- c("zcurve", "zcurve.clustered")
  return(object)
}

# A result without an article ID is its own article. Exact and censored results share the IDs.
.fill_missing_id <- function(data){
  n_precise <- length(data$precise$id)
  id        <- c(data$precise$id, data$censored$id)
  missing   <- is.na(id)
  if(!any(missing)) return(data)
  warning(sum(missing), " results have no article ID and are treated as separate articles.", call. = FALSE)
  id[missing] <- max(id, 0, na.rm = TRUE) + seq_len(sum(missing))
  data$precise$id  <- id[seq_len(n_precise)]
  data$censored$id <- id[n_precise + seq_along(data$censored$id)]
  data
}

.zcurve_EM_b          <- function(z, z_id, lb, ub, b_id, control, bootstrap, parallel){
  
  # get starting value z-curves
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
  
  # fit final z-curve
  data_index <- rbind(
    data.frame(
      z    = z,
      lb   = rep(NA, length(z)),
      ub   = rep(NA, length(z)),
      id   = z_id,
      type = rep(1, length(z))
    ),
    data.frame(
      z    = rep(NA, length(lb)),
      lb   = lb,
      ub   = ub,
      id   = b_id,
      type = rep(2, length(lb))
    )
  )
  
  

  if(parallel){
    
    core_load    <- .bootstrap_core_load(bootstrap)
    cores        <- length(core_load)
    initial_seed <- sample(.Machine$integer.max, 1)

    cl <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, {library("zcurve")})
    parallel::clusterExport(cl, c("fit_start", "control", "data_index", "core_load", "initial_seed"), envir = environment())
    fit <- parallel::parLapplyLB(cl, 1:cores, function(i){
      
      set.seed(initial_seed + i)
      
      fit <- list()
      for(i in 1:core_load[i]){
        
        boot_data <- .boot_id(data_index)
        
        fit[[i]]  <- .zcurve_EMc_fit_fast_RCpp(x          = boot_data$z[boot_data$type == 1],
                                               lb         = boot_data$lb[boot_data$type == 2],
                                               ub         = boot_data$ub[boot_data$type == 2],
                                               mu         = fit_start$mu[which.max(fit_start$Q),],
                                               sigma      = control$sigma,
                                               theta      = fit_start$weights[which.max(fit_start$Q),],
                                               a          = control$a,
                                               b          = control$b,
                                               sig_level  = control$sig_level,
                                               max_iter   = control$max_iter,
                                               criterion  = control$criterion)
        
      }
      
      return(fit)
    })
    fit <- do.call(c, fit)
    
  }else{
    
    fit <- list()
    for(i in 1:bootstrap){
      
      boot_data <- .boot_id(data_index)
      
      fit[[i]]  <- .zcurve_EMc_fit_fast_RCpp(x          = boot_data$z[boot_data$type == 1],
                                             lb         = boot_data$lb[boot_data$type == 2],
                                             ub         = boot_data$ub[boot_data$type == 2],
                                             mu         = fit_start$mu[which.max(fit_start$Q),],
                                             sigma      = control$sigma,
                                             theta      = fit_start$weights[which.max(fit_start$Q),],
                                             a          = control$a,
                                             b          = control$b,
                                             sig_level  = control$sig_level,
                                             max_iter   = control$max_iter,
                                             criterion  = control$criterion)
      
    }
  }
  
  fit_boot = list(
    "mu"         = do.call(rbind, lapply(fit, function(f) f[["mu"]])),
    "weights"    = do.call(rbind, lapply(fit, function(f) f[["weights"]])),
    "prop_high"  = do.call(c, lapply(fit, function(f) f[["prop_high"]])),
    "Q"          = do.call(c, lapply(fit, function(f) f[["Q"]])),
    "iter"       = do.call(c, lapply(fit, function(f) f[["iter"]]))
  )
  
  # point estimate from all results
  fit_all <- .zcurve_EMc_fit_fast_RCpp(x          = z,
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

  return(
    list(
      fit =      list(
        "mu"         = fit_all$mu,
        "weights"    = fit_all$weights,
        "prop_high"  = fit_all$prop_high,
        "Q"          = fit_all$Q,
        "iter"       = fit_all$iter,
        "iter_start" = fit_start$iter[which.max(fit_start$Q)]
      ),
      fit_boot = fit_boot
    )
  )
}
.zcurve_EM_w          <- function(z, z_id, lb, ub, b_id, control){
  
  # get starting value z-curves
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
  
  # compute weights
  id_freq    <- table(c(z_id, b_id))
  id_weights <- data.frame(
    id = names(id_freq),
    w  = 1/as.vector(id_freq)
  ) 
  
  # fit final z-curve
  fit  <- .zcurve_EMc_fit_fast_w_RCpp(x          = z,
                                      x_w        = id_weights$w[match(z_id, id_weights$id)],
                                      lb         = lb,
                                      ub         = ub,
                                      b_w        = id_weights$w[match(b_id, id_weights$id)],
                                      mu         = fit_start$mu[which.max(fit_start$Q),],
                                      sigma      = control$sigma,
                                      theta      = fit_start$weights[which.max(fit_start$Q),],
                                      a          = control$a,
                                      b          = control$b,
                                      sig_level  = control$sig_level,
                                      max_iter   = control$max_iter,
                                      criterion  = control$criterion)
  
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
.zcurve_EM_w_boot     <- function(z, z_id, lb, ub, b_id, control, fit, bootstrap){
  
  # compute weights
  id_freq    <- table(c(z_id, b_id))
  id_weights <- data.frame(
    id = names(id_freq),
    w  = 1/as.vector(id_freq)
  ) 
  
  x_w <- id_weights$w[match(z_id, id_weights$id)]
  b_w <- id_weights$w[match(b_id, id_weights$id)]
  
  # rows of each article's precise and censored results
  z_rows <- split(seq_along(z),  factor(z_id, levels = id_weights$id))
  b_rows <- split(seq_along(lb), factor(b_id, levels = id_weights$id))

  # cluster bootstrap: resample articles with replacement, keeping all of their
  # results and their original weights
  fit_boot <- list()
  for(i in 1:bootstrap){

    boot_id <- sample(id_weights$id, replace = TRUE)
    z_i     <- unlist(z_rows[boot_id], use.names = FALSE)
    b_i     <- unlist(b_rows[boot_id], use.names = FALSE)

    fit_boot[[i]] <- .zcurve_EMc_fit_fast_w_RCpp(x         = z[z_i],
                                                 x_w       = x_w[z_i],
                                                 lb        = lb[b_i],
                                                 ub        = ub[b_i],
                                                 b_w       = b_w[b_i],
                                                 mu        = fit$mu,
                                                 sigma     = control$sigma,
                                                 theta     = fit$weights,
                                                 a         = control$a,
                                                 b         = control$b,
                                                 sig_level = control$sig_level,
                                                 max_iter  = control$max_iter_boot,
                                                 criterion = control$criterion_boot)
  }

  return(
    list(
      "mu"        = do.call(rbind, lapply(fit_boot, function(f) f[["mu"]])),
      "weights"   = do.call(rbind, lapply(fit_boot, function(f) f[["weights"]])),
      "Q"         = do.call(c,     lapply(fit_boot, function(f) f[["Q"]])),
      "prop_high" = do.call(c,     lapply(fit_boot, function(f) f[["prop_high"]])),
      "iter"      = do.call(c,     lapply(fit_boot, function(f) f[["iter"]]))
    )
  )
  
}
.zcurve_EM_w_boot.par <- function(z, z_id, lb, ub, b_id, control, fit, bootstrap){
  
  core_load    <- .bootstrap_core_load(bootstrap)
  cores        <- length(core_load)
  initial_seed <- sample(.Machine$integer.max, 1)

  cl <- parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, {library("zcurve")})
  parallel::clusterExport(cl, c("z", "z_id", "lb", "ub", "b_id", "control", "fit", "bootstrap", "core_load", "initial_seed"), envir = environment())
  fit_boot <- parallel::parLapplyLB(cl, 1:cores, function(i){
    set.seed(initial_seed + i)
    return(.zcurve_EM_w_boot(z, z_id, lb, ub, b_id, control, fit, core_load[i]))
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

.boot_id <- function(data){
  
  # resample articles with replacement, keeping all results of each drawn article
  unique_id <- unique(data$id)
  boot_id   <- unique_id[sample.int(length(unique_id), replace = TRUE)]

  rows <- unlist(lapply(boot_id, function(id) which(data$id == id)))

  return(data[rows, ])
}
