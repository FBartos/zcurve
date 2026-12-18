# Population average estimates of EDR and ERR.
#
# A population has 1 to 5 non-null means between 0 and 6 (uniform, sorted), Dirichlet(1.5) shares, and true nulls with
# probability .75 (uniform share). Candidate populations are weighted by the likelihood of the selected z-scores in (a, b],
# cubed, and by a prior that makes the population EDR Beta(.5, .5) on (.05, 1). Results above b = 6 have power 1, as in EM.
# EDR is averaged on the logit scale and ERR arithmetically, with the same weights.
.average_edges <- c(stats::qnorm(.975), seq(1.985, 2.5, .025), seq(2.6, 6, .1))

.zcurve_average.control <- function(control){
  whole <- function(x, min) is.numeric(x) && length(x) == 1 && is.finite(x) && x == round(x) && x >= min && x <= .Machine$integer.max
  if(is.null(control[["bank_size"]])) control$bank_size <- 5e5
  if(is.null(control[["bank_seed"]])) control$bank_seed <- 101
  if(is.null(control[["ess"]]))       control$ess       <- 1000
  if(is.null(control[["max_draws"]])) control$max_draws <- 1e5
  if(!whole(control$bank_size, 10000)) stop("'bank_size' must be a whole number of at least 10000.", call. = FALSE)
  if(!whole(control$bank_seed, 0))     stop("'bank_seed' must be a non-negative whole number.", call. = FALSE)
  if(!whole(control$ess, 1))           stop("'ess' must be a positive whole number.", call. = FALSE)
  if(!whole(control$max_draws, 0))     stop("'max_draws' must be a non-negative whole number.", call. = FALSE)
  if(!isTRUE(all.equal(c(control$sig_level, control$a, control$b), c(.05, stats::qnorm(.975), 6))) || control$type != 1 || any(control$sigma != 1))
    stop("The population average estimator requires the default 'sig_level', 'a', 'b', 'type' and 'sigma'.", call. = FALSE)
  control
}

# Evaluate expr with R's default generators seeded by seed, and leave the user's random state as it was.
.with_seed <- function(seed, expr){
  kind  <- RNGkind()
  state <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    suppressWarnings(do.call(RNGkind, as.list(kind)))
    if(is.null(state)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", state, envir = globalenv())
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
}

# The last bank is kept for the session: building the default one takes about a second and 0.14 GB.
.average_cache <- new.env(parent = emptyenv())
.average_bank  <- function(n, seed){
  key <- c(n, seed)
  if(!identical(.average_cache$key, key)){
    .average_cache$key <- .average_cache$bank <- NULL
    bank <- .with_seed(seed, {
      K  <- sample.int(5L, n, TRUE)
      z0 <- stats::runif(n) < .25
      .average_bank_RCpp(K, z0, matrix(stats::runif(n * 11), n), .average_edges)
    })
    prior <- .average_edr_density(.average_bank_edr_RCpp(bank))
    .average_bank_prior_RCpp(bank, prior$edr, prior$log_density)
    .average_cache$bank <- bank
    .average_cache$key  <- key
  }
  .average_cache$bank
}

# Smoothed histogram of the bank's EDR, which the prior divides out. The floor limits the weight of sparse bins.
.average_edr_density <- function(edr){
  breaks  <- c(.05, .05 + .95 * stats::plogis(seq(-8, 8, length.out = 101)), 1)
  width   <- diff(breaks)
  n       <- length(width)
  density <- tabulate(findInterval(edr, breaks, all.inside = TRUE), n) / (length(edr) * width)
  density <- .15 * density[c(1, 1:(n - 1))] + .7 * density + .15 * density[c(2:n, n)]
  list(edr = breaks[-(n + 1)] + width / 2, log_density = log(pmax(density, .01)))
}

# z: prepared z-scores, with results above b possibly coded Inf
.zcurve_average <- function(z, control){
  z      <- z[z > control$a]
  low    <- z[z <= control$b]
  # reported scores often equal a bin edge: roundoff (e.g. in p-values) must not move them to another bin
  for(edge in .average_edges) low <- .snap_z_cutoff(low, edge)
  bins   <- length(.average_edges) - 1
  # a score on an edge may have been rounded from either side, so it counts half in each bin
  counts <- (tabulate(findInterval(low, .average_edges, all.inside = TRUE), bins) +
             tabulate(findInterval(low, .average_edges, all.inside = TRUE, left.open = TRUE), bins)) / 2
  bank   <- .average_bank(control$bank_size, control$bank_seed)
  fit    <- .with_seed(control$bank_seed, .average_estimate_RCpp(bank, counts, mean(z > control$b), control$ess, as.integer(control$max_draws)))
  if(fit[["capped"]] == 1 && fit[["ess"]] < 100)
    warning(sprintf(paste0("The EDR and ERR estimates may be unstable: only %.0f effective populations after %.0f targeted draws. ",
                           "Increase 'max_draws', or try another 'bank_seed' to see how much the estimates change (see ?control_EM)."),
                    fit[["ess"]], fit[["draws"]]), call. = FALSE)
  fit
}
