# Predict a reported score for each posterior draw. Keep the two sides of
# the reporting step separate, including their pointwise credible limits.
.bayes_curves <- function(x, upper, CI, extrapolate){
  p <- x$fit$posterior
  a <- x$control$a
  D <- p$EDR
  if(x$control$selection == "strata"){
    fraction <- x$N_sig / x$N_obs
    high <- fraction / D
    low <- if(fraction == 1) 0 else (1 - fraction) / (1 - D)
  }else{
    w <- if(is.null(p$w)) 0 else p$w
    high <- 1 / (D + w * (1 - D))
    # Counts identify no within-stratum shape below the threshold.
    low <- if(x$control$selection == "counts") 0 else w * high
  }

  mu <- x$fit$mu
  grid <- function(z, scale, region){
    mat <- t(vapply(z, function(y){
      dens <- stats::dnorm(mu - y) + stats::dnorm(mu + y)
      pos <- rowSums(x$fit$mass * dens)
      f <- (2 * stats::dnorm(y) * p$pi0 + (1 - p$pi0) * pos[p$draw]) * scale
      if(CI) return(.bayes_interval(f, p$probability, .95))
      c(Estimate = sum(f * p$probability), l.CI = NA_real_, u.CI = NA_real_)
    }, numeric(3)))
    data.frame(z = z, mat, region = region)
  }

  below <- seq(0, a, length.out = 61)
  above <- seq(a, upper, length.out = 141)
  lines <- grid(above, high, "significant")
  if(any(low > 0)) lines <- rbind(grid(below, low, "nonsignificant"), lines)
  if(extrapolate && !isTRUE(all.equal(low, high)))
    lines <- rbind(lines, grid(below, high, "extrapolated"))
  lines
}

.plot_Bayes <- function(x, plot_type, CI, extrapolate, annotation, main, xlab, ylab,
                        xlim, ylim, cex.axis, cex.lab, x.anno, y.anno, cex.anno){
  a <- x$control$a
  z <- x$data
  if(x$control$selection %in% c("significant", "counts")) z <- z[z >= a]

  # Older fits had no upper bound. Never plot censored tail scores as
  # exact values or pile them up in the last bin. They remain in N_used.
  upper <- x$control$b
  if(is.null(upper) || !is.finite(upper)) upper <- max(c(6, a + 1, z, xlim))
  z <- z[z <= upper]
  if(is.null(xlim)) xlim <- c(0, upper)
  curves <- .bayes_curves(x, upper, CI, extrapolate)

  bars <- data.frame()
  if(length(z) && !nrow(x$data_censoring)){
    # The cutoff belongs to the significant stratum.
    breaks <- unique(c(seq(0, a, length.out = 11), seq(a, upper, length.out = 26)))
    h <- graphics::hist(z, breaks = breaks, right = FALSE, plot = FALSE)
    height <- h$counts / (x$N_used * diff(breaks))
    bars <- data.frame(lo = head(breaks, -1), hi = breaks[-1], height = height)
  }
  if(is.null(ylim)) ylim <- c(0, 1.12 * max(c(curves$Estimate, curves$u.CI, bars$height), na.rm = TRUE))

  if(annotation){
    tab <- summary(x)$coefficients
    labels <- vapply(c("EDR", "ERR"), function(k){
      if(CI) sprintf("%s %.2f [%.2f, %.2f]", k, tab[k, 1], tab[k, 2], tab[k, 3])
      else sprintf("%s %.2f", k, tab[k, 1])
    }, character(1))
    ax <- x.anno * upper
    ay <- y.anno[1:2] * ylim[2]
  }

  color <- "#006D77"
  if(plot_type == "base"){
    graphics::plot(NA_real_, NA_real_, type = "n", xlim = xlim, ylim = ylim, main = main,
                   xlab = xlab, ylab = ylab, las = 1, cex.axis = cex.axis, cex.lab = cex.lab)
    if(nrow(bars)) graphics::rect(bars$lo, 0, bars$hi, bars$height, border = "grey70")
    graphics::abline(v = a, lty = 3, col = "grey40")
    for(d in split(curves, curves$region)){
      if(CI) graphics::polygon(c(d$z, rev(d$z)), c(d$l.CI, rev(d$u.CI)),
                               col = "#006D7726", border = NA)
      graphics::lines(d$z, d$Estimate, lwd = 2, col = color,
                      lty = if(d$region[1] == "extrapolated") 2 else 1)
    }
    if(annotation) graphics::text(ax, ay, labels, adj = c(0, 0), cex = cex.anno)
    return(invisible(NULL))
  }

  out <- ggplot2::ggplot() +
    ggplot2::theme_classic() +
    ggplot2::labs(x = xlab, y = ylab, title = main) +
    ggplot2::coord_cartesian(xlim = xlim, ylim = ylim)
  if(nrow(bars)){
    out <- out + ggplot2::geom_rect(
      data = bars, fill = NA, color = "grey70",
      ggplot2::aes(xmin = .data$lo, xmax = .data$hi, ymin = 0, ymax = .data$height)
    )
  }
  out <- out + ggplot2::geom_vline(xintercept = a, linetype = 3, color = "grey40")
  if(CI){
    out <- out + ggplot2::geom_ribbon(
      data = curves, fill = color, alpha = .15,
      ggplot2::aes(x = .data$z, ymin = .data$l.CI, ymax = .data$u.CI, group = .data$region)
    )
  }
  types <- c(significant = 1, nonsignificant = 1, extrapolated = 2)
  out <- out +
    ggplot2::geom_line(
      data = curves, color = color,
      ggplot2::aes(x = .data$z, y = .data$Estimate, group = .data$region, linetype = .data$region)
    ) +
    ggplot2::scale_linetype_manual(values = types, guide = "none")
  if(annotation)
    out <- out + ggplot2::annotate("text", x = ax, y = ay, label = labels,
                                    hjust = 0, size = 3.5 * cex.anno)
  out
}

# Include both support endpoints even when the last bin is short.
.bayes_rate_breaks <- function(alpha, binwidth){
  breaks <- seq(alpha, 1, by = binwidth)
  if(breaks[length(breaks)] < 1) breaks <- c(breaks, 1)
  breaks
}

# Summarize the unselected mixing distribution. Transform each atom before
# binning because the map from NCP magnitude to two-sided power is nonlinear.
.bayes_population_bins <- function(x, p, type, binwidth){
  mass <- x$fit$mass
  active <- p$draw[p$pi0 < 1 & p$probability > 0]
  mass[!seq_len(nrow(mass)) %in% active, ] <- 0
  if(type == "power"){
    power <- .bayes_atom_power(x)
    breaks <- .bayes_rate_breaks(x$control$sig_level, binwidth)
    bin <- matrix(findInterval(power, breaks, left.open = TRUE, all.inside = TRUE), nrow(power))
  }else{
    bin <- ceiling(x$fit$mu / binwidth)
    bin[bin < 1] <- 1
  }
  bins <- c(0, sort(unique(bin[mass > 0])))
  if(any(!is.finite(bins))) stop("Increase 'binwidth' for this range.", call. = FALSE)
  tab <- t(vapply(bins, function(j){
    values <- if(j == 0) p$pi0 else .bayes_alternative_mass(p, mass, bin == j)
    .bayes_interval(values, p$probability, .95)
  }, numeric(3)))
  if(type == "power"){
    lo <- breaks[pmax(bins, 1)]
    hi <- breaks[bins + 1]
  }else{
    lo <- pmax(bins - 1, 0) * binwidth
    hi <- bins * binwidth
  }
  data.frame(lo = lo, hi = hi, center = (lo + hi) / 2, tab)
}

# Each draw supplies one EDR. The exact null is a separate probability
# mass, even if a very weak alternative rounds to the same numerical EDR.
.bayes_edr_bins <- function(x, p, model, binwidth){
  alpha <- x$control$sig_level
  breaks <- .bayes_rate_breaks(alpha, binwidth)
  lo <- c(alpha, head(breaks, -1))
  hi <- breaks
  bin <- 1L + findInterval(p$EDR, breaks, left.open = TRUE, all.inside = TRUE)
  bin[p$population == "all_null"] <- 1L
  posterior <- numeric(length(breaks))
  sums <- rowsum(p$probability, bin)
  posterior[as.integer(rownames(sums))] <- sums[, 1]

  # The rescaled mean has Beta(1,2) and Beta(2,1) distributions in the
  # two non-degenerate cases. Their equally weighted mixture is uniform.
  u <- (breaks - alpha) / (1 - alpha)
  prior <- .bayes_population_prior(x$control)
  if(!is.null(model)) prior[] <- names(prior) == model
  continuous <- prior[["mixed"]] * diff(1 - (1 - u)^2) + prior[["all_alternative"]] * diff(u^2)
  data.frame(lo = lo, hi = hi, center = (lo + hi) / 2, Estimate = posterior,
             Prior = c(prior[["all_null"]], continuous))
}

.bayes_distribution_bins <- function(x, type, binwidth, model = NULL){
  if(!is.numeric(binwidth) || length(binwidth) != 1L || !is.finite(binwidth) || binwidth <= 0)
    stop("'binwidth' must be a positive number.", call. = FALSE)
  model <- .bayes_model(model)
  p <- .bayes_condition(.bayes_posterior(x), model)
  if(type == "edr"){
    d <- .bayes_edr_bins(x, p, model, binwidth)
    attr(d, "interval") <- .bayes_interval(p$EDR, p$probability, .95)
    return(d)
  }
  .bayes_population_bins(x, p, type, binwidth)
}

.plot_bayes_distribution <- function(x, type, plot_type, CI, model, binwidth, additional,
                                     annotation, x.anno, y.anno, cex.anno){
  d <- .bayes_distribution_bins(x, type, binwidth, model)
  edr <- type == "edr"
  point <- d[1, , drop = FALSE]
  bars <- d[-1, , drop = FALSE]
  upper <- max(1, d$hi)
  height <- max(d$Estimate, d$Prior, if(CI) d$u.CI)
  title <- switch(type,
    ncp   = "Population distribution of absolute NCPs",
    power = "Population distribution of study power",
    edr   = "Expected discovery rate"
  )
  axis <- switch(type, ncp = "Absolute NCP", power = "Study power", edr = "EDR")
  if(!is.null(model)) title <- paste0(title, " (", .bayes_labels[.bayes_model(model)], ")")
  xlim <- if(type == "ncp") c(-.04 * upper, upper + .02 * upper) else c(min(0, point$lo - .025), 1.01)
  opts <- list(
    main     = title,
    xlab     = paste0(axis, " (interval width ", binwidth, ")"),
    ylab     = if(edr) "Probability" else "Population probability",
    xlim     = xlim,
    ylim     = c(0, height * if(edr) 1.28 else 1.08),
    cex.axis = 1,
    cex.lab  = 1
  )
  opts <- utils::modifyList(opts, additional)

  color <- "#006D77"
  accent <- "#BD511D"
  spike <- if(edr) color else accent
  if(edr){
    interval <- attr(d, "interval")
    prior_line <- data.frame(x = as.vector(rbind(bars$lo, bars$hi)), y = rep(bars$Prior, each = 2))
    cy <- height * 1.07
  }
  if(annotation){
    label <- if(edr){
      if(CI) sprintf("EDR %.3f [%.3f, %.3f]", interval[1], interval[2], interval[3])
      else sprintf("EDR %.3f", interval[1])
    }else{
      sprintf("P(%s = %g) = %.3f", if(type == "ncp") "NCP" else "power", point$lo, point$Estimate)
    }
    ax <- opts$xlim[1] + x.anno * diff(opts$xlim)
    ay <- opts$ylim[1] + y.anno[1] * diff(opts$ylim)
  }

  if(plot_type == "base"){
    graphics::plot(NA_real_, NA_real_, type = "n", xlim = opts$xlim, ylim = opts$ylim,
                   xaxs = "i", yaxs = "i", las = 1, main = opts$main, xlab = opts$xlab, ylab = opts$ylab,
                   cex.axis = opts$cex.axis, cex.lab = opts$cex.lab)
    if(nrow(bars))
      graphics::rect(bars$lo, 0, bars$hi, bars$Estimate, col = color, border = "white")
    graphics::segments(point$lo, 0, point$lo, point$Estimate, col = spike, lwd = 3)
    if(edr){
      graphics::lines(prior_line, col = accent, lwd = 2)
      graphics::segments(point$lo, 0, point$lo, point$Prior, col = accent, lwd = 2, lty = 2)
      graphics::points(point$lo, point$Prior, pch = 21, bg = "white", col = accent, lwd = 2, cex = 1.5)
      graphics::legend("topleft", c("Posterior", "Prior"), col = c(color, accent), lwd = c(5, 2),
                       horiz = TRUE, bty = "n", cex = .85)
      if(CI){
        graphics::segments(interval[2], cy, interval[3], cy, lwd = 2)
        graphics::points(interval[1], cy, pch = 19)
      }
    }else if(CI){
      cap <- binwidth * .12
      graphics::segments(d$center, d$l.CI, d$center, d$u.CI, col = "grey20")
      for(lim in c("l.CI", "u.CI"))
        graphics::segments(d$center - cap, d[[lim]], d$center + cap, d[[lim]], col = "grey20")
    }
    graphics::points(point$lo, point$Estimate, pch = 19, col = spike, cex = 1.2)
    if(annotation) graphics::text(ax, ay, label, adj = c(0, .5), cex = cex.anno)
    return(invisible(NULL))
  }

  out <- ggplot2::ggplot() +
    ggplot2::theme_classic() +
    ggplot2::labs(x = opts$xlab, y = opts$ylab, title = opts$main) +
    ggplot2::coord_cartesian(xlim = opts$xlim, ylim = opts$ylim, expand = FALSE) +
    ggplot2::geom_rect(
      data = bars, fill = color, color = "white",
      ggplot2::aes(xmin = .data$lo, xmax = .data$hi, ymin = 0, ymax = .data$Estimate)
    ) +
    ggplot2::annotate("segment", x = point$lo, xend = point$lo, y = 0, yend = point$Estimate,
                      color = spike)
  if(edr){
    out <- out +
      ggplot2::geom_path(data = prior_line, ggplot2::aes(x = .data$x, y = .data$y, color = "Prior")) +
      ggplot2::annotate("segment", x = point$lo, xend = point$lo, y = 0, yend = point$Prior,
                        color = accent, linetype = 2) +
      ggplot2::annotate("point", x = point$lo, y = point$Prior, color = accent,
                        shape = 21, fill = "white", size = 4) +
      ggplot2::geom_point(data = point, size = 3,
                          ggplot2::aes(x = .data$lo, y = .data$Estimate, color = "Posterior")) +
      ggplot2::scale_color_manual(name = NULL, values = c(Posterior = color, Prior = accent),
                                  breaks = c("Posterior", "Prior")) +
      ggplot2::theme(legend.position = "top")
    if(CI){
      out <- out +
        ggplot2::annotate("segment", x = interval[2], xend = interval[3], y = cy, yend = cy) +
        ggplot2::annotate("point", x = interval[1], y = cy, size = 2.5)
    }
  }else{
    if(CI){
      out <- out + ggplot2::geom_errorbar(
        data = d, color = "grey20", width = binwidth * .24,
        ggplot2::aes(x = .data$center, ymin = .data$l.CI, ymax = .data$u.CI)
      )
    }
    out <- out + ggplot2::annotate("point", x = point$lo, y = point$Estimate, color = spike, size = 3)
  }
  if(annotation)
    out <- out + ggplot2::annotate("text", x = ax, y = ay, label = label,
                                    hjust = 0, size = 3.5 * cex.anno)
  out
}
