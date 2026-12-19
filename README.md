
<!-- README.md is generated from README.Rmd. Please edit that file -->

# zcurve

<!-- badges: start -->

[![R-CRAN-check](https://github.com/FBartos/zcurve/workflows/R-CMD-check/badge.svg)](https://github.com/FBartos/zcurve/actions)
[![R-tests](https://github.com/FBartos/zcurve/workflows/R-CMD-tests/badge.svg)](https://github.com/FBartos/zcurve/actions)
[![CRAN
status](https://www.r-pkg.org/badges/version/zcurve)](https://CRAN.R-project.org/package=zcurve)
<!-- badges: end -->

This package implements z-curves - methods for estimating expected
discovery and replicability rates on bases of test-statistics of
published studies. The package provides functions for fitting the
censored EM version (Schimmack & Bartoš, 2023), the EM version (Bartoš &
Schimmack, 2022) as well as the original density z-curve (Brunner &
Schimmack, 2020). Furthermore, the package provides summarizing and
plotting functions for the fitted z-curve objects. See the
aforementioned articles for more information about z-curve, expected
discovery rate (EDR), expected replicability rate (ERR), maximum false
discovery rate (FDR), as well as validation studies, and limitations.

## Installation

You can install the current version of zcurve from CRAN with:

``` r
install.packages("zcurve")
```

or the development version from [GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("FBartos/zcurve")
```

## Bayesian selection model

Use the experimental `method = "Bayes"` to estimate study power from independent z-scores
or two-sided p-values. The model uses absolute z-scores and allows
nonsignificant results to be reported less often than significant ones.
It requires no effect sizes or standard errors.

- The **expected discovery rate (EDR)** is mean power across all studies
  before selection.
- The **expected replicability rate (ERR)** is the probability that a
  significant result replicates in the same direction in an independent
  study with the same power.

The following example keeps every significant result and a random 25%
of the nonsignificant results.

``` r
set.seed(42)
z <- rnorm(200, 1.5)
reported <- abs(z) >= qnorm(.975) | runif(length(z)) < .25
z <- z[reported]
fit <- zcurve::zcurve(z, method = "Bayes")
summary(fit)
summary(fit, all = TRUE)
zcurve::power_distribution(fit, at = c(.05, .2, .5, .8))
plot(fit, CI = TRUE)
plot(fit, type = "ncp", binwidth = .25, annotation = TRUE)
plot(fit, type = "power")
plot(fit, type = "edr", CI = TRUE, annotation = TRUE)
```

The default summary reports ERR and EDR. Use `all = TRUE` to see the
null fraction in the population (`pi0`), the null fraction among
significant results (`Z0`) and the relative reporting probability (`w`)
when applicable. The NCP plot shows the distribution of absolute
noncentrality parameters before selection, with a separate point at zero.
The power plot transforms each NCP to its two-sided power. Its bars give
the estimated fraction of studies in each power interval. The EDR plot
compares the prior and posterior for **mean power across all studies**.
The separate point at the significance level represents the All null
population. Change `binwidth` to adjust the display without refitting.

The Bayesian model places a prior on the distribution of study
power. By default, All null, Mixed and All alternative each have prior
probability 1/3. In All null, EDR equals the significance level and ERR
equals half that level. Conditional on some non-null studies, the prior
on EDR is uniform from the significance level to 1. Very weak effects
can be difficult to distinguish from true nulls, so the prior can
influence the estimated null fraction.

Use `summary(fit, type = "models")` to compare the prior and posterior
weights of All null, Mixed and All alternative alongside their conditional
estimates. For credible intervals within one population, use
`summary(fit, model = "all_null")`, `model = "mixed"` or
`model = "all_alternative"`. These summaries reuse the existing fit.

By default, Bayesian fits use exact absolute z-scores up to 6. Each
larger score contributes the probability of exceeding 6. This keeps
the number of extreme results without fitting their exact magnitudes.
Use `control = list(b = Inf)` for the unbounded likelihood. Extreme
scores can make an unbounded fit appear precise even when it misses
important parts of the posterior.

The sampler uses 2,048 particles per continuous population model.
`summary(fit)$mcse` estimates numerical error in the model averages
and model probabilities. This differs from the posterior uncertainty
shown by the credible intervals. If numerical diagnostics fail, the
estimates themselves may be unstable and numerical errors are withheld.
Check the upper bound, increase `control$particles` and compare another
seed. See `summary(fit)$diagnostics` for the effective family counts.

Choose `control$selection` based on how you collected the data.

| Selection | Information used | Estimates reporting weight |
|---|---|---|
| `"reported"` (default) | All scores and the observed fraction significant | Yes |
| `"significant"` | Significant scores only | No |
| `"counts"` | Significant scores and the number of nonsignificant reports | Yes |
| `"strata"` | Both sets of scores, conditioning on the sample size in each group | No |

If you collected only significant scores, choose `"significant"`. If
you sampled a fixed number from each group, choose `"strata"`. Using
the scores on either side assumes constant reporting probabilities
within that group.

When only the count below the cutoff is available, supply it alongside
the significant scores. If you have all the scores, omit the count and
`"counts"` will count the nonsignificant reports for you.

``` r
significant <- abs(z) >= qnorm(.975)
fit_counts <- zcurve::zcurve(
  z[significant], method = "Bayes",
  control = list(selection = "counts", n_nonsignificant = sum(!significant))
)
summary(fit_counts, type = "models")
```

See `?zcurve::control_Bayes` for prior choices and numerical diagnostics.

## Example

Z-curve can be used to estimate expected replicability rate (ERR),
expected discovery rate (EDR), and maximum false discovery rate (Soric
FDR) using z-scores from a set of significant findings. This is a
reproduction of an example in Bartoš and Schimmack (2022) where the
z-curve is used to estimate ERR and EDR on a subset of studies used in
reproducibility project (OSC, 2015). Only studies with non-ambiguous
original outcomes are used - excluding studies with “marginally
significant” original findings, leading to 90 studies. Out of these 90
studies, 35 were successfully replicated.

We included the recoded z-scores from the 90 OSC studies as a dataset in
the package (‘OSC.z’). The expectation-maximization (EM) version of the
z-curve is implemented as the default method and can be fitted (with
1000 bootstraps) and summarized using ‘zcurve and ’summary’ functions.

The first argument to the function call is a vector of z-scores.
Alternatively, a vector of two-sided p-values can be also used, by
specifying “zcurve(p = p.values)”.

``` r
set.seed(666)
library(zcurve)

fit <- zcurve(OSC.z)

summary(fit)
#> Call:
#> zcurve(z = OSC.z)
#> 
#> model: EM via EM
#> 
#>     Estimate  l.CI  u.CI
#> ERR    0.615 0.443 0.740
#> EDR    0.388 0.070 0.699
#> 
#> Model converged in 27 + 783 iterations
#> Fitted using 73 z-values. 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).
#> Q = -60.61, 95% CI[-72.24, -46.24]
```

More details from the fitted object can be extracted from the fitted
object. For more statistics, as expected number of conducted studies,
the file drawer ratio or Sorić’s FDR specify ‘all = TRUE’ (see Schimmack
& Bartoš, 2023) .

``` r
summary(fit, all = TRUE)
#> Call:
#> zcurve(z = OSC.z)
#> 
#> model: EM via EM
#> 
#>               Estimate  l.CI   u.CI
#> ERR              0.615 0.443  0.740
#> EDR              0.388 0.070  0.699
#> Soric FDR        0.083 0.023  0.705
#> File Drawer R    1.574 0.430 13.387
#> Expected N         219   122   1223
#> Missing N          129    32   1133
#> 
#> Model converged in 27 + 783 iterations
#> Fitted using 73 z-values. 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).
#> Q = -60.61, 95% CI[-72.24, -46.24]
```

For more information regarding the fitted model weights add ‘type =
“parameters”’.

``` r
summary(fit, type = "parameters")
#> Call:
#> zcurve(z = OSC.z)
#> 
#> model: EM via EM
#> 
#>   Mean  Weight  l.CI  u.CI
#> 1 0.000  0.056 0.000 0.445
#> 2 1.000  0.005 0.000 0.374
#> 3 2.000  0.734 0.002 0.999
#> 4 3.000  0.205 0.000 0.640
#> 5 4.000  0.000 0.000 0.000
#> 6 5.000  0.000 0.000 0.000
#> 7 6.000  0.000 0.000 0.000
#> 
#> Model converged in 27 + 783 iterations
#> Fitted using 73 z-values. 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).
#> Q = -60.61, 95% CI[-72.24, -46.24]
```

The package also provides a convenient plotting method for the z-curve
fits.

``` r
plot(fit)
```

<img src="man/figures/README-unnamed-chunk-5-1.png" width="100%" />

The default plot can be further modified by using classic R plotting
arguments as ‘xlab’, ‘ylab’, ‘main’, ‘cex.axis’, ‘cex.lab’. Furthermore,
an annotation with the main test statistics can be added to the plot by
specifying ‘annotation = TRUE’ and the pointwise confidence intervals of
the plot by specifying “CI = TRUE”. For more options regarding the
annotation see ’?plot.zcurve”.

``` r
plot(fit, CI = TRUE, annotation = TRUE, main = "OSC 2015")
```

<img src="man/figures/README-unnamed-chunk-6-1.png" width="100%" />

Other versions of the z-curves may be fitted by changing the method
argument in the ‘zcurve’ function. Set ‘method = “density”’ to fit the
new version of z-curve using density method (KD2). The original version
of the density method as implemented in Brunner and Schimmack (2020) can
be fitted by adding ‘list(model = “KD1”)’ to the ‘control’ argument of
‘zcurve’.

(We omit bootstrapping to speed the fitting process in this case)

``` r
fit.KD2 <- zcurve(OSC.z, method = "density", bootstrap = FALSE)
fit.KD1 <- zcurve(OSC.z, method = "density", control = list(model = "KD1"), bootstrap = FALSE)

summary(fit.KD2)
#> Call:
#> zcurve(z = OSC.z, method = "density", bootstrap = FALSE)
#> 
#> model: KD2 via density
#> 
#>     Estimate
#> ERR    0.613
#> EDR    0.506
#> 
#> Model converged in 46 iterations
#> Fitted using 73 z-values. 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).
#> RMSE = 0.11

summary(fit.KD1)
#> Call:
#> zcurve(z = OSC.z, method = "density", bootstrap = FALSE, control = list(model = "KD1"))
#> 
#> model: KD1 via density (version 1)
#> 
#>     Estimate
#> ERR    0.637
#> 
#> Model converged in 44 iterations
#> Fitted using 73 z-values. 90 supplied, 85 significant (ODR = 0.94, 95% CI [0.87, 0.98]).
#> MAE (*1e3) = 0.26
```

The ‘control’ argument can be used to change the number of iterations or
reducing the convergence criterion in cases of non-convergence. It can
be also used for constructing custom z-curves by changing the location
of the mean components, their number or many other settings. However, it
is important to bear in mind that those custom models need to be
validated first on simulation studies prior to their usage. For more
information about the control settings see ‘?control_EM’,
‘?control_density’, and ‘?control_density_v1’.

If you encounter any problems or bugs, please, contact me at
f.bartos96\[at\]gmail.com or submit an issue at
<https://github.com/FBartos/zcurve/issues>. If you like the package and
use it in your work, please, cite it as:

``` r
citation(package = "zcurve")
#> To cite the zcurve package in publications use:
#> 
#>   Bartoš F, Schimmack U (2020). "zcurve: An R Package for Fitting
#>   Z-curves." R package version 2.4.2,
#>   <https://CRAN.R-project.org/package=zcurve>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Misc{,
#>     title = {zcurve: An R Package for Fitting Z-curves},
#>     author = {František Bartoš and Ulrich Schimmack},
#>     year = {2020},
#>     note = {R package version 2.4.2},
#>     url = {https://CRAN.R-project.org/package=zcurve},
#>   }
```

## Sources

Schimmack, U., & Bartoš, F. (2023). Estimating the false discovery risk
of (randomized) clinical trials in medical journals based on published
p-values. *PLoS ONE, 18*(8), e0290084.
<https://doi.org/10.1371/journal.pone.0290084>

Bartoš, F., & Schimmack, U. (2022). Z-curve 2.0: Estimating replication
rates and discovery rates. *Meta-Psychology*, 6.
<https://doi.org/10.15626/MP.2021.2720>

Brunner, J., & Schimmack, U. (2020). Estimating population mean power
under conditions of heterogeneity and selection for significance.
*Meta-Psychology*, 4. <https://doi.org/10.15626/MP.2018.874>

Open Science Collaboration. (2015). Estimating the reproducibility of
psychological science. *Science, 349*(6251), aac4716.
<https://doi.org/10.1126/science.aac4716>
