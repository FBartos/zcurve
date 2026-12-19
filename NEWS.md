## version 2.8.0

- `zcurve(method = "Bayes")` adds an experimental Bayesian nonparametric selection model for independent test statistics. It estimates the expected discovery rate (EDR), the expected replicability rate (ERR) and the population distribution of study power. The default EM method is unchanged.
- Choose `control$selection` to match how results were collected. The default `"reported"` design uses all reports and estimates the relative reporting probability of nonsignificant results. Use `"significant"` for a sample filtered by significance, `"counts"` when only the number of nonsignificant reports is available, or `"strata"` for separately sampled groups. Absolute z-scores above 6 are right-censored by default.
- `summary(fit)` reports model-averaged estimates and credible intervals. Use `summary(fit, type = "models")` to compare All null, Mixed and All alternative, and `summary(fit)$mcse` to inspect Monte Carlo errors.
- `power_distribution(fit)` summarizes the fraction of studies at or below each power cutoff. Use `plot(fit, type = "power")` or `type = "ncp"` for population distributions and `type = "edr"` to compare the prior and posterior for mean power. See `?control_Bayes` for assumptions, priors and examples.

## version 2.7.0

- Loading the package shows a message that versions since 2.5.0 fix several issues and update the algorithm, so results can differ from earlier versions. It points to the NEWS and to installing an earlier version to fully reproduce an analysis.

## version 2.6.3

- `zcurve_clustered(method = "b")` fits of exact z-scores get cluster-robust profile likelihood intervals, which account for dependent results within articles. In simulations they covered better than the adjusted cluster bootstrap with few articles, at the cost of wider intervals. They are never narrower than the intervals of an unclustered fit. A warning is given when one article contributes 10% or more of the significant results, or when 15 or fewer articles give a low EDR. Censored and weighted (`method = "w"`) fits keep bootstrap intervals.
- `zcurve_clustered()` treats results without an article ID as separate articles. The cluster bootstrap previously dropped them.
- Clustered `method = "b"` fits created by earlier versions must be refitted to obtain profile intervals.

## version 2.6.2

- `summary()` now reports profile likelihood intervals for ERR and EDR by default for EM fits of exact z-scores. They need no bootstrap and no `ERR.adj`/`EDR.adj` widening. In simulations of six populations, coverage was at least 92%, and ERR intervals were 15% narrower on average than the adjusted bootstrap intervals. Censored, clustered, density and estimated-means fits keep bootstrap intervals, and `ci = "bootstrap"` restores them for any fit. Printed summaries state which interval was used. With the default component means, the intervals use a finer grid of means than the estimate. Means set in `control` are used as they are.
- `ERR()`, `EDR()` and the other estimate functions accept `ci` and `conf.level`.
- Fits created by earlier versions must be refitted to obtain profile intervals. `summary(fit, ci = "bootstrap")` still returns their stored bootstrap intervals.

## version 2.6.1

- EM fits with fixed component means now reach the maximum likelihood. Plain EM moves slowly along the nearly flat likelihood and cannot move a weight away from zero. Bootstrap refits started at the fitted weights, so a component fitted at the boundary stayed at zero in every resample, and its interval collapsed to [0, 0], as Erik van Zwet pointed out. Other fits stopped while EDR could still move by several percentage points: about a third of bootstrap refits at 300 or more results reached `max_iter_boot`. Each iteration now takes a damped Newton step on the mixture weights, which can bring a zero weight back, and falls back to an EM step if the Newton step does not improve the fit. A fit stops only when the score bound on the remaining improvement is below `criterion` or `criterion_boot`. Fits converge in about 10 iterations, and bootstraps run 10 to 60 times faster. Point estimates change slightly, and bootstrap intervals are wider where they had collapsed. This applies to point fits, starting fits, bootstraps and clustered fits. The type 2 model with estimated means still uses plain EM.
- When a fit places all probability above the upper fitting bound (possible when every informative result is an open bound, e.g., only "p < .001"), the component weights are undefined. They are now reported as `NA` with a warning.

## version 2.6.0

- Corrects EM tail estimation for censored results, including clustered fits and bootstraps. Open intervals can include results above the fitting range, and significance-only reports count toward descriptive totals. Finite intervals crossing the upper cutoff use a fractional split on the z scale. Lukas Wallrich identified the bias and proposed estimating the upper-tail probability jointly with the mixture weights ([#43](https://github.com/FBartos/zcurve/issues/43)).
- Adds scalar or row-wise `p_graded` immediately after `rounded` in `zcurve_data()`. It applies when a source reports the strongest of three p-value cutoffs. In existing positional calls, pass `stat_precise` and `p_precise` by name.
- Fixes `p > x` being read as `p < x` and counted as significant. Inequalities use their printed cutoffs by default. To widen a bound, supply `rounded` per row. Graded thresholds remain exact. Reported by Lukas Wallrich ([#44](https://github.com/FBartos/zcurve/issues/44)).
- `zcurve_data()` preserves the direction of labelled p-values and converts upper bounds on F or chi-square statistics into lower bounds on p. Fits also recover these bounds from older saved inputs. Signed inequalities that leave the magnitude unknown (such as `z < 2`), negative F or chi-square statistics, and missing values or required degrees of freedom now raise an error.
- The reported EM log-likelihood (Q) now includes the above-cutoff probability, including for exact-only fits. The fitted sample count includes known high results and excludes reports covering the entire selected range.
- Includes `NEWS.md` in the source package so CRAN can display the release history ([#42](https://github.com/FBartos/zcurve/pull/42)).

## version 2.5.0

- Fixes the weighted EM algorithm in `zcurve_clustered(method = "w")`, which down-weighted the component densities instead of the observations and overestimated ERR and EDR. Its bootstrap now resamples articles instead of individual test statistics. Contributed by Shaheed Azaad (#33, #37).
- Uses a cluster bootstrap in `zcurve_clustered(method = "b")`, so the confidence intervals include the between-article sampling variation. Contributed by Shaheed Azaad (#36, #38).
- Fixes the EM algorithm reporting the log-likelihood of the previous iteration, which affected the convergence check, the choice of starting values, and the reported fit, and fixes the normalizing constant of the truncated normal used when the component means are estimated. Identified by Richard D. Morey (#30, #31, #32, #40).
- Fixes `zcurve_data()` misreading rounded censored test statistics (e.g., `"F(2,23) > 10"`) and treating values in scientific notation as rounded (#41).
- Fixes `zcurve_clustered()` dropping censored results above the fitting range (#41).
- Fixes the parallel bootstrap failing when the number of bootstrap samples is smaller than the number of cores (#41).
- Counts significant results (ODR, expected and missing number of studies) at `sig_level` rather than at the start of the fitting range (#41).

## version 2.4.7
- Replaces the evmix dependency with an internal implementation of reflected Gaussian kernel density estimation, preserving the density_dbc option.
- Documents control settings as option lists to satisfy R-devel Rd checks.

## version 2.4.6
- Adds warnings for small sample sizes and homogeneity as suggested by E. Zwet.

## version 2.4.5
- Fixes incorrect computation of ERR identified by Richard D. Morey 

## version 2.4.4
- Fixes incorrect computation of EDR/ERR when the start of the fitting range does not match the significance level.

## version 2.4.3
- Adds conf.level argument to the summary function to change the confidence level of the confidence intervals.
- Updates documentation and references.

## version 2.4.2
- Fixes https://github.com/FBartos/zcurve/issues/22

## version 2.4.1
- Fixes ODR computation with censored data

## version 2.4.0
- Implementation of ggploting function.

## version 2.3.0
- Implementation of parallel bootstrap.

## version 2.2.0
- Implementation of z-curve version that deals with clustered estimates. 
- Fixing bootstrap of censored data -- now both the censored and uncensored data are bootstrapped.

## version 2.1.2
- Fixing number of statistically significant studies displayed in the annotation of z-curve plot.

## version 2.1.1
- Allowing to pass the xlim and ylim arguments to the z-curve plot function.

## version 2.1.0
- Adding 'zcurve_data' function to transform different tests statistics into a z-curve data object.

## version 2.0.0
- Adding the possibility to fit z-curve to censored/rounded input.

## version 1.0.9
- Changing the ERR estimates to be take the directionality of the expected replication into account.

## version 1.0.8
- Fixing an input test of z-scores (checking whether p-values weren't used by a mistake) being triggered when all z-scores were negative.

## version 1.0.7
- Fixing incorrect passing of the significance level when the lower fitting range is not equal to alpha.

## version 1.0.6
- Fixing the formatting of the NEWS.md file.

## version 1.0.5
- Adding convenience functions for extracting the z-curve estimates directly from the fitted object. (issue #3)

## version 1.0.4
- Adding observed discovery rate, number of included studies, and number of significant studies to the summary output. (issue #3)

## version 1.0.3
- Fixing a help file entry and making sure of proper control specification '[[]]' vs '$' list accessing.

## version 1.0.2
- Fixing a bug when producing figure with no non-significant z-scores.

## version 1.0.1
- Added check for supplying p-values as z-scores. (issue #2)

## version 1.0.0
- The release version of the package.
