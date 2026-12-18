## version 2.7.0

- Adds an optional estimator of ERR and EDR, `control = list(estimator = "average")`. It averages over many simulated populations, weighted by how well each explains the significant results, instead of using the single best-fitting mixture. In 15 simulated scenarios that were not used to develop it (200 datasets each), its EDR RMSE was 15%, 13%, 13% and 11% lower than that of z-curve 3.0 with 50, 100, 300 and 1,000 significant results. Mean absolute bias of EDR was slightly lower at 50 and 100 results (5.7 vs 6.0 and 4.6 vs 4.9 percentage points) and lower at 300 and 1,000 (2.7 vs 3.5 and 1.6 vs 2.2). Mean absolute bias of ERR was 1.1, 0.7, 0.7 and 0.6 points (vs 1.4, 1.1, 0.9 and 0.8), and its RMSE was about the same. When all studies had the same true power, EDR was underestimated more than by z-curve 3.0 at 50 results (by 18 vs 14 points) ([code and results](https://gist.github.com/shaheedazaad/4ca0cad04cc7eb106bbb84d72cd4f0de)). Profile intervals are unchanged except where they are widened to include the estimate. The estimator needs exact, unclustered results and the default fitting range. The default remains the EM estimate. See `?control_EM`.
- `summary()` now reports profile likelihood intervals for ERR and EDR by default (`ci = "profile"`). Each interval contains the rates whose constrained fit lowers the log-likelihood by at most `qchisq(conf.level, 1) / 2`. The model is refitted on component means 0, 0.25, ..., `b`, and the share of results above `b` is its own component, so its uncertainty enters the interval. The profile needs no bootstrap and no `ERR.adj`/`EDR.adj` widening. In simulations of six populations with 50 to 1,000 significant results, its lowest coverage across settings was 92% for EDR and 94% for ERR, compared with 90% and 92% for the adjusted bootstrap. ERR intervals were 15% narrower on average (narrower in 23 of 24 settings), and EDR intervals were about as wide. Profile intervals are available for EM fits of exact z-scores with fixed means and unit standard deviations. Censored, weighted clustered (`zcurve_clustered(method = "w")`), density and estimated-means fits keep bootstrap intervals, and `ci = "bootstrap"` restores them for any fit. The Soric FDR, file drawer ratio and expected and missing N intervals follow the EDR interval. In rare cases the point estimate, fitted on a coarser grid of means, falls outside its profile interval. The nearer bound is then moved to the estimate. Printed summaries state which interval was used.
- `summary()` reports cluster-robust profile likelihood intervals for `zcurve_clustered(method = "b")` fits of exact z-scores. The likelihood treats results as independent, so the chi-square cutoff for each rate is multiplied by an article-level sandwich design effect. For the ERR, the cutoff is also taken from an F(1, df) distribution with Bell-McCaffrey degrees of freedom (working model: results within an article perfectly correlated). The EDR keeps the chi-square cutoff, which was already conservative on average. Point estimates are unchanged, and the intervals target the same per-result rates. In simulations of 500 randomly drawn dependence structures with 100 datasets each, using datasets of up to 200 significant results, the structures varied shared and heterogeneous true effects within articles, multi-study articles, within- and between-study error correlation, article sizes that depend on power, and 10 to 80 articles. In the 322 structures with per-test selection and at least 50 such datasets, mean coverage was 98.8% for EDR and 97.3% for ERR, and 1.2% (EDR) and 3.1% (ERR) of structures had coverage below 90%; mean widths were 57 and 50 percentage points. EDR coverage was lowest (74% in the worst structure) with about 15 articles, many highly correlated tests per article and a true EDR near 10%. A warning is given when 15 or fewer articles contribute and the EDR upper limit is below 30%: in 705 structures with 10 or 15 articles that were not used to choose this rule, EDR coverage was 85% in those datasets and 99% in the others. On the same fits, the previous cluster bootstrap intervals (widened by 3 points for ERR and 5 for EDR) covered ERR 93.2% on average, with 18.6% of structures below 90%, mostly when there were few articles or one large article; their mean widths were 55 (EDR) and 43 (ERR) points. Simulation code: https://gist.github.com/shaheedazaad/e954773dfca256cf40e5128f5ec3fc21. With larger datasets, coverage was lower when publication depends on several results of an article (e.g., a significant focal test), which violates the selection model. When one article contributes 40% or more of the significant results, a warning is given: in simulations with one such article, worst-case coverage fell to 86-92%. Censored data keep bootstrap intervals, except that results known to lie above `b` count as results above `b`, as in unclustered fits. Weighted fits keep bootstrap intervals.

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
