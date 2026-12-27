# Reading the MCMC diagnostics

## What the diagnostics answer

A fitted [serodynamics](https://github.com/UCD-SERG/serodynamics) model
is a set of posterior draws, not a point estimate, so the first question
about it is not “what does it say?” but “should I believe the draws at
all?”. The package answers that with four plots, each of which asks a
different question:

| Function | Question |
|----|----|
| [`plot_trace()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_trace.md) | Did the chains wander over the same region, or get stuck? |
| [`plot_density()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_density.md) | Did the chains end up with the same posterior? |
| [`plot_rhat()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_rhat.md) | How far apart are the chains, relative to their own spread? |
| [`plot_ess()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_ess.md) | How many independent draws is this correlated sample worth? |

A fifth plot,
[`plot_residuals()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_residuals.md),
asks a different kind of question altogether: whether the fitted curves
describe the observed antibody measurements. A model can sample
perfectly and still fit badly, so that check is complementary to the
four below rather than an alternative to them.

``` r

library(serodynamics)
```

The examples use `nepal_sees_jags_output`, a model that ships with the
package, so that this article does not re-fit anything. It holds the
draws for two strata, `typhi` and `paratyphi`, from the SEES typhoid
study in Nepal.

``` r

fitted_model <- nepal_sees_jags_output |>
  suppressWarnings()

chains <- attr(fitted_model, "nChains")
iterations <- attr(fitted_model, "nIterations")
c(chains = chains, iterations = iterations)
#>     chains iterations 
#>          2        500
```

By default, each of these functions covers every antigen-isotype and
stratum in the fit. The examples below ask for a single combination.
[`plot_trace()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_trace.md),
[`plot_rhat()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_rhat.md)
and
[`plot_ess()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_ess.md)
then return the plot itself;
[`plot_density()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_density.md)
always returns a nested list indexed by stratum and then
antigen-isotype, so the example below indexes into it.

This example model is a short demonstration run, and its own diagnostics
do not all pass: three of its five curve parameters have an Rhat just
under the conventional 1.10 line, and effective sample sizes of a few
percent of the draws. That makes it a more useful illustration than a
model that has converged cleanly, because the failures below are the
ones the plots are meant to catch. It also means the figures here should
not be read as a target to aim for.

## Which draws are being diagnosed

The curve parameters are estimated for each participant and for the
population; the plots default to neither. They show `"newperson"`, the
predictive distribution for an individual drawn from the fitted
population, which is the quantity most of the package’s downstream
functions use.

That matters when reading a diagnostic: a chain for `"newperson"`
inherits whatever the population-level parameters are doing, so poor
mixing there is usually a symptom of something upstream rather than a
problem of its own.

## Trace plots

[`plot_trace()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_trace.md)
draws each chain’s value against its iteration. What you are looking for
is a band of noise, with the chains overlapping and no drift, excursion,
or flat stretch. The example below asks for `alpha`, one of the three
parameters this model struggled with, so the figure shows what that
looks like rather than what success looks like.

``` r

plot_trace(
  fitted_model,
  iso = "HlyE_IgA",
  param = "alpha",
  strat = "typhi"
)
```

![](diagnostics_files/figure-html/trace-1.png)

Common failures look like this:

- **A trend across the whole window.** The chain had not reached the
  typical set before the draws were kept; burn-in was too short.
- **One chain offset from the others.** The chains found different parts
  of the posterior and have not met.
  [`plot_rhat()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_rhat.md)
  will register this too.
- **Long flat stretches.** Proposals are being rejected; the sampler is
  stuck.

The y axis is on the log scale, because the curve parameters are
positive and span orders of magnitude.

## Density plots

[`plot_density()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_density.md)
overlays each chain’s posterior density for a parameter. Chains that
agree are chains that have converged to the same answer; a density with
separated modes, one per chain, is the same failure a trace plot shows
as offset bands.

``` r

density_plots <- plot_density(
  fitted_model,
  iso = "HlyE_IgA",
  param = "alpha",
  strat = "typhi"
)
density_plots[["typhi"]][["HlyE_IgA"]]
```

![](diagnostics_files/figure-html/density-1.png)

The values are shown on the log scale, which for `y0`, `t1` and `alpha`
is also the scale the model samples on, so a density that is skewed here
is skewed in the sampler’s own coordinates. Two parameters differ: the
model samples `log(y1 - y0)`, the rise above baseline, rather than
`log(y1)`, and `log(shape - 1)` rather than `log(shape)`.

## Rhat

[`plot_rhat()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_rhat.md)
plots the potential scale reduction factor: the spread of the pooled
chains divided by the spread within them. If the chains have converged
on the same posterior, the two are the same and the statistic is near 1.

``` r

plot_rhat(
  fitted_model,
  iso = "HlyE_IgA",
  strat = "typhi"
)
```

![](diagnostics_files/figure-html/rhat-1.png)

The conventional threshold, and the one the function’s documentation
states, is 1.10. That threshold is now considered too permissive.
[Vehtari et al. (2021)](https://doi.org/10.1214/20-BA1221) show that the
original statistic can miss a convergence failure when the chains have
heavy tails or unequal variances, and for their rank-normalized
replacement they recommend “only using the sample if Rhat \< 1.01”.
[`plot_rhat()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_rhat.md)
reports the original statistic rather than the rank-normalized one, so
treat the two numbers as a range: under 1.01 is reassuring, over 1.10
means the draws should not be used, and in between is a reason to run
the chains longer before relying on a tail quantile.

In the figure above, `t1` and `y1` are comfortably converged while
`alpha`, `shape` and `y0` sit at the edge of the permissive threshold,
which is what a run that needed more iterations looks like.

An Rhat that fails for one parameter and one isotype, and passes
everywhere else, often points at that parameter rather than at the
sampler. `alpha` and `shape` both enter the recovery phase through the
same solution, writing `s` for `shape`:

    y(t)^(1 - s) = y1^(1 - s) - (1 - s) * alpha * (t - t1)

so over a short follow-up window more than one pair of values can
describe the observed decay about equally well. Where that happens the
pair can mix slowly while the rest of the model is fine, but the
diagnostics cannot tell that apart from a sampler problem on their own.

## Effective sample size

Draws from a Markov chain are correlated, so a run of 1,000 iterations
carries less information than 1,000 independent draws.
[`plot_ess()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_ess.md)
reports what proportion of the draws survive that correlation.

``` r

plot_ess(
  fitted_model,
  iso = "HlyE_IgA",
  strat = "typhi"
)
```

![](diagnostics_files/figure-html/ess-1.png)

The axis is a proportion, so compare it against the total number of
draws rather than against 1. [Vehtari et
al. (2021)](https://doi.org/10.1214/20-BA1221) recommend “requiring that
the rank-normalized ESS is greater than 400” before trusting what a
sample implies, which for this model means a proportion of at least:

``` r

total_draws <- chains * iterations
400 / total_draws
#> [1] 0.4
```

That threshold carries the same caveat as the one for Rhat.
[`plot_ess()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_ess.md)
calls
[`ggmcmc::ggs_effective()`](https://rdrr.io/pkg/ggmcmc/man/ggs_effective.html),
which by default estimates the effective size from the spectral density
of the draws themselves, not of their ranks, so the number on the axis
is the classical statistic rather than the rank-normalized one the
recommendation is written for. The two agree closely for a well-behaved
parameter and diverge for exactly the heavy-tailed ones where the
rank-normalized version was introduced, so read 400 as a floor rather
than a certificate.

Most of this model’s parameters fall well short of it either way, which
is the same message its Rhat gave: the run was too short.

A low effective sample size is not a convergence failure, it is a
precision problem: the Monte Carlo error of a posterior summary shrinks
with the square root of the effective size, so quadrupling it halves the
error. The remedy is more iterations, or a longer adaptation phase,
rather than a different model.

## Checking fit as well as sampling

Once the sampling diagnostics pass,
[`plot_residuals()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/plot_residuals.md)
asks whether the fitted curves actually track the observations, by
plotting each measurement’s residual against the day it was taken.

``` r

plot_residuals(fitted_model)
```

![](diagnostics_files/figure-html/residuals-1.png)

Residuals scattered around zero with no pattern in time mean the
two-phase curve has captured the shape of the response. A run of
residuals with the same sign in one part of the time axis means it has
not, which is a question about the model rather than about the chains.

## What to do when a diagnostic fails

In rough order of what to try first:

1.  **Run longer.** More iterations raise the effective sample size
    directly, and give a slow-mixing chain the time to cover the
    posterior. See the `niter`, `nmc`, `nburn` and `nadapt` arguments of
    [`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/run_serodynamics.md),
    whose defaults are deliberately small so that the examples run
    quickly.
2.  **Look at one parameter at a time.** Pass `param` and `iso` to
    narrow the plots to the combination that failed, rather than reading
    twenty panels.
3.  **Check the priors.**
    [`prep_priors()`](https:/ucd-serg.github.io/serodynamics/preview/pr356/reference/prep_priors.md)
    sets the hyperpriors for the population parameters; a prior that
    excludes the scale of the data will hold a chain away from where the
    likelihood wants it.
4.  **Check the data for the stratum that failed.** A stratum with few
    participants, or with no measurements in the decay phase, gives the
    decay parameters almost nothing to identify themselves with.

Thinning is deliberately not on that list: it discards draws and, for a
fixed amount of computation, cannot improve an effective sample size.

## Session info

``` r

sessioninfo::session_info()
#> ─ Session info ───────────────────────────────────────────────────────────────
#>  setting  value
#>  version  R version 4.6.2 (2026-10-29)
#>  os       Ubuntu 26.04.1 LTS
#>  system   x86_64, linux-gnu
#>  ui       X11
#>  language en-US
#>  collate  C.UTF-8
#>  ctype    C.UTF-8
#>  tz       UTC
#>  date     2026-12-26
#>  pandoc   3.8.3 @ /opt/hostedtoolcache/pandoc/3.8.3/x64/ (via rmarkdown)
#>  quarto   1.11.10 @ /usr/local/bin/quarto
#> 
#> ─ Packages ───────────────────────────────────────────────────────────────────
#>  package        * version    date (UTC) lib source
#>  cli              3.6.6      2026-04-09 [1] CRAN (R 4.6.2)
#>  coda             0.19-4.1   2024-01-31 [1] CRAN (R 4.6.2)
#>  codetools        0.2-20     2024-03-31 [3] CRAN (R 4.6.2)
#>  digest           0.6.39     2025-11-19 [1] CRAN (R 4.6.2)
#>  doParallel       1.0.17     2022-02-07 [1] CRAN (R 4.6.2)
#>  dplyr            1.2.1      2026-04-03 [1] CRAN (R 4.6.2)
#>  evaluate         1.0.5      2025-08-27 [1] CRAN (R 4.6.2)
#>  farver           2.1.2      2024-05-13 [1] CRAN (R 4.6.2)
#>  fastmap          1.2.0      2024-05-15 [1] CRAN (R 4.6.2)
#>  foreach          1.5.2      2022-02-02 [1] CRAN (R 4.6.2)
#>  generics         0.1.4      2025-05-09 [1] CRAN (R 4.6.2)
#>  GGally           2.5.0      2026-11-09 [1] CRAN (R 4.6.2)
#>  ggmcmc           1.5.1.2    2025-10-02 [1] CRAN (R 4.6.2)
#>  ggplot2          4.0.5      2026-12-03 [1] CRAN (R 4.6.2)
#>  ggstats          0.14.0     2026-09-02 [1] CRAN (R 4.6.2)
#>  glue             1.8.1      2026-04-17 [1] CRAN (R 4.6.2)
#>  gtable           0.3.6      2024-10-25 [1] CRAN (R 4.6.2)
#>  htmltools        0.5.9      2025-12-04 [1] CRAN (R 4.6.2)
#>  iterators        1.0.14     2022-02-05 [1] CRAN (R 4.6.2)
#>  jsonlite         2.1.0      2026-12-22 [1] CRAN (R 4.6.2)
#>  knitr            1.53       2026-12-23 [1] CRAN (R 4.6.2)
#>  labeling         0.4.3      2023-08-29 [1] CRAN (R 4.6.2)
#>  lattice          0.23-1     2026-08-12 [3] CRAN (R 4.6.2)
#>  lifecycle        1.0.5      2026-01-08 [1] CRAN (R 4.6.2)
#>  magrittr         2.0.5      2026-04-04 [1] CRAN (R 4.6.2)
#>  MASS             7.3-66     2026-07-15 [3] CRAN (R 4.6.2)
#>  otel             0.3.0      2026-11-07 [1] CRAN (R 4.6.2)
#>  pillar           1.11.1     2025-09-17 [1] CRAN (R 4.6.2)
#>  pkgconfig        2.0.3      2019-09-22 [1] CRAN (R 4.6.2)
#>  purrr            1.3.0      2026-12-15 [1] CRAN (R 4.6.2)
#>  R6               2.6.1      2025-02-15 [1] CRAN (R 4.6.2)
#>  RColorBrewer     1.1-3      2022-04-03 [1] CRAN (R 4.6.2)
#>  Rcpp             1.1.2      2026-07-05 [1] CRAN (R 4.6.2)
#>  rjags            5-6        2026-12-02 [1] CRAN (R 4.6.2)
#>  rlang            1.3.0      2026-07-05 [1] CRAN (R 4.6.2)
#>  rmarkdown        2.33       2026-12-22 [1] CRAN (R 4.6.2)
#>  rngtools         1.5.2      2021-09-20 [1] CRAN (R 4.6.2)
#>  runjags          2.3.1-1    2026-11-23 [1] CRAN (R 4.6.2)
#>  S7               1.0.1      2026-12-04 [1] CRAN (R 4.6.2)
#>  scales           1.4.0      2025-04-24 [1] CRAN (R 4.6.2)
#>  serocalculator   1.4.1      2026-03-25 [1] CRAN (R 4.6.2)
#>  serodynamics   * 0.1.0.9044 2026-12-26 [1] local
#>  sessioninfo      1.2.4      2026-06-04 [1] CRAN (R 4.6.2)
#>  tibble           3.3.1      2026-01-11 [1] CRAN (R 4.6.2)
#>  tidyr            1.3.2      2025-12-19 [1] CRAN (R 4.6.2)
#>  tidyselect       1.2.1      2024-03-11 [1] CRAN (R 4.6.2)
#>  vctrs            0.7.4      2026-12-10 [1] CRAN (R 4.6.2)
#>  withr            3.0.3      2026-06-19 [1] CRAN (R 4.6.2)
#>  xfun             0.64       2026-12-17 [1] CRAN (R 4.6.2)
#>  yaml             2.3.12     2025-12-10 [1] CRAN (R 4.6.2)
#> 
#>  [1] /home/runner/work/_temp/Library
#>  [2] /opt/R/4.6.2/lib/R/site-library
#>  [3] /opt/R/4.6.2/lib/R/library
#>  * ── Packages attached to the search path.
#> 
#> ──────────────────────────────────────────────────────────────────────────────
```

## Reference

Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., and Bürkner, P.-C.
(2021). Rank-normalization, folding, and localization: An improved Rhat
for assessing convergence of MCMC (with discussion). *Bayesian Analysis*
16(2), 667-718. <https://doi.org/10.1214/20-BA1221>
