# Choosing priors

## Why the priors need a decision

[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/run_serodynamics.md)
has no default priors:
[`prep_priors()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/prep_priors.md)
aborts unless you pass all five of its hyperprior arguments. That is
deliberate, because the model is parameterized on the log scale and a
number that looks modest there can be an extreme statement about
antibody concentrations. This article explains what each argument is a
prior on, how to read it on the scale your data are measured in, and how
to choose values from the data in front of you.

``` r

library(serodynamics)
library(dplyr)
```

## What the model puts a prior on

Each participant has one vector of five curve parameters per
antigen-isotype, and the model samples it on the log scale:

| Coordinate | Sampled quantity | Natural-scale parameter |
|----|----|----|
| 1 | `log(y0)` | `y0`, the baseline concentration |
| 2 | `log(y1 - y0)` | `y1`, the peak, as `y0` plus this rise |
| 3 | `log(t1)` | `t1`, the days to peak |
| 4 | `log(alpha)` | `alpha`, the decay rate |
| 5 | `log(shape - 1)` | `shape`, the decay exponent `r`, which is above 1 |

Three consequences follow from that table, and between them they account
for most prior-setting mistakes:

- The prior on the peak is a prior on the **rise above baseline**, not
  on the peak itself.
- `shape` cannot be 1 or less, because coordinate 5 is `log(shape - 1)`.
  The exponential-decay model is the case `shape = 1`, which is a
  different model file rather than a prior. Fitting it with
  `run_serodynamics(decay_type = "exponential")` drops that coordinate,
  so `mu_hyp_param`, `prec_hyp_param` and `omega_param` take four values
  rather than five, covering `y0`, `y1 - y0`, `t1` and `alpha` in that
  order.
- Every prior mean is a log, so it is a prior on the **median** of a
  lognormal, not on its mean.

Those parameters are then built up through three levels, each with its
own hyperprior:

1.  The population mean vector of the five coordinates, drawn from a
    multivariate normal with mean `mu_hyp_param` and precision
    `diag(prec_hyp_param)`.
2.  The between-individual precision matrix, drawn from a Wishart with
    scale matrix `diag(omega_param)` and `wishdf_param` degrees of
    freedom.
3.  The measurement precision on the log scale, drawn from a gamma with
    shape `prec_logy_hyp_param[1]` and rate `prec_logy_hyp_param[2]`.

## Reading a prior on the scale of the data

The priors below are the ones the getting-started article uses, taken
from [Aiemjoy et
al. (2022)](https://doi.org/10.1016/S2666-5247(22)00114-8).

``` r

mu_hyp_param <- c(1.0, 7.0, 1.0, -4.0, -1.0)
prec_hyp_param <- c(1.0, 0.0001, 1.0, 0.001, 1.0)
omega_param <- c(1.0, 50.0, 1.0, 10.0, 1.0)
wishdf_param <- 20
prec_logy_hyp_param <- c(4.0, 1.0)
```

Taking the exponential of `mu_hyp_param` turns it back into the
quantities the curve is drawn in:

``` r

coordinates <- c("log(y0)", "log(y1 - y0)", "log(t1)", "log(alpha)",
                 "log(shape - 1)")
natural <- c(
  exp(mu_hyp_param[1]),
  exp(mu_hyp_param[2]),
  exp(mu_hyp_param[3]),
  exp(mu_hyp_param[4]),
  exp(mu_hyp_param[5]) + 1
)
tibble::tibble(
  coordinate = coordinates,
  prior_mean = mu_hyp_param,
  natural_scale = round(natural, 4)
)
#> # A tibble: 5 × 3
#>   coordinate     prior_mean natural_scale
#>   <chr>               <dbl>         <dbl>
#> 1 log(y0)                 1        2.72  
#> 2 log(y1 - y0)            7     1097.    
#> 3 log(t1)                 1        2.72  
#> 4 log(alpha)             -4        0.0183
#> 5 log(shape - 1)         -1        1.37
```

So this prior says that a typical individual starts near 2.7 units,
rises by about 1,100 units to a peak about 2.7 days after infection, and
then decays with a rate of about 0.018 and an exponent of about 1.37.

`prec_hyp_param` says how firmly it says it. A precision is an inverse
variance, so the prior standard deviation of each population mean, on
the log scale, is its reciprocal square root:

``` r

tibble::tibble(
  coordinate = coordinates,
  precision = prec_hyp_param,
  prior_sd_log_scale = round(1 / sqrt(prec_hyp_param), 2)
)
#> # A tibble: 5 × 3
#>   coordinate     precision prior_sd_log_scale
#>   <chr>              <dbl>              <dbl>
#> 1 log(y0)           1                     1  
#> 2 log(y1 - y0)      0.0001              100  
#> 3 log(t1)           1                     1  
#> 4 log(alpha)        0.001                31.6
#> 5 log(shape - 1)    1                     1
```

Two of those are effectively flat: a prior standard deviation of 100 on
`log(y1 - y0)` spans every rise the assay could record and a great many
it could not. That is a reasonable thing to do when the data are
informative about the peak, which they usually are, but it is a choice
to make knowingly rather than by copying.

## How much individuals are allowed to differ

`omega_param` and `wishdf_param` together set the prior on the
between-individual precision matrix. A Wishart with scale matrix `R` and
`k` degrees of freedom has mean `k * solve(R)`, so the prior mean
precision for each coordinate is `wishdf_param / omega_param`, and the
between-individual spread it implies on the log scale is roughly the
reciprocal square root of that:

``` r

prior_mean_precision <- wishdf_param / omega_param
tibble::tibble(
  coordinate = coordinates,
  omega = omega_param,
  prior_mean_precision = round(prior_mean_precision, 3),
  approx_sd_log_scale = round(1 / sqrt(prior_mean_precision), 2)
)
#> # A tibble: 5 × 4
#>   coordinate     omega prior_mean_precision approx_sd_log_scale
#>   <chr>          <dbl>                <dbl>               <dbl>
#> 1 log(y0)            1                 20                  0.22
#> 2 log(y1 - y0)      50                  0.4                1.58
#> 3 log(t1)            1                 20                  0.22
#> 4 log(alpha)        10                  2                  0.71
#> 5 log(shape - 1)     1                 20                  0.22
```

A log-scale standard deviation of 1.58 on `log(y1 - y0)`, as here, means
individual peaks are expected to span roughly a factor of
`exp(2 * 1.58)`, about 24-fold, between one standard deviation below and
one above the population mean. The tightest coordinates, at 0.22, hold
individuals within about 25 percent of the population median.

`wishdf_param` is the strength of that statement rather than its
content. Raising it concentrates the prior around the same mean
precision; lowering it to 5 or 10 makes the prior weakly informative,
which is the documented remedy when a model looks over-regularized. Note
that the number of degrees of freedom cannot be less than the number of
parameters, so 5 is the floor for the power-decay model.

## How noisy the measurements are allowed to be

`prec_logy_hyp_param` is a gamma prior on the precision of the
observations around the fitted curve, on the log scale. Its mean is
`shape / rate`, which turns into a measurement standard deviation the
same way:

``` r

gamma_shape <- prec_logy_hyp_param[1]
gamma_rate <- prec_logy_hyp_param[2]
mean_precision <- gamma_shape / gamma_rate
c(
  mean_precision = mean_precision,
  sd_log_scale = round(1 / sqrt(mean_precision), 3),
  fold_error = round(exp(1 / sqrt(mean_precision)), 3)
)
#> mean_precision   sd_log_scale     fold_error 
#>          4.000          0.500          1.649
```

A log-scale standard deviation of 0.5 is a multiplicative error of about
1.65 on the measured concentration, which is a generous allowance for
assay noise and lets the curve pass near rather than through each point.

## Choosing values from your own data

The parameters are concentrations and times, so the data themselves
bound most of the choices. Reading the baseline and the peak off the
observed series is a rough heuristic rather than an estimate, for a
reason worth stating first: `y0` is the concentration before infection,
and a study enrolling people at fever onset never measures it. Of this
assay’s 459 observations only one is at or before day 0, and the 53
within the first week are already on the way up, so their median is a
ceiling on the baseline rather than a reading of it. Taken that way the
numbers still bound the choice:

``` r

observed <- nepal_sees |>
  dplyr::filter(.data$antigen_iso == "HlyE_IgA")

baseline <- observed |>
  dplyr::filter(.data$dayssincefeveronset <= 7) |>
  dplyr::pull("result")

peak <- observed |>
  dplyr::summarize(peak = max(.data$result), .by = id) |>
  dplyr::pull("peak")

# The rise is also summarized per person, since a difference of medians is
# not a median of differences.
rises <- observed |>
  dplyr::summarize(
    rise = max(.data$result) - min(.data$result),
    .by = id
  ) |>
  dplyr::pull("rise")

c(
  median_early = round(median(baseline), 2),
  log_median_early = round(log(median(baseline)), 2),
  median_peak = round(median(peak), 2),
  log_rise_of_medians = round(log(median(peak) - median(baseline)), 2),
  log_median_rise = round(log(median(rises)), 2)
)
#>        median_early    log_median_early         median_peak log_rise_of_medians 
#>               19.19                2.95               41.28                3.10 
#>     log_median_rise 
#>                2.76
```

Neither lands where the example prior puts it. The earliest observations
have a log median of 2.95, about two prior standard deviations above the
prior mean of 1.0 on `log(y0)`, and since that is a ceiling the true
baseline sits somewhere below it and still well above 1.0. The rise is
3.10 on the difference of medians and 2.76 on the median of each
person’s own rise, against a prior mean of 7.0. The second disagreement
does not matter, because the precision on that coordinate is 0.0001 and
the prior is flat enough to be overruled by the first observation; the
first one does, because the precision on `log(y0)` is 1.0, which is a
prior standard deviation of one log unit. So a prior like this one is
pulling the baseline down, and a prior mean between 1.0 and 2.95 would
sit better with what these data show. This is the kind of check worth
running before a fit rather than after it.

For `t1`, the days to peak, the usable information is in the sampling
design: a study whose first follow-up visit is at day 7 cannot
distinguish a peak at day 2 from one at day 4. A prior mean of `log(3)`
with a log-scale standard deviation of 1 covers roughly one to eight
days, which spans the range such a design can speak to; how sharp to
make it is a judgment call rather than something the data decide.

For `alpha` and `shape`, published fits for the same assay are usually a
better source than the data at hand, because the decay phase is where
these studies have the fewest observations. If a stratum has no
measurements beyond the peak at all, the decay parameters are identified
by the prior alone, which
[`plot_rhat()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/plot_rhat.md)
and
[`plot_density()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/plot_density.md)
will show as a posterior that has barely moved from where the prior put
it.

## The priors travel with the fit

[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/run_serodynamics.md)
stores what it used, so a fit can be audited after the fact:

``` r

fitted_model <- nepal_sees_jags_output |>
  suppressWarnings()

attr(fitted_model, "priors")
#> $mu_hyp_param
#> [1]  1  7  1 -4 -1
#> 
#> $prec_hyp_param
#> [1] 1e+00 1e-04 1e+00 1e-03 1e+00
#> 
#> $omega_param
#> [1]  1 50  1 10  1
#> 
#> $wishdf_param
#> [1] 20
#> 
#> $prec_logy_hyp_param
#> [1] 4 1
```

The same list is attached to the output of
[`prep_priors()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/prep_priors.md)
itself, as a `"used_priors"` attribute, which is where
[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/run_serodynamics.md)
takes it from.

[`prep_priors()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/prep_priors.md)
can also be called directly, which is the quickest way to see what a set
of arguments expands into before spending an hour of sampling on it:

``` r

priors <- prep_priors(
  max_antigens = 1,
  mu_hyp_param = mu_hyp_param,
  prec_hyp_param = prec_hyp_param,
  omega_param = omega_param,
  wishdf_param = wishdf_param,
  prec_logy_hyp_param = prec_logy_hyp_param
)
str(priors, max.level = 1)
#> List of 6
#>  $ n_params     : int 5
#>  $ mu.hyp       : num [1, 1:5] 1 7 1 -4 -1
#>  $ prec.hyp     : num [1, 1:5, 1:5] 1e+00 0e+00 0e+00 0e+00 0e+00 0e+00 1e-04 0e+00 0e+00 0e+00 ...
#>  $ omega        : num [1, 1:5, 1:5] 1 0 0 0 0 0 50 0 0 0 ...
#>  $ wishdf       : num 20
#>  $ prec.logy.hyp: num [1, 1:2] 4 1
#>  - attr(*, "class")= chr [1:2] "curve_params_priors" "list"
#>  - attr(*, "used_priors")=List of 5
```

## Symptoms of a prior that is too tight

- A parameter whose posterior sits on top of its prior, and barely moves
  when the data change, is identified by the prior rather than the data.
  Compare
  [`plot_density()`](https:/ucd-serg.github.io/serodynamics/preview/pr357/reference/plot_density.md)
  against the prior mean to see it.
- Chains that mix well for every parameter except one, with that one
  pinned to a narrow band, point at a precision in `prec_hyp_param` that
  is too high for the coordinate.
- An Rhat that fails for `alpha` and `shape` together is consistent with
  a weakly identified decay phase, since both parameters enter the
  recovery phase through the same solution and a short follow-up window
  can leave more than one pair describing it about equally well. A large
  `wishdf_param` holds each individual’s parameters closer to the
  population mean, so it is worth varying when that happens, though the
  diagnostics cannot say on their own which of the two is at fault.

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
#>  dplyr          * 1.2.1      2026-04-03 [1] CRAN (R 4.6.2)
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
#>  serodynamics   * 0.1.0.9045 2026-12-26 [1] local
#>  sessioninfo      1.2.4      2026-06-04 [1] CRAN (R 4.6.2)
#>  tibble           3.3.1      2026-01-11 [1] CRAN (R 4.6.2)
#>  tidyr            1.3.2      2025-12-19 [1] CRAN (R 4.6.2)
#>  tidyselect       1.2.1      2024-03-11 [1] CRAN (R 4.6.2)
#>  utf8             1.2.6      2025-06-08 [1] CRAN (R 4.6.2)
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
