# Extract posterior samples of the curve parameters

`params()` is to a seroresponse model what
[`stats::coef()`](https://rdrr.io/r/stats/coef.html) is to a regression:
it returns the fitted curve parameters, one row per posterior draw, on
the scale the antibody response curve uses rather than the log scale the
JAGS model samples on.

These are the samples
[`plot_serocurve()`](https:/ucd-serg.github.io/serodynamics/preview/pr350/reference/plot_serocurve.md)
draws its curves from, so the same numbers behind a plot can be
summarized, exported, or plotted another way without reaching into the
object's attributes.

## Usage

``` r
params(object, ...)

# S3 method for class 'sr_model'
params(
  object,
  antigen_iso = unique(object$Iso_type),
  strat = unique(object$Stratification),
  param_source = "predictive",
  ...
)
```

## Arguments

- object:

  An `sr_model` object returned by
  [`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr350/reference/run_serodynamics.md).

- ...:

  Passed on to methods.

- antigen_iso:

  A [character](https://rdrr.io/r/base/character.html) vector of
  antigen-isotype combinations to return. Defaults to all of those
  present in the subject-level draws.

- strat:

  A [character](https://rdrr.io/r/base/character.html) vector of
  stratification levels to return. Defaults to all of those present in
  the subject-level draws.

- param_source:

  [character](https://rdrr.io/r/base/character.html); which posterior
  samples to return:

  - `"predictive"` (default): the predictive distribution for a new
    individual drawn from the population-level prior, which is the
    `"newperson"` subject in the draws.

  - `"population"`: the population-level `mu.par` samples, which
    requires the model to have been fitted with
    `run_serodynamics(..., with_pop_params = TRUE)`.

## Value

A
[tibble::tbl_df](https://tibble.tidyverse.org/reference/tbl_df-class.html)
with one row per posterior draw, per antigen-isotype, per stratum, and
the columns:

- `Chain`, `Iteration`: which draw the row comes from.

- `Iso_type`, `Stratification`:
  [factor](https://rdrr.io/r/base/factor.html)s naming the
  antigen-isotype and the stratum.

- `y0`, `y1`, `t1`, `alpha`, `shape`: the curve parameters. `shape` is
  the exponent of the power-law decay, documented as `r`; for
  `decay_type = "exponential"` it is the fixed value 1.

## Examples

``` r
nepal_sees_jags_output |>
  params(param_source = "population") |>
  head()
#> # A tibble: 6 × 9
#>   Chain Iteration Iso_type Stratification    y0    y1    t1   alpha shape
#>   <int>     <int> <fct>    <fct>          <dbl> <dbl> <dbl>   <dbl> <dbl>
#> 1     1         1 HlyE_IgA typhi           2.36  664.  3.66 0.00761  1.42
#> 2     1         2 HlyE_IgA typhi           2.40  734.  3.64 0.00787  1.44
#> 3     1         3 HlyE_IgA typhi           2.45  820.  3.51 0.00860  1.40
#> 4     1         4 HlyE_IgA typhi           2.45  706.  3.49 0.00777  1.42
#> 5     1         5 HlyE_IgA typhi           2.46  711.  3.61 0.00735  1.43
#> 6     1         6 HlyE_IgA typhi           2.35  701.  3.49 0.00755  1.41
```
