# Plot Effective Sample Size Diagnostics

plot_ess() takes a [list](https://rdrr.io/r/base/list.html) output from
[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr355/reference/run_serodynamics.md)
to create summary diagnostics for each chain run in the mcmc estimation.
Defaults will produce every combination of antigen/antibody, parameters,
and stratifications, unless otherwise specified. At least 2 chains are
required to run function. Antigen/antibody combinations and
stratifications will vary by analysis. The antibody dynamic curve
includes the following parameters:

- y0 = baseline antibody concentration

- y1 = peak antibody concentration

- t1 = time to peak

- shape = shape parameter

- alpha = decay rate

## Usage

``` r
plot_ess(
  data,
  iso = unique(data$Iso_type),
  param = unique(data$Parameter),
  strat = unique(data$Stratification),
  param_source = "predictive"
)
```

## Arguments

- data:

  A [list](https://rdrr.io/r/base/list.html) outputted from
  [`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr355/reference/run_serodynamics.md).

- iso:

  Specify [character](https://rdrr.io/r/base/character.html) string to
  produce plots of only a specific antigen/antibody combination, entered
  with quotes. Default outputs all antigen/antibody combinations.

- param:

  Specify [character](https://rdrr.io/r/base/character.html) string to
  produce plots of only a specific parameter, entered with quotes.
  Options include:

  - `y0` = posterior estimate of baseline antibody concentration

  - `y1` = posterior estimate of peak antibody concentration

  - `t1` = posterior estimate of time to peak

  - `shape` = posterior estimate of shape parameter

  - `alpha` = posterior estimate of decay rate

- strat:

  Specify [character](https://rdrr.io/r/base/character.html) string to
  produce plots of specific stratification entered in quotes.

- param_source:

  [character](https://rdrr.io/r/base/character.html); which posterior
  draws to diagnose:

  - `"predictive"` (default): the predictive distribution for a new
    individual, which is the `"newperson"` subject in the draws. These
    are reported on the antibody response curve's own scale.

  - `"population"`: the population-level `mu.par` draws, which requires
    the model to have been fitted with
    `run_serodynamics(..., with_pop_params = TRUE)`. These are reported
    on the scale the model samples them on, so `param = "y1"` is labeled
    `log(y1 - y0)` and the values can be negative.

## Value

A [list](https://rdrr.io/r/base/list.html) of
[ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
objects showing the proportion of effective samples taken/total samples
taken for all parameter iso combinations. The estimate with the highest
proportion of effective samples taken will be listed first.

## Author

Sam Schildhauer

## Examples

``` r

data <- serodynamics::nepal_sees_jags_output

plot_ess(data = data,
         iso = "HlyE_IgA",
         strat = "typhi")


# Diagnosing the population-level parameters instead of the predictive
# distribution for a new individual.
plot_ess(data = data,
         iso = "HlyE_IgA",
         strat = "typhi",
         param_source = "population")
```
