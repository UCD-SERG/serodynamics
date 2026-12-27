# Density Plot Diagnostics

plot_density() takes a [list](https://rdrr.io/r/base/list.html) output
from
[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr355/reference/run_serodynamics.md)
to create density plots for each chain run in the mcmc estimation.
Defaults will produce every combination of antigen/antibody, parameters,
and stratifications, unless otherwise specified. Antigen/antibody
combinations and stratifications will vary by analysis. The antibody
dynamic curve includes the following parameters:

- y0 = baseline antibody concentration

- y1 = peak antibody concentration

- t1 = time to peak

- shape = shape parameter

- alpha = decay rate

## Usage

``` r
plot_density(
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

  - `alpha` = posterior estimate of decay rate

  - `shape` = posterior estimate of shape parameter

  - `t1` = posterior estimate of time to peak

  - `y0` = posterior estimate of baseline antibody concentration

  - `y1` = posterior estimate of peak antibody concentration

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

A [`base::list()`](https://rdrr.io/r/base/list.html) of
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
objects producing density plots for all the specified input.

## Author

Sam Schildhauer

## Examples

``` r

data <- serodynamics::nepal_sees_jags_output

# Specifying isotype and stratification for traceplot.
plot_density(
             data = data,
             iso = "HlyE_IgA",
             strat = "typhi")
#> $typhi
#> $typhi$HlyE_IgA

#> 
#> 

# Diagnosing the population-level parameters instead of the predictive
# distribution for a new individual. `plot_density()` returns a list indexed
# by stratum and then antigen-isotype.
density_plots <- plot_density(
                              data = data,
                              iso = "HlyE_IgA",
                              strat = "typhi",
                              param_source = "population")
density_plots[["typhi"]][["HlyE_IgA"]]
```
