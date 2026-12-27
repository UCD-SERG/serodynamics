# Plot Effective Sample Size Diagnostics

plot_ess() takes a [list](https://rdrr.io/r/base/list.html) output from
[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr349/reference/run_serodynamics.md)
to create summary diagnostics for each chain run in the mcmc estimation.
Defaults will produce every combination of antigen/antibody, parameters,
and stratifications, unless otherwise specified. At least 2 chains are
required to run function. Antigen/antibody combinations and
stratifications will vary by analysis. The antibody dynamic curve
includes the following parameters:

- y0 = baseline antibody concentration

- y1 = peak antibody concentration

- t1 = time to peak

- shape = the exponent of the power-law decay, shown as `r` in the plots

- alpha = decay rate

## Usage

``` r
plot_ess(
  data,
  iso = unique(data$Iso_type),
  param = unique(data$Parameter),
  strat = unique(data$Stratification)
)
```

## Arguments

- data:

  A [list](https://rdrr.io/r/base/list.html) outputted from
  [`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr349/reference/run_serodynamics.md).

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

  - `shape` = posterior estimate of the exponent of the power-law decay,
    shown as `r` in the plots

  - `alpha` = posterior estimate of decay rate

- strat:

  Specify [character](https://rdrr.io/r/base/character.html) string to
  produce plots of specific stratification entered in quotes.

## Value

A [list](https://rdrr.io/r/base/list.html) of
[ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
objects showing the proportion of effective samples taken/total samples
taken for all parameter iso combinations. The estimate with the highest
proportion of effective samples taken will be listed first.

## Parameter notation

The antibody response curve has five subject-level parameters. The names
below are the ones the package uses; a few of them have a second name,
so this is the mapping.

- `y0`: baseline antibody concentration.

- `y1`: peak antibody concentration, equal to `y0` plus the increase
  above baseline.

- `t1`: time to peak.

- `alpha`: decay rate.

- `r`: the exponent of the power-law decay. The JAGS model monitors this
  parameter under the name `shape` (`inst/extdata/model.jags`), so
  `shape` is what the `Parameter` column of an `sr_model` object holds
  and what
  [`plot_rhat()`](https:/ucd-serg.github.io/serodynamics/preview/pr349/reference/plot_rhat.md),
  `plot_ess()`,
  [`plot_density()`](https:/ucd-serg.github.io/serodynamics/preview/pr349/reference/plot_density.md)
  and
  [`plot_trace()`](https:/ucd-serg.github.io/serodynamics/preview/pr349/reference/plot_trace.md)
  accept in their `param` argument. Everything a reader sees says `r`:
  the plots label it `r`,
  [`postprocess_jags_output()`](https:/ucd-serg.github.io/serodynamics/preview/pr349/reference/postprocess_jags_output.md)
  renames the column to `r` on export, and
  [`serocalculator::as_sr_params()`](https://rdrr.io/pkg/serocalculator/man/as_sr_params.html)
  expects `r`. The exponential decay model does not estimate it, and
  reports `shape = 1` so that the output keeps a common structure.

`rho` is not another name for `r`. It is a separate derived quantity,
`rho = 1 / (r - 1)`, used inside the plasma-cell decay-rate density that
`wdens()` evaluates.

## Author

Sam Schildhauer

## Examples

``` r

data <- serodynamics::nepal_sees_jags_output

plot_ess(data = data,
         iso = "HlyE_IgA",
         strat = "typhi")
```
