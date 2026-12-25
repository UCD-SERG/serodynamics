# Run Jags Model

`run_serodynamics()` takes a data frame and adjustable MCMC inputs to
[`runjags::run.jags()`](https://rdrr.io/pkg/runjags/man/run.jags.html)
as an MCMC Bayesian model to estimate antibody dynamic curve parameters.
The
[`rjags::jags.model()`](https://rdrr.io/pkg/rjags/man/jags.model.html)
models seroresponse dynamics to an infection. Priors are required for
modeling and must be specified prior to running `run_serodynamics`. The
antibody dynamic curve includes the following parameters:

- y0 = baseline antibody concentration

- y1 = peak antibody concentration, equal to the baseline `y0` plus the
  increase above baseline. The model's population mean (`mu_hyp_param`)
  is placed on `log(y1 - y0)`, the log of that increase, rather than on
  `log(y1)`.

- t1 = time to peak

- shape = shape parameter, estimated for power decay and fixed at 1 for
  exponential decay

- alpha = decay rate

## Usage

``` r
run_serodynamics(
  data,
  file_mod = NULL,
  decay_type = "power",
  nchain = 4,
  nadapt = 0,
  nburn = 0,
  nmc = 100,
  niter = 100,
  strat = NA,
  with_post = FALSE,
  with_pop_params = FALSE,
  preclogy_per_iso = FALSE,
  ...
)
```

## Arguments

- data:

  A [data.frame](https://rdrr.io/r/base/data.frame.html) of longitudinal
  antibody measurements, with one row per biomarker measurement, as made
  by
  [`as_case_data()`](https:/ucd-serg.github.io/serodynamics/preview/pr358/reference/as_case_data.md).
  It must contain:

  - a participant ID column;

  - an `antigen_iso` column naming the antigen-isotype of each
    measurement;

  - a `visit_num` column numbering each participant's visits
    ([`as_case_data()`](https:/ucd-serg.github.io/serodynamics/preview/pr358/reference/as_case_data.md)
    adds it);

  - a column with the time since seroconversion (in days);

  - a column with the measured antibody value.

  If `strat` is used, `data` must also contain the column that `strat`
  names.

- file_mod:

  The model file path. If `NULL`, a built-in model file is selected
  based on `decay_type`. If supplied, its parameterization must be
  compatible with `decay_type`.

- decay_type:

  A [character](https://rdrr.io/r/base/character.html) string specifying
  the decay function used in the model. Options are `"power"` and
  `"exponential"`. Default is `"power"`. The `"power"` option uses
  `y(t) = (y1^(1-shape) - (1-shape)*alpha*(t-t1))^(1/(1-shape))`. The
  `"exponential"` option uses `y(t) = y1 * exp(-alpha*(t-t1))`. The
  exponential model does not estimate `shape`; its processed output
  includes `shape = 1` as a fixed value to preserve the common output
  structure. Note:
  [`prep_priors()`](https:/ucd-serg.github.io/serodynamics/preview/pr358/reference/prep_priors.md)
  validates 5-element prior vector for power decay and 4-element prior
  vectors for exponential decay (the fifth (`shape`) prior is excluded
  in exponential decay).

- nchain:

  An [integer](https://rdrr.io/r/base/integer.html) between 1 and 4 that
  specifies the number of MCMC chains to be run per jags model.

- nadapt:

  An [integer](https://rdrr.io/r/base/integer.html) specifying the
  number of adaptations per chain.

- nburn:

  An [integer](https://rdrr.io/r/base/integer.html) specifying the
  number of burn ins before sampling.

- nmc:

  An [integer](https://rdrr.io/r/base/integer.html) specifying the
  number of samples in posterior chains.

- niter:

  An [integer](https://rdrr.io/r/base/integer.html) specifying the
  number of iterations.

- strat:

  A [character](https://rdrr.io/r/base/character.html) string specifying
  the stratification variable, entered in quotes.

- with_post:

  A [logical](https://rdrr.io/r/base/logical.html) value specifying
  whether a raw `jags.post` object should be included as an optional
  `"jags.post"` attribute on the returned `sr_model` tibble (see `Value`
  section below for details). Note: These objects can be large.

- with_pop_params:

  A [logical](https://rdrr.io/r/base/logical.html) value specifying
  whether population level parameters should be included as an attribute
  entitled `population_params`. Excluded by default. Note: These objects
  can be large.

- preclogy_per_iso:

  A [logical](https://rdrr.io/r/base/logical.html) value. When `TRUE`
  and `with_pop_params` is also `TRUE`, the `Parameter` column for
  `prec.logy` rows in `population_params` will contain the
  antigen/isotype label (e.g., `"HlyE_IgA"`) rather than the constant
  `"prec.logy"`. This allows grouping by `Parameter` to obtain
  per-isotype precision estimates directly. Default is `FALSE` (all
  `prec.logy` rows share `Parameter = "prec.logy"`; the `Iso_type`
  column distinguishes isotypes).

- ...:

  Arguments passed on to
  [`prep_priors`](https:/ucd-serg.github.io/serodynamics/preview/pr358/reference/prep_priors.md)

  `max_antigens`

  :   An [integer](https://rdrr.io/r/base/integer.html) specifying how
      many antigen-isotypes (biomarkers) will be modeled.

  `mu_hyp_param`

  :   A [numeric](https://rdrr.io/r/base/numeric.html)
      [vector](https://rdrr.io/r/base/vector.html) of 5 values: the
      prior mean of the population mean vector, for each biomarker. The
      model samples the curve parameters on the log scale, so these are
      prior means for, in order:

      - `log(y0)`, the baseline antibody concentration

      - `log(y1 - y0)`, the rise from baseline to the peak (not the peak
        itself)

      - `log(t1)`, the time to peak

      - `log(alpha)`, the decay rate

      - `log(shape - 1)`, where `shape` is the decay exponent `r` When
        `decay_type = "exponential"` the fifth value is omitted, because
        `shape` is fixed at 1, and only 4 values are given.

  `prec_hyp_param`

  :   A [numeric](https://rdrr.io/r/base/numeric.html)
      [vector](https://rdrr.io/r/base/vector.html) of 5 values: the
      diagonal of the precision matrix (inverse variance) of that prior,
      so a value of `p` is a prior standard deviation of `1 / sqrt(p)`
      log units around the corresponding entry of `mu_hyp_param`.
      Off-diagonal entries are zero, so the five coordinates are a
      priori independent. Will be 5 values long corresponding to the 5
      estimated parameters (4 values when `decay_type = "exponential"`).

  `omega_param`

  :   A [numeric](https://rdrr.io/r/base/numeric.html)
      [vector](https://rdrr.io/r/base/vector.html) of 5 values: the
      diagonal of the scale matrix of the Wishart prior on the
      **between-individual** precision matrix, which is the matrix the
      individual parameter vectors are drawn around the population mean
      with. A Wishart with scale matrix `R` and `k` degrees of freedom
      has mean `k * solve(R)`, so these values and `wishdf_param`
      together say how much individuals are expected to differ: the
      prior mean precision of a coordinate is
      `wishdf_param / omega_param`. Will be 5 values long corresponding
      to the 5 estimated parameters (4 values when
      `decay_type = "exponential"`).

  `wishdf_param`

  :   An [integer](https://rdrr.io/r/base/integer.html)
      [vector](https://rdrr.io/r/base/vector.html) of 1 value specifying
      the degrees of freedom of that Wishart prior. Must be 1 value
      long, and cannot be less than the number of estimated parameters.

      - The value of `wishdf_param` controls how informative the Wishart
        prior is. Higher values lead to tighter priors on individual
        variation. Lower values (e.g., 5-10) make the prior more weakly
        informative, which can help improve convergence if the model is
        over-regularized.

  `prec_logy_hyp_param`

  :   A [numeric](https://rdrr.io/r/base/numeric.html)
      [vector](https://rdrr.io/r/base/vector.html) of 2 values: the
      shape and the rate of the gamma prior on the precision of the
      observations around each fitted curve, on the log scale. Its mean
      is `shape / rate`, so `c(4, 1)` is a prior mean precision of 4,
      which is a measurement standard deviation of about 0.5 log units.
      Must be 2 values long.

## Value

An `sr_model` class object: a subclass of
[tibble::tbl_df](https://tibble.tidyverse.org/reference/tbl_df-class.html)
that contains MCMC samples from the joint posterior distribution of the
model parameters, conditional on the provided input `data`, including
the following:

- `Iteration` = Number of sampling iterations

- `Chain` = Number of MCMC chains run; between 1 and 4

- `Parameter` = Parameter being estimated. Includes the following:

  - `y0` = Posterior estimate of baseline antibody concentration

  - `y1` = Posterior estimate of peak antibody concentration

  - `t1` = Posterior estimate of time to peak

  - `alpha` = Posterior estimate of decay rate

  - `shape` = shape parameter, estimated for power decay and fixed at 1
    for exponential decay

- `Iso_type` = Antibody/antigen type combination being evaluated

- `Stratification` = The variable used to stratify jags model

- `Subject` = ID of subject being evaluated

- `value` = Estimated value of the parameter

- The following [attributes](https://rdrr.io/r/base/attributes.html) are
  included in the output:

  - `class`: Class of the output object.

  - `nChains`: Number of chains run.

  - `nParameters`: The amount of parameters estimated in the model.

  - `nIterations`: Number of iteration specified.

  - `nBurnin`: Number of burn ins.

  - `nThin`: Thinning number (niter/nmc).

  - `population_params`: Optionally included modeled population
    parameters, returned as a
    [data.frame](https://rdrr.io/r/base/data.frame.html) and excluded by
    default. Columns include `Iteration`, `Chain`, `Parameter`,
    `Iso_type`, `Stratification`, `Population_Parameter`, and `value`.

    - `Population_Parameter` identifies which modeled population
      parameter is represented:

      - `mu.par` = The population means of the host-specific model
        parameters (on logarithmic scales): `log(y0)`, `log(y1 - y0)`,
        `log(t1)`, `log(alpha)`, and `log(shape - 1)`. `y1` and `shape`
        are transformed this way, so these means are not on the same
        scale as the `y1` and `shape` values above; shape is not
        included for exponential decay.

      - `prec.par` = The population precision matrix of the
        hyperparameters (with diagonal elements equal to inverse
        variances). The two parameters listed (separated by commas)
        represent the pairwise precision relationship between specified
        parameters.

      - `prec.logy` = A vector of population precisions (inverse
        variances), one per antigen/isotype combination.

  - `priors`: A [list](https://rdrr.io/r/base/list.html) that summarizes
    the input priors, including:

    - `mu_hyp_param`

    - `prec_hyp_param`

    - `omega_param`

    - `wishdf`

    - `prec_logy_hyp_param`

  - `original_data`: The original input `data`, stored so that fitted
    and residual values can be computed on demand (e.g. by
    [`plot_residuals()`](https:/ucd-serg.github.io/serodynamics/preview/pr358/reference/plot_residuals.md))
    via
    [`calc_fit_mod()`](https:/ucd-serg.github.io/serodynamics/preview/pr358/reference/calc_fit_mod.md).
    The attachment of `fitted_residuals` as an attribute was removed in
    version 0.1.0.9017.

  - `strat`: The stratification variable name (or
    [NA](https://rdrr.io/r/base/NA.html) when no stratification was
    used), stored alongside `original_data` for the same purpose.

  - `decay_type`: The decay function used (`"power"` or
    `"exponential"`).

  - An optional `"jags.post"` attribute, included when argument
    `with_post` = TRUE.

## Author

Sam Schildhauer

## Examples

``` r
if (!is.element(runjags::findjags(), c("", NULL))) {
  library(runjags)
  set.seed(1)
  library(dplyr)
  strat1 <- serocalculator::typhoid_curves_nostrat_100 |>
    sim_case_data(n = 100) |>
    mutate(strat = "stratum 2")
  strat2 <- serocalculator::typhoid_curves_nostrat_100 |>
    sim_case_data(n = 100) |>
    mutate(strat = "stratum 1")

  dataset <- bind_rows(strat1, strat2)

  fitted_model <- run_serodynamics(
    data = dataset, # The data set input
    file_mod = serodynamics_example("model.jags"),
    nchain = 4, # Number of mcmc chains to run
    nadapt = 100, # Number of adaptations to run
    nburn = 100, # Number of unrecorded samples before sampling begins
    nmc = 1000,
    niter = 2000, # Number of iterations
    strat = "strat", # Variable to be stratified
    mu_hyp_param = c(1.0, 7.0, 1.0, -4.0, -1.0),
    prec_hyp_param = c(1.0, 0.0001, 1.0, 0.001, 1.0),
    omega_param = c(1.0, 50.0, 1.0, 10.0, 1.0),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4.0, 1.0)
  ) 
}
#> 
#> Attaching package: ‘dplyr’
#> The following objects are masked from ‘package:stats’:
#> 
#>     filter, lag
#> The following objects are masked from ‘package:base’:
#> 
#>     intersect, setdiff, setequal, union
#> Calling 4 simulations using the parallel method...
#> Following the progress of chain 1 (the program will wait for all chains
#> to finish before continuing):
#> Welcome to JAGS 5.0.2 on Fri Dec 25 04:10:50 2026
#> JAGS is free software and comes with ABSOLUTELY NO WARRANTY
#> Loading module: basemod: ok
#> Loading module: bugs: ok
#> Loading module: diag: ok
#> . . Reading data file data.txt
#> . Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 3020
#>    Unobserved stochastic nodes: 535
#>    Total graph size: 44517
#> . Reading parameter file inits1.txt
#> . Initializing model
#> . Adaptation skipped: model is not in adaptive mode.
#> . Updating 100
#> -------------------------------------------------| 100
#> ************************************************** 100%
#> . . . . . . Updating 2000
#> -------------------------------------------------| 2000
#> ************************************************** 100%
#> . . . . Updating 0
#> . Deleting model
#> . Exiting JAGS
#> All chains have finished
#> Note: the model did not require adaptation
#> Simulation complete.  Reading coda files...
#> Coda files loaded successfully
#> Finished running the simulation
#> Calling 4 simulations using the parallel method...
#> Following the progress of chain 1 (the program will wait for all chains
#> to finish before continuing):
#> Welcome to JAGS 5.0.2 on Fri Dec 25 04:12:23 2026
#> JAGS is free software and comes with ABSOLUTELY NO WARRANTY
#> Loading module: basemod: ok
#> Loading module: bugs: ok
#> Loading module: diag: ok
#> . . Reading data file data.txt
#> . Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 2555
#>    Unobserved stochastic nodes: 535
#>    Total graph size: 39309
#> . Reading parameter file inits1.txt
#> . Initializing model
#> . Adaptation skipped: model is not in adaptive mode.
#> . Updating 100
#> -------------------------------------------------| 100
#> ************************************************** 100%
#> . . . . . . Updating 2000
#> -------------------------------------------------| 2000
#> ************************************************** 100%
#> . . . . Updating 0
#> . Deleting model
#> . Exiting JAGS
#> All chains have finished
#> Note: the model did not require adaptation
#> Simulation complete.  Reading coda files...
#> Coda files loaded successfully
#> Finished running the simulation
```
