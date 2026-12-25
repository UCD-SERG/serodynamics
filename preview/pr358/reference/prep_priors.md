# Prepare priors

Takes multiple [vector](https://rdrr.io/r/base/vector.html) inputs to
allow for modifiable priors. Priors must be specified as an option in
[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr358/reference/run_serodynamics.md).

The arguments correspond one to one with the hyperprior statements in
the model file:

- `mu_hyp_param` and `prec_hyp_param` are the mean and precision of
  `mu.par[iso, ] ~ dmnorm(mu.hyp[iso, ], prec.hyp[iso, , ])`, the
  population mean vector.

- `omega_param` and `wishdf_param` are the scale matrix and degrees of
  freedom of `prec.par[iso, , ] ~ dwish(omega[iso, , ], wishdf[iso])`,
  the precision with which individual parameter vectors vary around that
  mean.

- `prec_logy_hyp_param` is the shape and rate of
  `prec.logy[iso] ~ dgamma(prec.logy.hyp[iso, 1], prec.logy.hyp[iso, 2])`,
  the precision of the observations around each fitted curve.

## Usage

``` r
prep_priors(
  max_antigens,
  mu_hyp_param = NULL,
  prec_hyp_param = NULL,
  omega_param = NULL,
  wishdf_param = NULL,
  prec_logy_hyp_param = NULL,
  decay_type = "power"
)
```

## Arguments

- max_antigens:

  An [integer](https://rdrr.io/r/base/integer.html) specifying how many
  antigen-isotypes (biomarkers) will be modeled.

- mu_hyp_param:

  A [numeric](https://rdrr.io/r/base/numeric.html)
  [vector](https://rdrr.io/r/base/vector.html) of 5 values: the prior
  mean of the population mean vector, for each biomarker. The model
  samples the curve parameters on the log scale, so these are prior
  means for, in order:

  - `log(y0)`, the baseline antibody concentration

  - `log(y1 - y0)`, the rise from baseline to the peak (not the peak
    itself)

  - `log(t1)`, the time to peak

  - `log(alpha)`, the decay rate

  - `log(shape - 1)`, where `shape` is the decay exponent `r` When
    `decay_type = "exponential"` the fifth value is omitted, because
    `shape` is fixed at 1, and only 4 values are given.

- prec_hyp_param:

  A [numeric](https://rdrr.io/r/base/numeric.html)
  [vector](https://rdrr.io/r/base/vector.html) of 5 values: the diagonal
  of the precision matrix (inverse variance) of that prior, so a value
  of `p` is a prior standard deviation of `1 / sqrt(p)` log units around
  the corresponding entry of `mu_hyp_param`. Off-diagonal entries are
  zero, so the five coordinates are a priori independent. Will be 5
  values long corresponding to the 5 estimated parameters (4 values when
  `decay_type = "exponential"`).

- omega_param:

  A [numeric](https://rdrr.io/r/base/numeric.html)
  [vector](https://rdrr.io/r/base/vector.html) of 5 values: the diagonal
  of the scale matrix of the Wishart prior on the **between-individual**
  precision matrix, which is the matrix the individual parameter vectors
  are drawn around the population mean with. A Wishart with scale matrix
  `R` and `k` degrees of freedom has mean `k * solve(R)`, so these
  values and `wishdf_param` together say how much individuals are
  expected to differ: the prior mean precision of a coordinate is
  `wishdf_param / omega_param`. Will be 5 values long corresponding to
  the 5 estimated parameters (4 values when
  `decay_type = "exponential"`).

- wishdf_param:

  An [integer](https://rdrr.io/r/base/integer.html)
  [vector](https://rdrr.io/r/base/vector.html) of 1 value specifying the
  degrees of freedom of that Wishart prior. Must be 1 value long, and
  cannot be less than the number of estimated parameters.

  - The value of `wishdf_param` controls how informative the Wishart
    prior is. Higher values lead to tighter priors on individual
    variation. Lower values (e.g., 5-10) make the prior more weakly
    informative, which can help improve convergence if the model is
    over-regularized.

- prec_logy_hyp_param:

  A [numeric](https://rdrr.io/r/base/numeric.html)
  [vector](https://rdrr.io/r/base/vector.html) of 2 values: the shape
  and the rate of the gamma prior on the precision of the observations
  around each fitted curve, on the log scale. Its mean is
  `shape / rate`, so `c(4, 1)` is a prior mean precision of 4, which is
  a measurement standard deviation of about 0.5 log units. Must be 2
  values long.

- decay_type:

  A [character](https://rdrr.io/r/base/character.html) string specifying
  the decay function used in the model. Options are `"power"` and
  `"exponential"`. Default is `"power"`. The `"power"` option uses
  `y(t) = (y1^(1-shape) - (1-shape)*alpha*(t-t1))^(1/(1-shape))`. The
  `"exponential"` option uses `y(t) = y1 * exp(-alpha*(t-t1))`. The
  exponential model does not estimate `shape`; its processed output
  includes `shape = 1` as a fixed value to preserve the common output
  structure. Note: `prep_priors()` validates 5-element prior vector for
  power decay and 4-element prior vectors for exponential decay (the
  fifth (`shape`) prior is excluded in exponential decay).

## Value

A "curve_params_priors" object (a subclass of
[list](https://rdrr.io/r/base/list.html) with the inputs to
`prep_priors()` attached as
[attributes](https://rdrr.io/r/base/attributes.html) entry named
`"used_priors"`), containing the following elements:

- "n_params": Corresponds to the 5 parameters being estimated. When
  `decay_type = "exponential"`, 4 parameters are being estimated.

- "mu.hyp": A [matrix](https://rdrr.io/r/base/matrix.html) with
  dimensions `max_antigens` x `n_params`, holding `mu_hyp_param` once
  per biomarker: the prior mean of the population mean vector, on the
  log scale described under `mu_hyp_param`.

- "prec.hyp": A three-dimensional
  [numeric](https://rdrr.io/r/base/numeric.html)
  [array](https://rdrr.io/r/base/array.html) with dimensions
  `max_antigens` x `n_params` x `n_params`, holding
  `diag(prec_hyp_param)` once per biomarker: the prior precision of that
  population mean vector.

- "omega" : A three-dimensional
  [numeric](https://rdrr.io/r/base/numeric.html)
  [array](https://rdrr.io/r/base/array.html) with dimensions
  `max_antigens` x `n_params` x `n_params`, holding `diag(omega_param)`
  once per biomarker: the scale matrix of the Wishart prior on the
  between-individual precision matrix.

- "wishdf": A [vector](https://rdrr.io/r/base/vector.html) of
  `max_antigens` values, each `wishdf_param`, specifying the degrees of
  freedom of that Wishart prior.

- "prec.logy.hyp": A [matrix](https://rdrr.io/r/base/matrix.html) with
  dimensions `max_antigens` x 2, holding the shape and rate of the gamma
  prior on the measurement precision, once per biomarker.

- `used_priors` = inputs to `prep_priors()` attached as attributes.

## Examples

``` r

prep_priors(max_antigens = 2,
            mu_hyp_param = c(1.0, 7.0, 1.0, -4.0, -1.0),
            prec_hyp_param = c(1.0, 0.0001, 1.0, 0.001, 1.0),
            omega_param = c(1.0, 50.0, 1.0, 10.0, 1.0),
            wishdf_param = 20,
            prec_logy_hyp_param = c(4.0, 1.0))
#> $n_params
#> [1] 5
#> 
#> $mu.hyp
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    1    7    1   -4   -1
#> [2,]    1    7    1   -4   -1
#> 
#> $prec.hyp
#> , , 1
#> 
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    1    0    0    0    0
#> [2,]    1    0    0    0    0
#> 
#> , , 2
#> 
#>      [,1]  [,2] [,3] [,4] [,5]
#> [1,]    0 1e-04    0    0    0
#> [2,]    0 1e-04    0    0    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    0    0    1    0    0
#> [2,]    0    0    1    0    0
#> 
#> , , 4
#> 
#>      [,1] [,2] [,3]  [,4] [,5]
#> [1,]    0    0    0 0.001    0
#> [2,]    0    0    0 0.001    0
#> 
#> , , 5
#> 
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    0    0    0    0    1
#> [2,]    0    0    0    0    1
#> 
#> 
#> $omega
#> , , 1
#> 
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    1    0    0    0    0
#> [2,]    1    0    0    0    0
#> 
#> , , 2
#> 
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    0   50    0    0    0
#> [2,]    0   50    0    0    0
#> 
#> , , 3
#> 
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    0    0    1    0    0
#> [2,]    0    0    1    0    0
#> 
#> , , 4
#> 
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    0    0    0   10    0
#> [2,]    0    0    0   10    0
#> 
#> , , 5
#> 
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    0    0    0    0    1
#> [2,]    0    0    0    0    1
#> 
#> 
#> $wishdf
#> [1] 20 20
#> 
#> $prec.logy.hyp
#>      [,1] [,2]
#> [1,]    4    1
#> [2,]    4    1
#> 
#> attr(,"class")
#> [1] "curve_params_priors" "list"               
#> attr(,"used_priors")
#> attr(,"used_priors")$mu_hyp_param
#> [1]  1  7  1 -4 -1
#> 
#> attr(,"used_priors")$prec_hyp_param
#> [1] 1e+00 1e-04 1e+00 1e-03 1e+00
#> 
#> attr(,"used_priors")$omega_param
#> [1]  1 50  1 10  1
#> 
#> attr(,"used_priors")$wishdf_param
#> [1] 20
#> 
#> attr(,"used_priors")$prec_logy_hyp_param
#> [1] 4 1
#> 
```
