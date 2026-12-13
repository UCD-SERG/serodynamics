# Create Prior Predictive Plot

Creates prior predictive plots for a specified prior distribution before
fitting a power-law decay model to observed data. Prior preparation uses
`decay_type = "power"` and `max_antigens = 1`, so supply five values
each for `mu_hyp_param`, `prec_hyp_param`, and `omega_param`. The
function generates draws from the hierarchical prior distribution and
propagates these draws through the model to obtain distributions of the
predictive-level parameters. The resulting plots can be used to assess
whether the specified priors imply biologically or scientifically
plausible parameter values and model trajectories.

The population means on the transformed scale are drawn using
`mu_hyp_param` and `prec_hyp_param`. The between-individual precision is
drawn from the Wishart prior specified by `omega_param` and
`wishdf_param`. The latent parameter vector \\\mathrm{par}\\ is then
drawn from the corresponding multivariate normal distribution.

The hierarchy can be summarized as:

\$\$ (\mu\_{\mathrm{par}}, \mathrm{prec}\_{\mathrm{par}}) \rightarrow
\mathrm{par} \rightarrow (y_0, y_1, t_1, \alpha, r) \$\$

where the transformed parameters are

\$\$ y_0 = \exp(\mathrm{par}\_1) \$\$

\$\$ y_1 = y_0 + \exp(\mathrm{par}\_2) \$\$

\$\$ t_1 = \exp(\mathrm{par}\_3) \$\$

\$\$ \alpha = \exp(\mathrm{par}\_4) \$\$

\$\$ r = 1 + \exp(\mathrm{par}\_5). \$\$

The exponential transformations ensure that \\y_0\\, \\t_1\\, and
\\\alpha\\ are positive. Defining \\y_1\\ relative to \\y_0\\ ensures
that \\y_1 \> y_0\\, while the transformation of \\r\\ ensures that \\r
\> 1\\.

Depending on the requested output, `prior_predict()` displays either the
distributions of these prior predictive parameter draws as density plots
or the model trajectories implied by the draws. Density plots show the
range of transformed parameter values supported by the prior
specification. Trajectory plots show how uncertainty in the prior
distributions affect the model's predicted seroresponse.

## Usage

``` r
prior_predict(
  ...,
  n = 1000,
  type = c("curves", "density"),
  time = seq(0, 200, length.out = 200),
  log_y = FALSE,
  log_x = FALSE,
  noise = FALSE
)
```

## Arguments

- ...:

  Arguments passed on to
  [`prep_priors`](https:/ucd-serg.github.io/serodynamics/preview/pr324/reference/prep_priors.md)

  `mu_hyp_param`

  :   A numeric vector of prior means for the population-level location
      parameters, in order `log(y0)`, `log(y1 - y0)`, `log(t1)`,
      `log(alpha)`, and `log(r - 1)` when the model estimates a shape
      parameter.

  `prec_hyp_param`

  :   A numeric vector of diagonal entries of the prior precision matrix
      for the population-level location parameters, in the same order as
      `mu_hyp_param`.

  `omega_param`

  :   A numeric vector of diagonal entries of the inverse scale matrix
      for the Wishart prior on between-individual precision, in the same
      order as `mu_hyp_param`.

  `wishdf_param`

  :   A single integer specifying the degrees of freedom of the Wishart
      prior on between-individual precision. At a fixed scale matrix,
      greater degrees of freedom concentrate individual parameters more
      tightly around the population mean.

  `prec_logy_hyp_param`

  :   A numeric vector of length two giving the shape and rate of the
      gamma prior on observation precision on the log scale.

- n:

  Number of prior draws. Default is 1000.

- type:

  Character string specifying the output visualization. `"curves"` plots
  prior-predictive antibody trajectories and `"density"` plots marginal
  parameter densities.

- time:

  Numeric vector giving times at which prior-predictive antibody
  trajectories should be evaluated. Defaults to 200 equally spaced
  points between 0 and 200.

- log_y:

  Logical. If `TRUE`, prior predictive antibody curves are displayed on
  a log10 y-axis. Only applies when `type = "curves"`. Default is
  `FALSE`.

- log_x:

  Logical. If `TRUE`, parameter densities are displayed on a log10
  x-axis. Only applies when `type = "density"`. Default is `FALSE`.

- noise:

  Logical. If `TRUE`, simulate observations by adding independent Normal
  observation error on the log antibody scale. If `FALSE` (default),
  plot the latent antibody trajectories without observation error.

## Value

An object of class `"serodynamics_prior_predict"` containing the plot
and simulated prior draws. The object prints as a ggplot. Quantiles
(2.5%, median, and 97.5%) for each biological model parameter are stored
in the `"prior_summary"` attribute and can be retrieved with
[`summary()`](https://rdrr.io/r/base/summary.html).

## Examples

``` r

pp <- prior_predict(
  mu_hyp_param = c(0.5, 5, 2, -2, -3),
  prec_hyp_param = rep(1, 5),
  omega_param = c(1, 5, 1, 5, 1),
  wishdf_param = 20,
  prec_logy_hyp_param = c(4, 1),
  n = 500,
  type = "curves"
)

pp

summary(pp)
#>   parameter        q2.5     median       q97.5
#> 1        y0  0.21866026   1.472384    9.809439
#> 2        y1 15.76698869 159.501282 1286.977127
#> 3        t1  0.98423164   7.249229   59.390439
#> 4     alpha  0.01593225   0.127712    1.519039
#> 5     shape  1.00625308   1.046479    1.347534

prior_predict(
  mu_hyp_param = c(0.5, 5, 2, -2, -3),
  prec_hyp_param = rep(1, 5),
  omega_param = c(1, 5, 1, 5, 1),
  wishdf_param = 20,
  prec_logy_hyp_param = c(4, 1),
  n = 1000,
  type = "density"
)
```
