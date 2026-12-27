# Describe an `sr_model` object when it is printed

`tbl_sum.sr_model()` supplies the header that
[tibble::tbl_df](https://tibble.tidyverse.org/reference/tbl_df-class.html)'s
print method shows above the first rows of an `sr_model` object, so that
printing the output of
[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr348/reference/run_serodynamics.md)
reports how the samples were drawn instead of only how many rows the
tibble has.

The header reports the dimensions of the sample; the sampler settings
that
[`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr348/reference/run_serodynamics.md)
records on the object, namely its `nchain` argument, the retained draws
per chain (`nmc`), the iterations JAGS discarded before the first
retained draw (`nadapt` and `nburn` together), and the thinning interval
(`niter` divided by `nmc`); the parameters, antigen-isotypes, subjects,
and strata present; the decay function; and which of the optional
attributes
([`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr348/reference/run_serodynamics.md)'s
`with_post` and `with_pop_params`, among others) are attached.

Two of those counts leave out a value that is an artifact of the fit
rather than a feature of the study. The subjects line omits
`"newperson"`, the predictive distribution for a subject with no
observed data, and the strata line omits
[`prep_strat_list()`](https:/ucd-serg.github.io/serodynamics/preview/pr348/reference/prep_strat_list.md)'s
`"None"`.

It deliberately omits the `nParameters` attribute, which counts
monitored nodes. For a stratified model that attribute describes only
the last stratum fitted, so it cannot be reported as a property of the
whole object.

Lines whose information is not present are omitted rather than shown
empty, so a subset of an `sr_model` that no longer carries, say, a
`Stratification` column prints without a strata line.

## Usage

``` r
# S3 method for class 'sr_model'
tbl_sum(x, ...)
```

## Arguments

- x:

  An `sr_model` object returned by
  [`run_serodynamics()`](https:/ucd-serg.github.io/serodynamics/preview/pr348/reference/run_serodynamics.md).

- ...:

  Not used; present for consistency with
  [`tibble::tbl_sum()`](https://pillar.r-lib.org/reference/tbl_sum.html).

## Value

A named [character](https://rdrr.io/r/base/character.html) vector of
header lines. Each element is printed as `# <name>: <value>`.

## Examples

``` r
nepal_sees_jags_output
#> # An sr_model:      70,000 x 7
#> # Posterior draws:  2 chains, 500 retained draws per chain, 200 iterations
#> #   discarded (adaptation and burn-in), thinned by 2
#> # Parameters:       5 (alpha, shape, t1, y0, y1)
#> # Antigen-isotypes: 2 (HlyE_IgA, HlyE_IgG)
#> # Subjects:         5 (sees_npl_1, sees_npl_2, sees_npl_128, sees_npl_131,
#> #   sees_npl_133)
#> # Strata:           bldculres: 2 (typhi, paratyphi)
#> # Decay:            power
#> # Also attached:    population_params, original_data, priors
#>    Iteration Chain Parameter Iso_type Stratification Subject      value
#>        <int> <int> <chr>     <chr>    <chr>          <chr>        <dbl>
#>  1         1     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00757
#>  2         2     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00794
#>  3         3     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00794
#>  4         4     1 alpha     HlyE_IgA typhi          sees_npl_1 0.0103 
#>  5         5     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00925
#>  6         6     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00925
#>  7         7     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00950
#>  8         8     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00950
#>  9         9     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00852
#> 10        10     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00852
#> # ℹ 69,990 more rows
```
