# serodynamics: Modeling Longitudinal Antibody Responses to Infection

Implements Bayesian hierarchical models for estimating antibody kinetic
parameters from longitudinal serological data. Fits two-phase
within-host models capturing antibody rise, peak, and decay following
pathogen infection, using 'JAGS' for posterior inference. Designed as
the upstream companion to the 'serocalculator' package for end-to-end
seroepidemiological analysis. Methods are described in Teunis and
colleagues (2016)
[doi:10.1016/j.epidem.2016.04.001](https://doi.org/10.1016/j.epidem.2016.04.001)
and Teunis and van Eijkeren (2020)
[doi:10.1002/sim.8578](https://doi.org/10.1002/sim.8578) .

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
  [`plot_ess()`](https:/ucd-serg.github.io/serodynamics/preview/pr349/reference/plot_ess.md),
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

## See also

Useful links:

- <https://github.com/UCD-SERG/serodynamics>

- <https://ucd-serg.github.io/serodynamics/>

- Report bugs at <https://github.com/UCD-SERG/serodynamics/issues>

## Author

**Maintainer**: Samuel Schildhauer <sschildhauer@ucdavis.edu>
([ORCID](https://orcid.org/0000-0001-7139-1086))

Authors:

- Samuel Schildhauer <sschildhauer@ucdavis.edu>
  ([ORCID](https://orcid.org/0000-0001-7139-1086))

- Peter Teunis <p.teunis@emory.edu>
  ([ORCID](https://orcid.org/0000-0003-1904-6044)) (Author of the method
  and original code.) \[copyright holder\]

- Kwan Ho Lee <ksjlee@ucdavis.edu>
  ([ORCID](https://orcid.org/0009-0004-9723-2007))

- Yuxuan Wang <yxewang@ucdavis.edu>
  ([ORCID](https://orcid.org/0009-0004-2041-8831))

- Kristen Aiemjoy <kaiemjoy@ucdavis.edu>
  ([ORCID](https://orcid.org/0000-0003-1886-2699))

- Douglas Ezra Morrison <demorrison@ucdavis.edu>
  ([ORCID](https://orcid.org/0000-0002-7195-830X))
