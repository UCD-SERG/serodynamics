#' @keywords internal
#' @section Parameter notation:
#'  The antibody response curve has five subject-level parameters. The names
#'  below are the ones the package uses; a few of them have a second name, so
#'  this is the mapping.
#'
#'  - `y0`: baseline antibody concentration.
#'  - `y1`: peak antibody concentration, equal to `y0` plus the increase above
#'    baseline.
#'  - `t1`: time to peak.
#'  - `alpha`: decay rate.
#'  - `r`: the exponent of the power-law decay. The JAGS model monitors this
#'    parameter under the name `shape`
#'    (`inst/extdata/model.jags`), so `shape` is what the `Parameter` column of
#'    an `sr_model` object holds and what [plot_rhat()], [plot_ess()],
#'    [plot_density()] and [plot_trace()] accept in their `param` argument.
#'    Everything a reader sees says `r`: the plots label it `r`,
#'    [postprocess_jags_output()] renames the column to `r` on export, and
#'    [serocalculator::as_sr_params()] expects `r`. The exponential decay model
#'    does not estimate it, and reports `shape = 1` so that the output keeps a
#'    common structure.
#'
#'  `rho` is not another name for `r`. It is a separate derived quantity,
#'  `rho = 1 / (r - 1)`, used inside the plasma-cell decay-rate density that
#'  `wdens()` evaluates.
"_PACKAGE"

## usethis namespace: start
#' @importFrom dplyr .data
#' @importFrom dplyr all_of
#' @importFrom dplyr filter
#' @importFrom dplyr mutate
#' @importFrom dplyr n
#' @importFrom dplyr reframe
#' @importFrom dplyr rename
#' @importFrom dplyr rowwise
#' @importFrom dplyr select
#' @importFrom dplyr ungroup
#' @importFrom ggmcmc ggs
#' @importFrom ggplot2 theme_bw
#' @importFrom ggplot2 vars
#' @importFrom rlang .data
#' @importFrom rlang .env
#' @importFrom runjags run.jags
#' @importFrom serocalculator get_biomarker_names
#' @importFrom serocalculator get_values
#' @importFrom serocalculator ids
#' @importFrom serocalculator ids_varname
#' @importFrom stats complete.cases
#' @importFrom stats quantile
#' @importFrom tidyr pivot_wider
#' @importFrom utils read.csv
## usethis namespace: end
NULL
