#' @title Extract posterior samples of the curve parameters
#' @description
#'  `params()` is to a seroresponse model what [stats::coef()] is to a
#'  regression: it returns the fitted curve parameters, one row per posterior
#'  draw, on the scale the antibody response curve uses rather than the log
#'  scale the JAGS model samples on.
#'
#'  These are the samples [plot_serocurve()] draws its curves from, so the same
#'  numbers behind a plot can be summarized, exported, or plotted another way
#'  without reaching into the object's attributes.
#' @param object An `sr_model` object returned by [run_serodynamics()].
#' @param ... Passed on to methods.
#' @returns A [tibble::tbl_df] with one row per posterior draw, per
#'  antigen-isotype, per stratum, and the columns:
#'
#'  - `Chain`, `Iteration`: which draw the row comes from.
#'  - `Iso_type`, `Stratification`: [factor]s naming the antigen-isotype and
#'    the stratum.
#'  - `y0`, `y1`, `t1`, `alpha`, `shape`: the curve parameters. `shape` is the
#'    exponent of the power-law decay, documented as `r`; for
#'    `decay_type = "exponential"` it is the fixed value 1.
#' @examples
#' nepal_sees_jags_output |>
#'   params(param_source = "population") |>
#'   head()
#' @export
params <- function(object, ...) {
  UseMethod("params")
}

#' @rdname params
#' @param antigen_iso A [character] vector of antigen-isotype combinations to
#'  return. Defaults to all of those present in the subject-level draws.
#' @param strat A [character] vector of stratification levels to return.
#'  Defaults to all of those present in the subject-level draws.
#' @param param_source [character]; which posterior samples to return:
#'
#'  - `"predictive"` (default): the predictive distribution for a new
#'    individual drawn from the population-level prior, which is the
#'    `"newperson"` subject in the draws.
#'  - `"population"`: the population-level `mu.par` samples, which requires
#'    the model to have been fitted with
#'    `run_serodynamics(..., with_pop_params = TRUE)`.
#' @export
params.sr_model <- function(object,
                            antigen_iso = unique(object$Iso_type),
                            strat = unique(object$Stratification),
                            param_source = "predictive",
                            ...) {
  rlang::check_dots_empty()
  sources <- c("population", "predictive")
  param_source <- match.arg(param_source, sources)

  population <- param_source == "population"
  samples <- if (population) {
    decay_type <- get_model_decay_type(object)
    get_serocurve_pop_params(object, antigen_iso, strat, decay_type)
  } else {
    get_serocurve_pred_params(object, antigen_iso, strat)
  }

  # The two sources arrive with their columns in different orders, because one
  # pivots recoded log-scale labels and the other pivots the `Parameter` column
  # as it stands. `params()` returns one order whichever source it read.
  #
  # Both are `all_of()`: the documented result always carries all five curve
  # parameters, and both sources always build `shape` (the population path as
  # the fixed 1 for exponential decay), so a missing one is a bug in the
  # reshaping rather than a column this function should quietly drop.
  identifiers <- c("Chain", "Iteration", "Iso_type", "Stratification")
  curve_params <- c("y0", "y1", "t1", "alpha", "shape")
  samples |>
    dplyr::select(
      dplyr::all_of(identifiers),
      dplyr::all_of(curve_params)
    )
}
