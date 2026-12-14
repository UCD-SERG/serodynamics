#' @title Draw kinetic parameters for a new individual
#'
#' @description
#' Draws individual-level kinetic parameters
#' for a hypothetical new individual,
#' one draw per posterior sample.
#'
#' The hierarchical model places each individual's parameter vector
#' at `MVN(mu.par, solve(prec.par))`,
#' so a new individual with no observed data
#' is a draw from that distribution.
#' Sampling after the fit is equivalent
#' to adding an all-missing subject to the model,
#' and avoids carrying a synthetic subject
#' through the sampler and the model output.
#'
#' Parameters are returned on the scale used by the model,
#' which is the scale named in the `Parameter` labels,
#' for example `log(y1 - y0)`.
#' Converting back to the natural scale is left to the caller,
#' because `y1` and `shape` are defined relative to other parameters.
#'
#' @param population_params A [data.frame] of population parameters,
#'   as attached to the output of [run_serodynamics()]
#'   when `with_pop_params = TRUE`.
#' @param n_draws Optional number of posterior draws to use
#'   from each stratification group,
#'   chosen at random with [dplyr::slice_sample()].
#'   Every isotype keeps the same draws,
#'   so a new individual's isotypes can be joined by draw.
#'   A group with fewer than `n_draws` draws keeps all of them.
#'   Call [set.seed()] first for a reproducible subset.
#'   The default uses every draw.
#' @param call The calling environment, for error reporting.
#'
#' @returns A [tibble][tibble::tibble] with one row per parameter
#'   per retained draw,
#'   and columns `Iteration`, `Chain`, `Iso_type`, `Stratification`,
#'   `Parameter` and `value`.
#'
#' @keywords internal
#' @noRd
draw_new_individual_params <- function(population_params,
                                       n_draws = NULL,
                                       call = rlang::caller_env()) {
  draw_vars <- c("Iteration", "Chain", "Iso_type", "Stratification")
  required_vars <- c(
    draw_vars, "Population_Parameter", "Parameter", "value"
  )

  present_vars <- names(population_params)
  missing_vars <- setdiff(required_vars, present_vars)
  has_missing_vars <- length(missing_vars) > 0L
  if (has_missing_vars) {
    missing_msg <- c(
      "{.arg population_params} is missing required column{?s}
       {.field {missing_vars}}.",
      "i" = "Was the model fit with {.code with_pop_params = TRUE}?"
    )
    cli::cli_abort(
      missing_msg,
      class = "draw_new_individual_params_missing_columns_error",
      call = call
    )
  }

  sample_draws <- !is.null(n_draws)
  if (sample_draws) {
    n_draws_ok <- rlang::is_scalar_integerish(n_draws, finite = TRUE) &&
      n_draws >= 1
    n_draws_bad <- !n_draws_ok
    if (n_draws_bad) {
      cli::cli_abort(
        "{.arg n_draws} must be a single positive integer.",
        class = "draw_new_individual_params_invalid_n_draws_error",
        call = call
      )
    }

    # Sampling within each stratification, not each isotype,
    # keeps the same draws for every isotype.
    key_vars <- c("Iteration", "Chain", "Stratification")
    retained_draws <-
      population_params |>
      dplyr::select(dplyr::all_of(key_vars)) |>
      dplyr::distinct() |>
      dplyr::slice_sample(n = n_draws, by = "Stratification")

    population_params <-
      population_params |>
      dplyr::semi_join(retained_draws, by = key_vars)
  }

  # `group_modify()` passes each draw's rows, without the grouping columns,
  # to the lambda, and adds the grouping columns back to its output.
  new_individual_params <-
    population_params |>
    dplyr::group_by(dplyr::across(dplyr::all_of(draw_vars))) |>
    dplyr::group_modify(
      \(draw, keys) draw_one_new_individual(draw, call = call)
    ) |>
    dplyr::ungroup()

  return(new_individual_params)
}
