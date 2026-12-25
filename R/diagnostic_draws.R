# Shared internals for the MCMC diagnostic plots (`plot_trace()`,
# `plot_density()`, `plot_rhat()` and `plot_ess()`), which all summarize one
# set of posterior draws per antigen-isotype, stratum and parameter.

diagnostic_param_sources <- function() {
  c("predictive", "population")
}

# Validates the `param_source` argument of a diagnostic plot function, blaming
# the caller rather than this helper for a bad value.
match_param_source <- function(param_source,
                               call = rlang::caller_env()) {
  rlang::arg_match(
    param_source,
    diagnostic_param_sources(),
    error_call = call
  )
}

# Returns the draws a diagnostic plot summarizes, as a `ggmcmc`-ready tibble
# with `Iteration`, `Chain`, `Parameter`, `Iso_type`, `Stratification` and
# `value` columns.
prep_diagnostic_draws <- function(model,
                                  param_source,
                                  call = rlang::caller_env()) {
  predictive <- param_source == "predictive"
  if (predictive) {
    return(dplyr::filter(model, .data$Subject == "newperson"))
  }

  pop_params <- attr(model, "population_params")
  missing_pop_params <- is.null(pop_params)
  if (missing_pop_params) {
    cli::cli_abort(
      c(
        paste0(
          "The {.arg data} object does not have",
          " a {.field population_params} attribute."
        ),
        "i" = paste0(
          "Re-fit the model with ",
          "{.code run_serodynamics(..., with_pop_params = TRUE)}."
        )
      ),
      call = call
    )
  }

  draw_columns <- c(
    "Iteration", "Chain", "Parameter", "Iso_type", "Stratification", "value"
  )
  draws <- pop_params |>
    dplyr::filter(.data$Population_Parameter == "mu.par") |>
    dplyr::select(dplyr::all_of(draw_columns))

  # `population_params` is a plain tibble, so it carries none of the chain
  # bookkeeping that `ggmcmc` reads off its input; the subject-level draws
  # carry it already, as attributes of the model object itself.
  ggmcmc_names <- c(
    "nChains", "nParameters", "nIterations", "nBurnin", "nThin"
  )
  ggmcmc_attributes <- attributes(model)[ggmcmc_names]
  attributes(draws) <- c(attributes(draws), ggmcmc_attributes)
  draws
}

# Translates the parameter names a user passes as `param` into the labels the
# chosen `param_source` stores them under. The population-level draws are
# labeled on the scale the model samples them on, so `"y1"` there is
# `"log(y1 - y0)"`. A label that is already in that form is passed through.
diagnostic_param_labels <- function(param, param_source) {
  predictive <- param_source == "predictive"
  if (predictive) {
    return(param)
  }

  population_labels <- c(
    y0 = "log(y0)",
    y1 = "log(y1 - y0)",
    t1 = "log(t1)",
    alpha = "log(alpha)",
    shape = "log(shape - 1)"
  )
  translated <- unname(population_labels[param])
  dplyr::coalesce(translated, param)
}

# Puts a column of draws on the log scale, where the source did not sample it
# there already. Named so that the diagnostic plots can call it inside a
# `dplyr::mutate()` without restating the condition each time.
log_if_predictive <- function(value, predictive) {
  if (predictive) {
    return(log(value))
  }
  value
}

# The order `plot_rhat()` and `plot_ess()` list parameters in, restricted to
# the ones actually drawn so that neither source leaves a blank row.
diagnostic_param_limits <- function(param) {
  ordered_params <- c(
    "alpha", "shape", "t1", "y1", "y0",
    "log(alpha)", "log(shape - 1)", "log(t1)", "log(y1 - y0)", "log(y0)"
  )
  intersect(ordered_params, param)
}
