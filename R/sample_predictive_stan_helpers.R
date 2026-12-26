#' Check the input of sample_predictive_stan()
#'
#' @param stan_model_output Output from [run_mod_stan()]
#'
#' @returns NULL (throws error if the output can't be used for predictions)
#' @keywords internal
#' @noRd
check_predictive_input <- function(stan_model_output) {
  not_sr_model <- !inherits(stan_model_output, "sr_model")
  if (not_sr_model) {
    msg <- c(
      "{.arg stan_model_output} must be output from {.fn run_mod_stan}.",
      "x" = "Received object of class {.cls {class(stan_model_output)}}."
    )
    cli::cli_abort(msg)
  }

  model_atts <- attributes(stan_model_output)
  no_posterior <- is.null(model_atts$stan.fit)
  if (no_posterior) {
    msg <- c(
      "Posterior samples not found in model output.",
      "i" = "Run {.fn run_mod_stan} with {.code with_post = TRUE}."
    )
    cli::cli_abort(msg)
  }

  no_antigens <- is.null(model_atts$antigens)
  if (no_antigens) {
    msg <- c(
      "Antigens attribute not found in model output.",
      "i" = "This may indicate an issue with the model fitting process."
    )
    cli::cli_abort(msg)
  }
  invisible(NULL)
}

#' Collect the population-level draws of all strata
#'
#' @param stan_fits A [list] of CmdStanR fits, one per stratum
#'
#' @returns A [tibble::tibble()] with one row per draw and one column per
#'   element of `mu_par` (population means of the curve parameters)
#'   and `prec_logy` (measurement error precision)
#' @keywords internal
#' @noRd
combine_population_draws <- function(stan_fits) {
  population_params <- c("mu_par", "prec_logy")
  stan_fits |>
    lapply(function(stan_fit) {
      stan_fit$draws(variables = population_params, format = "draws_matrix") |>
        unclass() |>
        tibble::as_tibble()
    }) |>
    dplyr::bind_rows()
}

#' Choose which draws to predict from
#'
#' @param draws Output of `combine_population_draws()`
#' @param n_samples Number of draws to keep, or `NULL` for all of them
#'
#' @returns `draws`, or a random sample of its rows
#' @keywords internal
#' @noRd
choose_draws <- function(draws, n_samples) {
  use_all <- is.null(n_samples)
  if (use_all) {
    return(draws)
  }

  n_available <- nrow(draws)
  too_many <- n_samples > n_available
  if (too_many) {
    msg <- c(
      "Requested {n_samples} samples but only {n_available} available.",
      "i" = "Using all {n_available} samples."
    )
    cli::cli_warn(msg)
  }

  use_some <- n_samples < n_available
  if (use_some) {
    chosen <- sample.int(n_available, n_samples)
    draws <- draws |> dplyr::slice(chosen)
  }
  draws
}

#' Transform one antigen's population draws to the natural scale
#'
#' `mu_par[k, ]` holds
#' `log(y0)`, `log(y1 - y0)`, `log(t1)`, `log(alpha)` and `log(shape - 1)`.
#'
#' @param draws Output of `combine_population_draws()`
#' @param antigen Index of the antigen in the Stan model
#'
#' @returns A [tibble::tibble()] with one row per draw
#' @keywords internal
#' @noRd
get_population_curves <- function(draws, antigen) {
  exp_param <- function(param) {
    column <- paste0("mu_par[", antigen, ",", param, "]")
    exp(draws[[column]])
  }
  prec_column <- paste0("prec_logy[", antigen, "]")
  y0 <- exp_param(1)
  t1 <- exp_param(3)
  alpha <- exp_param(4)
  tibble::tibble(
    y0 = y0,
    y1 = y0 + exp_param(2),
    t1 = t1,
    alpha = alpha,
    shape = exp_param(5) + 1,
    sigma_logy = 1 / sqrt(draws[[prec_column]])
  )
}

#' Compute the mean log antibody level of population curves
#'
#' Matches `log_two_phase()` in the Stan model.
#'
#' @param time One time point, in days
#' @param curves Output of `get_population_curves()`
#'
#' @returns A [numeric] [vector] with one value per row of `curves`
#' @keywords internal
#' @noRd
compute_mean_logy <- function(time, curves) {
  tiny <- .Machine$double.eps # keeps the arguments of log() positive
  curves |>
    dplyr::mutate(
      growth_rate = log(pmax(.data$y1 / .data$y0, tiny)) / .data$t1,
      active = log(.data$y0) + .data$growth_rate * time,
      # Recovery period: power-law decay on the log scale
      decay_power = 1 - .data$shape,
      decayed = .data$y1^.data$decay_power -
        .data$decay_power * .data$alpha * (time - .data$t1),
      recovery = log(pmax(.data$decayed, tiny)) / .data$decay_power,
      mean_logy = dplyr::if_else(
        time <= .data$t1,
        .data$active,
        .data$recovery
      )
    ) |>
    dplyr::pull("mean_logy")
}

#' Draw new observations for one antigen at one time point
#'
#' @param antigen Index of the antigen in the Stan model
#' @param time One time point, in days
#' @param draws Output of `combine_population_draws()`
#'
#' @returns A [numeric] [vector] of antibody levels, one per draw,
#'   including measurement error
#' @keywords internal
#' @noRd
predict_antibody <- function(antigen, time, draws) {
  curves <- get_population_curves(draws, antigen)
  mean_logy <- compute_mean_logy(time, curves)
  n_draws <- length(mean_logy)
  stats::rnorm(n = n_draws, mean = mean_logy, sd = curves$sigma_logy) |>
    exp()
}

#' Summarize posterior predictive draws
#'
#' @param predictions An [array] with dimensions named
#'   `sample`, `timepoint` and `antigen`
#' @param time_points The time points of the second dimension
#'
#' @returns A named [list] with one [tibble::tibble()] per antigen
#' @keywords internal
#' @noRd
summarize_predictions <- function(predictions, time_points) {
  margins <- c("timepoint", "antigen")
  # One row per time point and one column per antigen
  summarize_with <- function(f, ...) {
    predictions |>
      apply(margins, f, ...) |>
      tibble::as_tibble()
  }
  means <- summarize_with(mean)
  medians <- summarize_with(median)
  lower <- summarize_with(quantile, probs = 0.025, names = FALSE)
  upper <- summarize_with(quantile, probs = 0.975, names = FALSE)

  antigen_names <- names(means)
  antigen_names |>
    purrr::set_names() |>
    lapply(function(antigen) {
      tibble::tibble(
        time_point = time_points,
        mean = means[[antigen]],
        median = medians[[antigen]],
        lower_95 = lower[[antigen]],
        upper_95 = upper[[antigen]]
      )
    })
}
