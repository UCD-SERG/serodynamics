#' Sample from posterior predictive distribution (Stan models)
#'
#' Generate posterior predictive samples for new observations using a fitted
#' Stan model. This function samples from the population-level parameter
#' distribution and includes measurement error to generate true posterior
#' predictive samples (not just mean curve draws). Predictions are made on
#' the original antibody concentration scale.
#'
#' @param stan_model_output Output from [run_mod_stan()], an object of class
#'   `sr_model` containing the fitted Stan model. **Important**: The model must
#'   have been fit with `with_post = TRUE` to include the posterior draws
#'   required for prediction. Note that storing posterior draws increases memory
#'   usage.
#' @param time_points Numeric vector of time points (in days) at which to
#'   generate predictions. Default is `c(5, 30, 90)`.
#' @param n_samples Number of posterior samples to draw. If `NULL` (default),
#'   uses all available posterior samples from the model.
#'
#' @returns A list of class `posterior_predictive_stan` containing:
#'   - `samples`: Array of posterior predictive samples with dimensions
#'     `[n_samples, n_timepoints, n_antigens]`. These include measurement
#'     error and represent plausible new observations.
#'   - `time_points`: The time points used for prediction
#'   - `summary`: Summary statistics (mean, median, 95% credible intervals)
#'     for each antigen at each time point
#'
#' @details
#' This function generates true posterior predictive samples by:
#'
#' 1. Extracting population-level parameter draws (mu_par, prec_logy)
#'    from the fitted model
#' 2. Computing the mean log-antibody concentration (mu_logy) directly
#'    using the Stan model formula for each time point
#' 3. Adding measurement error sampled from Normal(0, sigma_logy) where
#'    sigma_logy = 1/sqrt(prec_logy)
#' 4. Transforming back to the original antibody concentration scale
#'
#' The resulting samples represent plausible new observations, not just the
#' mean curve. For stratified models, draws from all strata are combined.
#'
#' @importFrom stats median quantile rnorm
#' @export
#'
#' @examples
#' \dontrun{
#' # Fit a Stan model with posterior samples
#' model_output <- run_mod_stan(
#'   data = my_data,
#'   file_mod = "model.stan",
#'   nchain = 4,
#'   with_post = TRUE
#' )
#'
#' # Generate posterior predictive samples
#' predictions <- sample_predictive_stan(
#'   model_output,
#'   time_points = c(5, 30, 90)
#' )
#'
#' # Access summary statistics
#' print(predictions$summary)
#' }
sample_predictive_stan <- function(
  stan_model_output,
  time_points = c(5, 30, 90),
  n_samples = NULL
) {
  check_predictive_input(stan_model_output)

  # The stored antigens are in the order that the Stan model used
  antigen_names <- attributes(stan_model_output)$antigens
  draws <- stan_model_output |>
    attr("stan.fit") |>
    combine_population_draws() |>
    choose_draws(n_samples)

  # One column of draws per antigen and time point, times varying fastest
  antigen_index <- seq_along(antigen_names)
  design <- tidyr::expand_grid(antigen = antigen_index, time = time_points)
  n_draws <- nrow(draws)
  draw_index <- seq_len(n_draws)
  time_labels <- paste0("t", time_points)
  prediction_names <- list(
    sample = draw_index,
    timepoint = time_labels,
    antigen = antigen_names
  )
  prediction_dims <- prediction_names |>
    lengths() |>
    unname()
  predictions <- design |>
    purrr::pmap(predict_antibody, draws = draws) |>
    unlist() |>
    array(dim = prediction_dims, dimnames = prediction_names)

  summary_list <- summarize_predictions(predictions, time_points)
  output_class <- c("posterior_predictive_stan", "list")
  list(
    samples = predictions,
    time_points = time_points,
    summary = summary_list
  ) |>
    structure(class = output_class)
}
