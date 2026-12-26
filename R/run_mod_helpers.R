#' Setup stratification list
#'
#' @param data Input data frame
#' @param strat Stratification variable name (or NA)
#'
#' @returns A vector of stratification levels
#'   (type preserved from input column, except that a factor becomes character)
#' @keywords internal
#' @noRd
setup_stratification <- function(data, strat) {
  not_stratified <- is.na(strat)
  if (not_stratified) {
    return("None")
  }

  no_such_column <- !strat %in% names(data)
  if (no_such_column) {
    msg <- c(
      "Stratification variable {.var {strat}} not found in data.",
      "i" = "Available columns: {.val {names(data)}}"
    )
    cli::cli_abort(msg)
  }

  strat_values <- data[[strat]]
  has_missing <- anyNA(strat_values)
  if (has_missing) {
    msg <- c(
      "Stratification variable {.var {strat}} contains NA values.",
      "i" = "Please remove or impute NA values before stratifying.",
      "i" = "Rows with NA in stratification column: {sum(is.na(strat_values))}"
    )
    cli::cli_abort(msg)
  }

  is_labelled <- is.factor(strat_values)
  if (is_labelled) {
    strat_values <- as.character(strat_values)
  }
  unique(strat_values)
}

#' Filter data by stratification level
#'
#' @param data Input data frame
#' @param strat Stratification variable name (or NA)
#' @param strat_level Current stratification level
#'
#' @returns Filtered data frame
#' @keywords internal
#' @noRd
filter_by_stratification <- function(data, strat, strat_level) {
  not_stratified <- is.na(strat)
  if (not_stratified) {
    return(data)
  }
  # setup_stratification() already ruled out NA levels
  data |>
    dplyr::filter(.data[[strat]] == strat_level)
}

#' Process MCMC output to add antigen-iso and subject information
#'
#' @param mcmc_unpack Unpacked MCMC output from ggmcmc::ggs()
#' @param longdata Prepared data with attributes
#' @param strat_level Current stratification level
#'
#' @returns Processed data frame with antigen-iso and subject info
#' @keywords internal
#' @noRd
process_mcmc_output <- function(mcmc_unpack, longdata, strat_level) {
  # Subnum is the 1-based index of the antigen, and Subject of the subject
  antigens <- attributes(longdata)$antigens
  antigen_index <- seq_along(antigens)
  iso_dat <- tibble::tibble(Iso_type = antigens, Subnum = antigen_index)

  subject_ids <- attributes(longdata)$ids
  subject_index <- subject_ids |>
    seq_along() |>
    as.character()
  ids <- tibble::tibble(Subject_ID = subject_ids, Subject = subject_index)

  mcmc_unpack |>
    # Parse parameter names to extract subject and parameter info
    dplyr::mutate(
      Subnum = sub(".*,", "", .data$Parameter),
      Parameter_sub = sub("\\[.*", "", .data$Parameter),
      Subject = sub("\\,.*", "", .data$Parameter)
    ) |>
    dplyr::mutate(
      Subnum = as.numeric(sub("\\].*", "", .data$Subnum)),
      Subject = sub(".*\\[", "", .data$Subject)
    ) |>
    dplyr::left_join(
      iso_dat,
      by = "Subnum",
      relationship = "many-to-one"
    ) |>
    dplyr::left_join(
      ids,
      by = "Subject",
      relationship = "many-to-one"
    ) |>
    dplyr::select(-c("Subnum", "Subject", "Parameter")) |>
    dplyr::rename("Subject" = "Subject_ID", "Parameter" = "Parameter_sub") |>
    dplyr::mutate(Stratification = strat_level)
}

#' Format final model output
#'
#' @param model_out Raw model output data frame
#' @param mod_atts Model attributes from ggmcmc
#' @param priorspec Prior specifications
#' @param fit_res Fitted values and residuals
#'
#' @returns Formatted sr_model object
#' @keywords internal
#' @noRd
format_model_output <- function(model_out, mod_atts, priorspec, fit_res) {
  out_columns <- c(
    "Iteration", "Chain", "Parameter", "Iso_type",
    "Stratification", "Subject", "value"
  )
  model_out |>
    dplyr::select(dplyr::all_of(out_columns)) |>
    # Factor ids and antigens become character, as in run_serodynamics()
    dplyr::mutate(dplyr::across(dplyr::where(is.factor), as.character)) |>
    rebuild_sr_model_attributes(mod_atts) |>
    structure(
      priors = attributes(priorspec)$used_priors,
      fitted_residuals = fit_res
    )
}
