#' Check that the input data has no missing values or time points
#'
#' Stan cannot handle `NA`.
#'
#' @param dataframe Case data
#'
#' @returns NULL (throws error if a value or time point is missing)
#' @keywords internal
#' @noRd
check_no_missing_input <- function(dataframe) {
  value_var <- serocalculator::get_values_var(dataframe)
  timeindays_var <- get_timeindays_var(dataframe)
  has_missing <- anyNA(dataframe[[value_var]]) ||
    anyNA(dataframe[[timeindays_var]])
  if (has_missing) {
    msg <- c(
      "Stan data cannot contain NA values.",
      "i" = "The input data contains missing antibody measurements \\
             or time points.",
      "i" = "Stan requires complete data for all observations.",
      "i" = "Consider removing subjects/visits with missing data \\
             or imputing values."
    )
    cli::cli_abort(msg)
  }
  invisible(NULL)
}

#' Check that at least one subject has an observation
#'
#' @param nsmpl Number of observations per subject
#'
#' @returns NULL (throws error if there are no observations)
#' @keywords internal
#' @noRd
check_any_observations <- function(nsmpl) {
  no_observations <- !any(nsmpl > 0)
  if (no_observations) {
    msg <- c(
      "No observations found in input data.",
      "i" = "Stan models require at least one subject with observations.",
      "i" = "Check that your input data is not empty."
    )
    cli::cli_abort(msg)
  }
  invisible(NULL)
}

#' Copy observation times into a rectangular array
#'
#' Stan doesn't handle ragged arrays like JAGS.
#' Positions after a subject's last observation hold 0,
#' which the model never reads.
#'
#' @param jags_data Output of [prep_data()]
#' @param max_nsmpl Largest number of observations for one subject
#'
#' @returns A [matrix] with one row per subject
#' @keywords internal
#' @noRd
pad_stan_times <- function(jags_data, max_nsmpl) {
  padded <- matrix(0, nrow = jags_data$nsubj, ncol = max_nsmpl)
  for (subj in seq_len(jags_data$nsubj)) {
    obs <- seq_len(jags_data$nsmpl[subj])
    times <- jags_data$smpl.t[subj, obs]
    has_missing <- anyNA(times)
    if (has_missing) {
      msg <- c(
        "Stan data cannot contain NA values in time points.",
        "i" = "Subject {subj} has NA values in observation times.",
        "i" = "Stan requires complete data for all observations."
      )
      cli::cli_abort(msg)
    }
    padded[subj, obs] <- times
  }
  padded
}

#' Copy log antibody levels into a rectangular array
#'
#' @inheritParams pad_stan_times
#'
#' @returns An [array] with dimensions subject, observation and antigen,
#'   padded with 0 as in `pad_stan_times()`
#' @keywords internal
#' @noRd
pad_stan_logy <- function(jags_data, max_nsmpl) {
  dims <- c(jags_data$nsubj, max_nsmpl, jags_data$n_antigen_isos)
  padded <- array(0, dim = dims)
  for (subj in seq_len(jags_data$nsubj)) {
    obs <- seq_len(jags_data$nsmpl[subj])
    for (k in seq_len(jags_data$n_antigen_isos)) {
      logy <- jags_data$logy[subj, obs, k]
      has_missing <- anyNA(logy)
      if (has_missing) {
        msg <- c(
          "Stan data cannot contain NA values in antibody measurements.",
          "i" = "Subject {subj}, antigen {k} has NA values in log(antibody).",
          "i" = "This can occur when a subject/visit exists but a particular \\
                 antigen-isotype measurement is missing.",
          "i" = "Stan requires complete data for all observations."
        )
        cli::cli_abort(msg)
      }
      padded[subj, obs, k] <- logy
    }
  }
  padded
}
