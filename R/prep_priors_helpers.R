#' Count the curve parameters that a decay type estimates
#'
#' @param decay_type Decay function: `"power"` or `"exponential"`
#'
#' @returns An [integer]: 5 for power decay (y0, y1, t1, alpha, shape),
#'   or 4 for exponential decay, which fixes `shape`
#' @keywords internal
#' @noRd
count_curve_params <- function(decay_type) {
  if (decay_type == "power") 5L else 4L
}

#' Check that a prior has one value per curve parameter
#'
#' @param x Prior vector to check
#' @param arg Name of the argument that `x` came from
#' @param decay_type Decay function: `"power"` or `"exponential"`
#'
#' @returns NULL (throws error if the length is wrong)
#' @keywords internal
#' @noRd
check_prior_length <- function(x, arg, decay_type) {
  n_params <- count_curve_params(decay_type)
  if (length(x) == n_params) {
    return(invisible(NULL))
  }
  if (decay_type == "exponential") {
    cli::cli_abort("Need to specify {n_params} priors for {.arg {arg}}
                   when {.arg decay_type} = {.val exponential}")
  }
  cli::cli_abort("Need to specify {n_params} priors for {.arg {arg}}")
}

#' Validate prior parameters
#'
#' @param mu_hyp_param Prior mean parameters
#' @param prec_hyp_param Prior precision parameters
#' @param omega_param Wishart hyperprior parameters
#' @param wishdf_param Wishart degrees of freedom
#' @param prec_logy_hyp_param Log-scale precision parameters
#' @param decay_type Decay function: `"power"` (5 curve parameters) or
#'   `"exponential"` (4 curve parameters, without `shape`)
#'
#' @returns NULL (throws error if validation fails)
#' @keywords internal
#' @noRd
validate_prior_params <- function(mu_hyp_param,
                                  prec_hyp_param,
                                  omega_param,
                                  wishdf_param,
                                  prec_logy_hyp_param,
                                  decay_type = "power") {
  n_params <- count_curve_params(decay_type)
  check_prior_length(mu_hyp_param, "mu_hyp_param", decay_type)
  check_prior_length(prec_hyp_param, "prec_hyp_param", decay_type)
  check_prior_length(omega_param, "omega_param", decay_type)
  if (length(wishdf_param) != 1) {
    cli::cli_abort("Need to specify 1 prior for {.arg wishdf_param}")
  }
  if (length(prec_logy_hyp_param) != 2) {
    cli::cli_abort("Need to specify 2 priors for {.arg prec_logy_hyp_param}")
  }
  
  # Validate that precision/covariance parameters are positive and finite
  # (required for matrix inversions in both JAGS and Stan models)
  if (any(!is.finite(prec_hyp_param)) || any(prec_hyp_param <= 0)) {
    cli::cli_abort(
      paste(
        "{.arg prec_hyp_param} must contain finite positive values",
        "(required for matrix inversions)"
      )
    )
  }
  if (any(!is.finite(omega_param)) || any(omega_param <= 0)) {
    cli::cli_abort(
      paste(
        "{.arg omega_param} must contain finite positive values",
        "(required for matrix inversions)"
      )
    )
  }
  if (any(!is.finite(prec_logy_hyp_param)) || any(prec_logy_hyp_param <= 0)) {
    cli::cli_abort(
      paste(
        "{.arg prec_logy_hyp_param} must contain finite positive values",
        "(required for matrix inversions)"
      )
    )
  }
  
  # Wishart degrees of freedom must be >= number of parameters
  if (!is.finite(wishdf_param) || wishdf_param < n_params) {
    cli::cli_abort(
      paste(
        "{.arg wishdf_param} must be >= {n_params}",
        "(number of parameters in the model)"
      )
    )
  }
  
  invisible(NULL)
}

#' Initialize and fill prior arrays
#'
#' @param max_antigens Number of antigen-isotype combinations
#' @param mu_hyp_param Prior mean parameters
#' @param prec_hyp_param Prior precision parameters
#' @param omega_param Wishart hyperprior parameters
#' @param wishdf_param Wishart degrees of freedom
#' @param prec_logy_hyp_param Log-scale precision parameters
#' @param decay_type Decay function: `"power"` (5 curve parameters) or
#'   `"exponential"` (4 curve parameters, without `shape`)
#'
#' @returns A list with initialized prior arrays
#' @keywords internal
#' @noRd
initialize_prior_arrays <- function(max_antigens,
                                    mu_hyp_param,
                                    prec_hyp_param,
                                    omega_param,
                                    wishdf_param,
                                    prec_logy_hyp_param,
                                    decay_type = "power") {
  # Validate max_antigens is positive
  if (!is.numeric(max_antigens) || length(max_antigens) != 1 ||
        max_antigens < 1 || max_antigens != as.integer(max_antigens)) {
    cli::cli_abort(
      c(
        "{.arg max_antigens} must be a positive integer,",
        "not {.val {max_antigens}}."
      )
    )
  }
  
  n_params <- count_curve_params(decay_type)
  mu_hyp <- array(NA, dim = c(max_antigens, n_params))
  prec_hyp <- array(NA, dim = c(max_antigens, n_params, n_params))
  omega <- array(NA, dim = c(max_antigens, n_params, n_params))
  wishdf <- rep(NA, max_antigens)
  prec_logy_hyp <- array(NA, dim = c(max_antigens, 2))
  
  # The parameters are log(c(y0, y1 - y0, t1, alpha, shape - 1)),
  # without the last one for exponential decay
  # Use seq_len() to avoid 1:0 issue when max_antigens == 0
  for (k in seq_len(max_antigens)) {
    mu_hyp[k, ] <- mu_hyp_param
    prec_hyp[k, , ] <- diag(prec_hyp_param)
    omega[k, , ] <- diag(omega_param)
    wishdf[k] <- wishdf_param
    prec_logy_hyp[k, ] <- prec_logy_hyp_param
  }
  
  list(
    n_params = n_params,
    mu_hyp = mu_hyp,
    prec_hyp = prec_hyp,
    omega = omega,
    wishdf = wishdf,
    prec_logy_hyp = prec_logy_hyp
  )
}
