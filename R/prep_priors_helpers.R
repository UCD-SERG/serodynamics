#' Count the curve parameters that a decay type estimates
#'
#' @param decay_type Decay function: `"power"` or `"exponential"`
#'
#' @returns An [integer]: 5 for power decay (y0, y1, t1, alpha, shape),
#'   or 4 for exponential decay, which fixes `shape`
#' @keywords internal
#' @noRd
count_curve_params <- function(decay_type) {
  is_power <- decay_type == "power"
  if (is_power) 5L else 4L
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
  wrong_length <- length(x) != n_params
  if (wrong_length) {
    is_exponential <- decay_type == "exponential"
    when <- if (is_exponential) {
      " when {.arg decay_type} = {.val exponential}"
    }
    msg <- paste0("Need to specify {n_params} priors for {.arg {arg}}", when)
    cli::cli_abort(msg)
  }
  invisible(NULL)
}

#' Check that every value of a prior is finite and positive
#'
#' Both the JAGS and the Stan model need this to invert their matrices.
#'
#' @param x Prior vector to check
#' @param arg Name of the argument that `x` came from
#'
#' @returns NULL (throws error if a value is not finite and positive)
#' @keywords internal
#' @noRd
check_prior_positive <- function(x, arg) {
  is_valid <- is.finite(x) & x > 0
  any_invalid <- !all(is_valid)
  if (any_invalid) {
    cli::cli_abort(
      "{.arg {arg}} must contain finite positive values \\
       (required for matrix inversions)"
    )
  }
  invisible(NULL)
}

#' Check the Wishart degrees of freedom
#'
#' @param wishdf_param Wishart degrees of freedom
#' @param n_params Number of curve parameters that the model estimates
#'
#' @returns NULL (throws error if validation fails)
#' @keywords internal
#' @noRd
check_wishdf <- function(wishdf_param, n_params) {
  too_low <- !is.finite(wishdf_param) || wishdf_param < n_params
  if (too_low) {
    cli::cli_abort(
      "{.arg wishdf_param} must be >= {n_params} \\
       (number of parameters in the model)"
    )
  }
  invisible(NULL)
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
  check_prior_length(mu_hyp_param, "mu_hyp_param", decay_type)
  check_prior_length(prec_hyp_param, "prec_hyp_param", decay_type)
  check_prior_length(omega_param, "omega_param", decay_type)
  wrong_wishdf_length <- length(wishdf_param) != 1
  if (wrong_wishdf_length) {
    cli::cli_abort("Need to specify 1 prior for {.arg wishdf_param}")
  }
  wrong_prec_logy_length <- length(prec_logy_hyp_param) != 2
  if (wrong_prec_logy_length) {
    cli::cli_abort("Need to specify 2 priors for {.arg prec_logy_hyp_param}")
  }

  check_prior_positive(prec_hyp_param, "prec_hyp_param")
  check_prior_positive(omega_param, "omega_param")
  check_prior_positive(prec_logy_hyp_param, "prec_logy_hyp_param")
  n_params <- count_curve_params(decay_type)
  check_wishdf(wishdf_param, n_params)

  invisible(NULL)
}

#' Give every antigen-isotype the same prior
#'
#' @param x Prior for one antigen-isotype: a [vector] or a square [matrix]
#' @param max_antigens Number of antigen-isotype combinations
#'
#' @returns An [array] whose first dimension is the antigen-isotype
#'   and whose other dimensions are those of `x`
#' @keywords internal
#' @noRd
repeat_for_antigens <- function(x, max_antigens) {
  has_dims <- is.matrix(x)
  x_dims <- if (has_dims) dim(x) else length(x)
  dims <- c(max_antigens, x_dims)
  x |>
    rep(each = max_antigens) |>
    array(dim = dims)
}

#' Initialize and fill prior arrays
#'
#' The parameters are `log(c(y0, y1 - y0, t1, alpha, shape - 1))`,
#' without the last one for exponential decay.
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
  is_positive_integer <- is.numeric(max_antigens) &&
    length(max_antigens) == 1 &&
    max_antigens >= 1 &&
    max_antigens == as.integer(max_antigens)
  not_a_count <- !is_positive_integer
  if (not_a_count) {
    msg <- c(
      "{.arg max_antigens} must be a positive integer,",
      "not {.val {max_antigens}}."
    )
    cli::cli_abort(msg)
  }

  n_params <- count_curve_params(decay_type)
  mu_hyp <- mu_hyp_param |> repeat_for_antigens(max_antigens)
  prec_hyp <- prec_hyp_param |>
    diag() |>
    repeat_for_antigens(max_antigens)
  omega <- omega_param |>
    diag() |>
    repeat_for_antigens(max_antigens)
  wishdf <- wishdf_param |>
    unname() |>
    rep(times = max_antigens)
  prec_logy_hyp <- prec_logy_hyp_param |> repeat_for_antigens(max_antigens)

  list(
    n_params = n_params,
    mu_hyp = mu_hyp,
    prec_hyp = prec_hyp,
    omega = omega,
    wishdf = wishdf,
    prec_logy_hyp = prec_logy_hyp
  )
}
