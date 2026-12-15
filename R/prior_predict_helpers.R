# Validate simulation arguments and prepared priors for prior_predict().
# The complexity count includes short-circuit guards for invalid input types.
validate_prior_predict_inputs <- function( # nolint
  pr, n, noise, time
) {
  # Validate simulation arguments
  scalar_n <- is.numeric(n) && length(n) == 1L && is.finite(n)
  valid_n <- scalar_n && n >= 1 && n <= .Machine$integer.max && n == floor(n)
  invalid_n <- !valid_n
  if (invalid_n) {
    cli::cli_abort("{.arg n} must be a positive integer.")
  }
  
  invalid_noise <- !(is.logical(noise) && length(noise) == 1L && !is.na(noise))
  if (invalid_noise) {
    cli::cli_abort("{.arg noise} must be TRUE or FALSE.")
  }
  
  finite_time <- is.numeric(time) &&
    (is.finite(time) |> all())
  invalid_time <- !(finite_time && length(time) > 0L)
  if (invalid_time) {
    cli::cli_abort(
      "{.arg time} must contain finite numeric values."
    )
  }
  
  n_params <- pr$n_params
  mu_hyp <- pr$mu.hyp[1, ] # nolint
  prec_hyp <- pr$prec.hyp[1, , ] # nolint
  prec_hyp <- diag(prec_hyp)
  omega <- pr$omega[1, , ] # nolint
  omega <- diag(omega)
  wishdf <- pr$wishdf
  obs_prec <- pr$prec.logy.hyp[1, ] # nolint

  valid_mu <- is.numeric(mu_hyp) && (is.finite(mu_hyp) |> all())
  valid_prec <- is.numeric(prec_hyp) && all(is.finite(prec_hyp) & prec_hyp > 0)
  invalid_population <- !(valid_mu && valid_prec)
  if (invalid_population) {
    cli::cli_abort("Invalid prepared population-mean priors.")
  }
  
  invalid_omega <- !(is.numeric(omega) && all(is.finite(omega) & omega > 0))
  if (invalid_omega) {
    cli::cli_abort("{.arg omega_param} must contain positive, finite values.")
  }
  
  scalar_wishdf <- is.numeric(wishdf) && is.finite(wishdf)
  invalid_wishdf <- !(scalar_wishdf && wishdf >= n_params)
  if (invalid_wishdf) {
    cli::cli_abort(
      "{.arg wishdf_param} must be a single number of at least {n_params}."
    )
  }
  
  valid_obs_prec <- is.numeric(obs_prec) &&
    all(is.finite(obs_prec) & obs_prec > 0)
  invalid_obs_prec <- !valid_obs_prec
  if (invalid_obs_prec) {
    cli::cli_abort(
      "Observation-precision hyperparameters must be positive."
    )
  }
  
}
