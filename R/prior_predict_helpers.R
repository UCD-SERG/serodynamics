# Validate simulation arguments and prepared priors for prior_predict().
validate_prior_predict_inputs <- function(pr, n, noise, time) {
  # Validate simulation arguments
  scalar_n <- is.numeric(n) && length(n) == 1L && is.finite(n)
  if (!scalar_n || n < 1 || n > .Machine$integer.max || n != floor(n)) {
    cli::cli_abort("{.arg n} must be a positive integer.")
  }
  
  if (!is.logical(noise) || length(noise) != 1L || is.na(noise)) {
    cli::cli_abort("{.arg noise} must be TRUE or FALSE.")
  }
  
  if (!is.numeric(time) || length(time) == 0L || any(!is.finite(time))) {
    cli::cli_abort(
      "{.arg time} must contain finite numeric values."
    )
  }
  
  n_params <- pr$n_params
  mu_hyp <- pr$mu.hyp[1, ]
  prec_hyp <- diag(pr$prec.hyp[1, , ])
  omega <- diag(pr$omega[1, , ])
  wishdf <- pr$wishdf
  obs_prec <- pr$prec.logy.hyp[1, ]

  valid_mu <- is.numeric(mu_hyp) && all(is.finite(mu_hyp))
  valid_prec <- is.numeric(prec_hyp) && all(is.finite(prec_hyp) & prec_hyp > 0)
  if (!valid_mu || !valid_prec) {
    cli::cli_abort("Invalid prepared population-mean priors.")
  }
  
  if (!is.numeric(omega) || any(!is.finite(omega)) || any(omega <= 0)) {
    cli::cli_abort("{.arg omega_param} must contain positive, finite values.")
  }
  
  if (!is.numeric(wishdf) || !is.finite(wishdf) || wishdf < n_params) {
    cli::cli_abort(
      "{.arg wishdf_param} must be a single number of at least {n_params}."
    )
  }
  
  if (!is.numeric(obs_prec) || !all(is.finite(obs_prec) & obs_prec > 0)) {
    cli::cli_abort(
      "Observation-precision hyperparameters must be positive."
    )
  }
  
}
