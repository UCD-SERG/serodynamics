# Validate simulation arguments and prepared priors for prior_predict().
validate_prior_predict_inputs <- function(pr, n, noise, time) {
  # Validate simulation arguments
  if (!is.numeric(n) || length(n) != 1L ||
        !is.finite(n) || n < 1 || n > .Machine$integer.max || n != floor(n)) {
    cli::cli_abort("{.arg n} must be a positive integer.")
  }
  
  if (!is.logical(noise) || length(noise) != 1L ||
        is.na(noise)) {
    cli::cli_abort("{.arg noise} must be TRUE or FALSE.")
  }
  
  if (!is.numeric(time) || length(time) == 0L ||
        any(!is.finite(time))) {
    cli::cli_abort(
      "{.arg time} must contain finite numeric values."
    )
  }
  
  n_params <- pr$n_params
  expected_dims <- c(n_params, n_params)
  mu_hyp <- pr$mu.hyp[1, ]
  prec_hyp <- pr$prec.hyp[1, , ]
  omega <- pr$omega[1, , ]
  wishdf <- pr$wishdf
  prec_logy_hyp <- pr$prec.logy.hyp[1, ]

  if (length(mu_hyp) != n_params ||
        !identical(dim(prec_hyp), expected_dims) || any(!is.finite(mu_hyp)) ||
        any(!is.finite(diag(prec_hyp))) || any(diag(prec_hyp) <= 0)) {
    cli::cli_abort("Invalid prepared population-mean priors.")
  }
  
  if (!identical(dim(omega), expected_dims)) {
    cli::cli_abort(
      "The prepared Wishart matrix must be {n_params} by {n_params}."
    )
  }
  
  if (length(wishdf) != 1L || !is.finite(wishdf) || wishdf < n_params) {
    cli::cli_abort(
      "{.arg wishdf_param} must be at least {n_params}."
    )
  }
  
  if (length(prec_logy_hyp) != 2L || any(!is.finite(prec_logy_hyp)) ||
        any(prec_logy_hyp <= 0)) {
    cli::cli_abort(
      "Observation-precision hyperparameters must be positive."
    )
  }
  
}
