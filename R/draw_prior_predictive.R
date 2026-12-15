#' Simulate Individual-Level Prior Predictive Parameters
#'
#' @param pr Prepared priors returned by prep_priors().
#' @param n Number of prior draws.
#'
#' @return Data frame of individual-level biological parameters.
#' @keywords internal
draw_prior_predictive <- function(pr, n = 10000) {
  n_params <- pr$n_params

  # Extract prepared prior parameters
  mu_hyp <- pr$mu.hyp[1, ] # nolint
  mu_hyp <- as.numeric(mu_hyp)
  prec_hyp <- pr$prec.hyp[1, , ] # nolint
  omega <- pr$omega[1, , ] # nolint
  wishdf <- as.numeric(pr$wishdf)
  prec_logy_hyp <- pr$prec.logy.hyp[1, ] # nolint
  prec_logy_hyp <- as.numeric(prec_logy_hyp)
  
  # Precision to covariance
  mu_cov <- solve(prec_hyp)
  wishart_scale <- solve(omega)
  
  # Allocate parameter draws
  par_draws <- matrix(
    NA_real_,
    nrow = n,
    ncol = n_params
  )
  
  # Draw from full hierarchical prior
  for (i in seq_len(n)) {
    
    # Population location parameters
    mu_i <- MASS::mvrnorm(
      n = 1,
      mu = mu_hyp,
      Sigma = mu_cov
    )
    
    # Between-individual precision matrix
    prec_draw <- stats::rWishart(
      n = 1,
      df = wishdf,
      Sigma = wishart_scale
    )
    prec_i <- prec_draw[, , 1] # nolint
    individual_cov <- solve(prec_i)
    
    # Individual latent parameters
    par_draws[i, ] <- MASS::mvrnorm( # nolint
      n = 1,
      mu = mu_i,
      Sigma = individual_cov
    )
  }
  
  # Observation-level uncertainty
  prec_logy <- stats::rgamma(
    n,
    shape = prec_logy_hyp[1],
    rate = prec_logy_hyp[2]
  )
  
  sigma_logy <- sqrt(1 / prec_logy)
  
  # Transform to biological parameters
  y0 <- exp(par_draws[, 1]) # nolint
  change_y <- exp(par_draws[, 2]) # nolint
  y1 <- y0 + change_y
  t1 <- exp(par_draws[, 3]) # nolint
  alpha <- exp(par_draws[, 4]) # nolint
  shape <- 1 + exp(par_draws[, 5]) # nolint
  
  # Stable computation of beta
  beta <- (
    log1p(change_y / y0)
  ) / t1
  
  draw_ids <- seq_len(n)
  tibble::tibble(
    draw = draw_ids,
    y0 = y0,
    y1 = y1,
    t1 = t1,
    alpha = alpha,
    shape = shape,
    beta = beta,
    sigma_logy = sigma_logy
  ) |>
    as.data.frame()
}
