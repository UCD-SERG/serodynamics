#' @title Prepare priors
#' @description
#' Takes multiple [vector] inputs to allow for modifiable priors.
#' Priors must be specified as an option in `run_serodynamics()`.
#'
#' The arguments correspond one to one with the hyperprior statements in the
#' model file:
#'
#' - `mu_hyp_param` and `prec_hyp_param` are the mean and precision of
#'   `mu.par[iso, ] ~ dmnorm(mu.hyp[iso, ], prec.hyp[iso, , ])`, the
#'   population mean vector.
#' - `omega_param` and `wishdf_param` are the scale matrix and degrees of
#'   freedom of
#'   `prec.par[iso, , ] ~ dwish(omega[iso, , ], wishdf[iso])`, the precision
#'   with which individual parameter vectors vary around that mean.
#' - `prec_logy_hyp_param` is the shape and rate of
#'   `prec.logy[iso] ~ dgamma(prec.logy.hyp[iso, 1], prec.logy.hyp[iso, 2])`,
#'   the precision of the observations around each fitted curve.
#'
#' @param max_antigens An [integer] specifying how many
#' antigen-isotypes (biomarkers) will be modeled.
#' @param mu_hyp_param A [numeric] [vector] of 5 values: the prior mean of the
#' population mean vector, for each biomarker.
#' The model samples the curve parameters on the log scale, so these are
#' prior means for, in order:
#'    - `log(y0)`, the baseline antibody concentration
#'    - `log(y1 - y0)`, the rise from baseline to the peak (not the peak
#'    itself)
#'    - `log(t1)`, the time to peak
#'    - `log(alpha)`, the decay rate
#'    - `log(shape - 1)`, where `shape` is the decay exponent `r`
#' When `decay_type = "exponential"` the fifth value is omitted, because
#' `shape` is fixed at 1, and only 4 values are given.
#' @param prec_hyp_param A [numeric] [vector] of 5 values: the diagonal of the
#' precision matrix (inverse variance) of that prior, so a value of `p` is a
#' prior standard deviation of `1 / sqrt(p)` log units around the
#' corresponding entry of `mu_hyp_param`.
#' Off-diagonal entries are zero, so the five coordinates are a priori
#' independent.
#' Will be 5 values long corresponding to the 5 estimated parameters
#' (4 values when `decay_type = "exponential"`).
#' @param omega_param A [numeric] [vector] of 5 values: the diagonal of the
#' scale matrix of the Wishart prior on the **between-individual** precision
#' matrix, which is the matrix the individual parameter vectors are drawn
#' around the population mean with.
#' A Wishart with scale matrix `R` and `k` degrees of freedom has mean
#' `k * solve(R)`, so these values and `wishdf_param` together say how much
#' individuals are expected to differ: the prior mean precision of a
#' coordinate is `wishdf_param / omega_param`.
#' Will be 5 values long corresponding to the 5 estimated parameters
#' (4 values when `decay_type = "exponential"`).
#' @param wishdf_param An [integer] [vector] of 1 value specifying the degrees
#' of freedom of that Wishart prior.
#' Must be 1 value long, and cannot be less than the number of estimated
#' parameters.
#'    - The value of `wishdf_param` controls how informative the Wishart prior
#'      is. Higher values lead to tighter priors on individual variation.
#'      Lower values (e.g., 5-10) make the prior more weakly informative,
#'      which can help improve convergence if the model is over-regularized.
#' @param prec_logy_hyp_param A [numeric] [vector] of 2 values: the shape and
#' the rate of the gamma prior on the precision of the observations around
#' each fitted curve, on the log scale.
#' Its mean is `shape / rate`, so `c(4, 1)` is a prior mean precision of 4,
#' which is a measurement standard deviation of about 0.5 log units.
#' Must be 2 values long.
#' @inheritParams run_serodynamics decay_type
#'
#' @returns A "curve_params_priors" object 
#' (a subclass of [list] with the inputs to `prep_priors()` attached 
#' as [attributes] entry named `"used_priors"`), containing the following
#' elements:
#' - "n_params": Corresponds to the 5 parameters being estimated. When 
#' `decay_type = "exponential"`, 4 parameters are being estimated.
#' - "mu.hyp": A [matrix] with dimensions `max_antigens` x `n_params`, holding
#' `mu_hyp_param` once per biomarker: the prior mean of the population mean
#' vector, on the log scale described under `mu_hyp_param`.
#' - "prec.hyp": A three-dimensional [numeric] [array] with dimensions
#' `max_antigens` x `n_params` x `n_params`, holding `diag(prec_hyp_param)`
#' once per biomarker: the prior precision of that population mean vector.
#' - "omega" : A three-dimensional [numeric] [array] with dimensions
#' `max_antigens` x `n_params` x `n_params`, holding `diag(omega_param)` once
#' per biomarker: the scale matrix of the Wishart prior on the
#' between-individual precision matrix.
#' - "wishdf": A [vector] of `max_antigens` values, each `wishdf_param`,
#' specifying the degrees of freedom of that Wishart prior.
#' - "prec.logy.hyp": A [matrix] with dimensions `max_antigens` x 2, holding
#' the shape and rate of the gamma prior on the measurement precision, once
#' per biomarker.
#' - `used_priors` = inputs to `prep_priors()` attached as attributes.
#' @export
#' @example inst/examples/examples-prep_priors.R

prep_priors <- function(max_antigens,
                        mu_hyp_param = NULL,
                        prec_hyp_param = NULL,
                        omega_param = NULL,
                        wishdf_param = NULL,
                        prec_logy_hyp_param = NULL,
                        decay_type = "power") {
  
  decay_type <- match.arg(decay_type, c("power", "exponential"))
  
  # Ensuring the length of specified priors is correct.
  # mu_hyp_param
  if (length(mu_hyp_param) != 5 && decay_type == "power") {
    cli::cli_abort("Need to specify 5 priors for {.arg mu_hyp_param}")
  } else if (length(mu_hyp_param) != 4 && decay_type == "exponential") {
    cli::cli_abort("Need to specify 4 priors for {.arg mu_hyp_param}
                   when {.arg decay_type} = {.val exponential}")
  } 
  # prec_hyp_param
  if (length(prec_hyp_param) != 5 && decay_type == "power") {
    cli::cli_abort("Need to specify 5 priors for {.arg prec_hyp_param}") 
  } else if (length(prec_hyp_param) != 4 && decay_type == "exponential") {
    cli::cli_abort("Need to specify 4 priors for {.arg prec_hyp_param}
                   when {.arg decay_type} = {.val exponential}")
  }
  # omega_hyp_param
  if (length(omega_param) != 5 && decay_type == "power") {
    cli::cli_abort("Need to specify 5 priors for {.arg omega_param}")
  } else if (length(omega_param) != 4 && decay_type == "exponential") {
    cli::cli_abort("Need to specify 4 priors for {.arg omega_param}
                   when {.arg decay_type} = {.val exponential}")
  }
  # wishdf_param
  if (length(wishdf_param) != 1) {
    cli::cli_abort("Need to specify 1 prior for {.arg wishdf_param}")
  }
  # prec_logy_hyp_param
  if (length(prec_logy_hyp_param) != 2) {
    cli::cli_abort("Need to specify 2 priors for {.arg prec_logy_hyp_param}")
  }


  # Model parameters
  n_params <- if (decay_type == "power") 5L else 4L
  # Assuming 5 model parameters [ y0, y1, t1, alpha, shape], 4 if exponential
 
  mu_hyp <- array(NA, dim = c(max_antigens, n_params))
  prec_hyp <- array(NA, dim = c(max_antigens, n_params, n_params))
  omega <- array(NA, dim = c(max_antigens, n_params, n_params))
  wishdf <- rep(NA, max_antigens)
  prec_logy_hyp <- array(NA, dim = c(max_antigens, 2))

  # Fill parameter arrays
  # the parameters are log(c(y0, y1 - y0, t1, alpha, shape-1))
  for (k.test in 1:max_antigens) {
    mu_hyp[k.test, ] <- mu_hyp_param
    prec_hyp[k.test, , ] <- diag(prec_hyp_param)
    omega[k.test, , ] <- diag(omega_param)
    wishdf[k.test] <- wishdf_param
    prec_logy_hyp[k.test, ] <- prec_logy_hyp_param
  }

  # Return results as a list
  prepped_priors <- list(
    "n_params" = n_params,
    "mu.hyp" = mu_hyp,
    "prec.hyp" = prec_hyp,
    "omega" = omega,
    "wishdf" = wishdf,
    "prec.logy.hyp" = prec_logy_hyp
  ) |>
    structure(
              class = c("curve_params_priors", "list"))
  # Creating two objects in a list, one will be used in run_serodynamics and
  # the other will be attached to run_serodynamics output as an attribute.
  prepped_priors <- prepped_priors |> 
    structure("used_priors" = list(
                                   mu_hyp_param = mu_hyp_param,
                                   prec_hyp_param = prec_hyp_param,
                                   omega_param = omega_param,
                                   wishdf_param = wishdf_param,
                                   prec_logy_hyp_param = prec_logy_hyp_param))

  return(prepped_priors)
}
