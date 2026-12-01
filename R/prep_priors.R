#' @title Prepare priors
#' @description
#' Takes multiple [vector] inputs to allow for modifiable priors. 
#' Priors must be specified as an option in `run_serodynamics()`.
#' 
#' @param max_antigens An [integer] specifying how many
#' antigen-isotypes (biomarkers) will be modeled.
#' @param mu_hyp_param A numeric vector of prior means for the population-level
#' location parameters, in order `log(y0)`, `log(y1 - y0)`, `log(t1)`,
#' `log(alpha)`, and `log(r - 1)` when the model estimates a shape parameter.
#' @param prec_hyp_param A numeric vector of diagonal entries of the prior
#' precision matrix for the population-level location parameters,
#' in the same order as `mu_hyp_param`.
#' @param omega_param A numeric vector of diagonal entries of the inverse
#' scale matrix for the Wishart prior on between-individual precision,
#' in the same order as `mu_hyp_param`.
#' @param wishdf_param A single integer specifying the degrees of freedom
#' of the Wishart prior on between-individual precision.
#' At a fixed scale matrix, greater degrees of freedom concentrate individual
#' parameters more tightly around the population mean.
#' @param prec_logy_hyp_param A numeric vector of length two giving the shape
#' and rate of the gamma prior on observation precision on the log scale.
#'
#' @details Supply five values each for `mu_hyp_param`, `prec_hyp_param`, and
#' `omega_param` for power-law decay. For exponential decay, supply the first
#' four values because that model has no shape parameter.
#' @inheritParams run_serodynamics decay_type
#'
#' @returns A "curve_params_priors" object 
#' (a subclass of [list] with the inputs to `prep_priors()` attached 
#' as [attributes] entry named `"used_priors"`), containing the following
#' elements:
#' - "n_params": Corresponds to the 5 parameters being estimated. When 
#' `decay_type = "exponential"`, 4 parameters are being estimated.
#' - "mu.hyp": A [matrix] of hyperpriors with dimensions
#' `max_antigens` x 5 (# of parameters), representing the mean of the
#' hyperprior distribution for the five seroresponse parameters: y0, y1, t1, 
#' alpha, and r) (`max_antigens` x 4 when `decay_type = "exponential"`, 
#' including y0, y1, t1, and alpha).
#' - "prec.hyp": A three-dimensional [numeric] [array] 
#' with dimensions `max_antigens` x 5 (# of parameters), 
#' containing the precision matrices of the hyperprior distributions of
#' `mu.hyp`, for each biomarker (`max_antigens` x 4 when 
#' `decay_type = "exponential"`).
#' - "omega" : A three-dimensional [numeric] [array] with 5 [matrix],each
#' with dimensions `max_antigens` x 5 (# of parameters), representing the
#' precision matrix of Wishart hyper-priors for `prec.hyp` (`max_antigens` x 4 
#' when `decay_type = "exponential"`).
#' - "wishdf": A [vector] of 2 values specifying the degrees of freedom
#' for the Wishart distribution used in the subject-level precision prior.
#' - "prec.logy.hyp": A [matrix] of hyper-parameters for the precision
#' (inverse variance) of individual variation measuring
#' `max_antigens` x 2, on the log-scale.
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
