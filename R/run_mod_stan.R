#' @title Run Stan Model
#' @author Kwan Ho Lee
#' @description
#'  `run_mod_stan()` takes a data frame and adjustable MCMC inputs to fit a
#'  Bayesian model using Stan (via cmdstanr) to estimate antibody dynamic 
#'  curve parameters. The model estimates seroresponse dynamics to an
#'  infection. The antibody dynamic curve includes the following parameters:
#'  - y0 = baseline antibody concentration
#'  - y1 = peak antibody concentration
#'  - t1 = time to peak
#'  - alpha = decay rate
#'  - shape = shape parameter
#' @param data A [base::data.frame()] with the required columns (see details).
#' @param file_mod The name of the file that contains model structure 
#' (a .stan file).
#' @param nchain A positive [integer] specifying the number of MCMC chains 
#' to be run per Stan model.
#' @param nadapt An [integer] specifying the number of warmup/adaptation 
#' iterations per chain (Stan equivalent of JAGS adapt + burnin).
#' @param niter An [integer] specifying the number of post-warmup iterations.
#' @param strat A [character] string specifying the stratification variable,
#' entered in quotes.
#' @param with_post A [logical] value specifying whether the raw CmdStanR fit
#' object(s) should be stored as an attribute (`stan.fit`) of the returned
#' `sr_model` object. When `TRUE`, the posterior draws are accessible for
#' functions like [sample_predictive_stan()]. Note: These objects can be large.
#' @param adapt_delta A [numeric] in (0, 1) for the sampler's target acceptance
#' probability (CmdStan default 0.8). Raise (e.g. 0.95) to reduce divergent
#' transitions for difficult posteriors.
#' @param max_treedepth A positive [integer] cap on the NUTS tree depth
#' (CmdStan default 10).
#' @param init Initial-value specification passed to CmdStanR (function, list,
#' or numeric range). Default `NULL` uses CmdStanR's random initialization.
#' @param ... Additional arguments passed to `prep_priors_stan()`.
#' @returns An `sr_model` class object: a subclass of [dplyr::tbl_df] that
#' contains MCMC samples from the joint posterior distribution of the model
#' parameters, conditional on the provided input `data`,
#' with the same columns as the output of `run_serodynamics()`.
#' Fitted and residual values are stored as an attribute named
#' `fitted_residuals`, where `run_serodynamics()` stores `original_data`,
#' `strat` and `decay_type` instead.
#' When `with_post = TRUE`,
#' the raw CmdStanR fit object(s) are stored as an attribute named `stan.fit`.
#' Note: The `nBurnin` attribute on the returned object reflects `nadapt`
#' (Stan warmup iterations), not a post-warmup burnin (Stan has none).
#' @inheritDotParams prep_priors_stan
#' @export
#' @example inst/examples/run_mod_stan-examples.R
run_mod_stan <- function(data,
                         file_mod = serodynamics_example("model.stan"),
                         nchain = 4,
                         nadapt = 1000,
                         niter = 1000,
                         strat = NA,
                         with_post = FALSE,
                         adapt_delta = NULL,
                         max_treedepth = NULL,
                         init = NULL,
                         ...) {
  check_nchain(nchain)
  strat_list <- setup_stratification(data, strat)
  is_empty <- length(strat_list) == 0
  if (is_empty) {
    msg <- c(
      "Input data is empty or has no valid stratification levels.",
      "i" = "Please provide data with at least one row."
    )
    cli::cli_abort(msg)
  }
  check_stan_available()

  # Prepare every stratum first, so a problem in one stops the run early
  strata <- strat_list |>
    lapply(prep_stan_stratum, data = data, strat = strat)
  check_same_antigens(strata)

  longdata <- strata[[length(strata)]]$longdata
  priorspec <- prep_priors_stan(max_antigens = longdata$n_antigen_isos, ...)

  # Compile once, for all strata
  mod <- cmdstanr::cmdstan_model(file_mod)
  strata_fits <- strata |>
    lapply(
      fit_stan_stratum,
      mod = mod,
      priorspec = priorspec,
      strat = strat,
      nchain = nchain,
      nadapt = nadapt,
      iter_sampling = niter,
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      init = init
    )
  last_fit <- strata_fits[[length(strata_fits)]]

  fit_res <- strata_fits |>
    lapply(`[[`, "fit_res") |>
    dplyr::bind_rows()
  stan_out <- strata_fits |>
    lapply(`[[`, "draws") |>
    dplyr::bind_rows() |>
    tidyr::drop_na() |>
    format_model_output(
      mod_atts = last_fit$mod_atts,
      priorspec = priorspec,
      fit_res = fit_res
    )

  if (with_post) {
    stan_fits <- strata_fits |> lapply(`[[`, "stan_fit")
    names(stan_fits) <- as.character(strat_list)
    attr(stan_out, "stan.fit") <- stan_fits
  }

  # Attach antigens and ids attributes for sample_predictive_stan()
  stan_out |>
    structure(
      antigens = attributes(longdata)$antigens,
      ids = attributes(longdata)$ids
    )
}
