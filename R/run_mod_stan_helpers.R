#' Check whether the cmdstanr package is installed
#'
#' @returns A [logical]
#' @keywords internal
#' @noRd
cmdstanr_is_installed <- function() {
  requireNamespace("cmdstanr", quietly = TRUE)
}

#' Check whether CmdStan itself is installed
#'
#' @returns A [logical]
#' @keywords internal
#' @noRd
cmdstan_is_installed <- function() {
  version <- cmdstanr::cmdstan_version(error_on_NA = FALSE)
  !is.null(version)
}

#' Stop unless both cmdstanr and CmdStan are installed
#'
#' @returns NULL (throws error if either is missing)
#' @keywords internal
#' @noRd
check_stan_available <- function() {
  no_cmdstanr <- !cmdstanr_is_installed()
  if (no_cmdstanr) {
    msg <- c(
      "Package {.pkg cmdstanr} is required but not installed.",
      "i" = "Install it with: \\
             {.code install.packages('cmdstanr', \\
             repos = c('https://stan-dev.r-universe.dev', \\
             getOption('repos')))}"
    )
    cli::cli_abort(msg)
  }

  no_cmdstan <- !cmdstan_is_installed()
  if (no_cmdstan) {
    msg <- c(
      "CmdStan is not installed or not configured properly.",
      "i" = "Install CmdStan with: {.code cmdstanr::install_cmdstan()}",
      "i" = "See {.url https://mc-stan.org/cmdstanr/} for more information."
    )
    cli::cli_abort(msg)
  }
  invisible(NULL)
}

#' Check the number of chains
#'
#' @param nchain Number of MCMC chains
#'
#' @returns NULL (throws error unless `nchain` is a positive integer)
#' @keywords internal
#' @noRd
check_nchain <- function(nchain) {
  is_positive_integer <- is.numeric(nchain) &&
    length(nchain) == 1 &&
    nchain >= 1 &&
    nchain == as.integer(nchain)
  not_a_count <- !is_positive_integer
  if (not_a_count) {
    msg <- c(
      "{.arg nchain} must be a positive integer.",
      "x" = "You provided: {.val {nchain}}"
    )
    cli::cli_abort(msg)
  }
  invisible(NULL)
}

#' Prepare the data of one stratum
#'
#' @param strat_level Stratification level to keep
#' @param data Input data frame
#' @param strat Stratification variable name (or NA)
#'
#' @returns A [list] with the stratum's level, its rows of `data`,
#'   and the same rows prepared for Stan
#' @keywords internal
#' @noRd
prep_stan_stratum <- function(strat_level, data, strat) {
  stratum_data <- filter_by_stratification(data, strat, strat_level)
  longdata <- prep_data_stan(stratum_data)
  list(
    strat_level = strat_level,
    original_data = stratum_data,
    longdata = longdata
  )
}

#' Check that every stratum has the same antigens in the same order
#'
#' The output stores one set of priors and antigens for all strata.
#'
#' @param strata A [list] of outputs of `prep_stan_stratum()`
#'
#' @returns NULL (throws error if the antigens differ)
#' @keywords internal
#' @noRd
check_same_antigens <- function(strata) {
  first_antigens <- attributes(strata[[1]]$longdata)$antigens
  for (stratum in strata) {
    current_antigens <- attributes(stratum$longdata)$antigens
    antigens_differ <- !identical(current_antigens, first_antigens)
    if (antigens_differ) {
      msg <- c(
        "Inconsistent antigen dimensions across strata.",
        "i" = "First stratum has {length(first_antigens)} antigens: \\
               {paste(first_antigens, collapse = ', ')}",
        "i" = "Current stratum '{stratum$strat_level}' has \\
               {length(current_antigens)} antigens: \\
               {paste(current_antigens, collapse = ', ')}",
        "i" = "All strata must have the same antigens in the same order \\
               for stratified Stan models."
      )
      cli::cli_abort(msg)
    }
  }
  invisible(NULL)
}

#' Convert Stan draws to an mcmc.list
#'
#' Builds a plain numeric matrix per chain. Passing a `draws_array` slice
#' directly to coda can yield an obsolete-mcmc-object error on some coda
#' versions.
#'
#' @param draws A `draws_array` with dimensions iteration, chain and variable
#'
#' @returns A [coda::mcmc.list()]
#' @keywords internal
#' @noRd
draws_to_mcmc_list <- function(draws) {
  draw_dims <- dim(draws)
  variable_names <- dimnames(draws)[[3]]
  draw_names <- list(NULL, NULL, variable_names)
  chains <- draws |>
    as.numeric() |>
    array(dim = draw_dims, dimnames = draw_names) |>
    asplit(MARGIN = 2)
  chains |>
    lapply(coda::mcmc) |>
    coda::as.mcmc.list()
}

#' Sample one stratum and arrange its draws
#'
#' @param stratum Output of `prep_stan_stratum()`
#' @param mod Compiled model from [cmdstanr::cmdstan_model()]
#' @param priorspec Output of [prep_priors_stan()]
#' @param strat Stratification variable name (or NA)
#' @param nchain,nadapt See [run_mod_stan()]
#' @param ... Other arguments for the model's `sample()` method
#'
#' @returns A [list] with the draws, their `ggmcmc` attributes,
#'   the fitted values and residuals, and the CmdStanR fit
#' @keywords internal
#' @noRd
fit_stan_stratum <- function(stratum,
                             mod,
                             priorspec,
                             strat,
                             nchain,
                             nadapt,
                             ...) {
  longdata <- stratum$longdata
  # n_params is in longdata already
  priors <- priorspec[names(priorspec) != "n_params"]
  stan_data <- c(longdata, priors)

  stan_fit <- mod$sample(
    data = stan_data,
    chains = nchain,
    parallel_chains = nchain,
    iter_warmup = nadapt,
    refresh = 0,  # Suppress iteration messages
    show_messages = FALSE,
    ...
  )

  curve_params <- c("y0", "y1", "t1", "alpha", "shape")
  stan_unpack <-
    stan_fit$draws(variables = curve_params, format = "draws_array") |>
    draws_to_mcmc_list() |>
    ggmcmc::ggs()

  # ggmcmc::ggs() sets nBurnin = 0 because Stan's warmup draws are left out
  # of the draws object. Use nadapt, so users see the actual warmup count.
  mod_atts <- attributes(stan_unpack)
  mod_atts$nBurnin <- nadapt

  draws <- stan_unpack |>
    process_mcmc_output(longdata, stratum$strat_level)
  fit_res <- calc_fit_mod(
    modeled_dat = draws,
    original_data = stratum$original_data,
    strat = strat
  )

  list(
    draws = draws,
    mod_atts = mod_atts,
    fit_res = fit_res,
    stan_fit = stan_fit
  )
}
