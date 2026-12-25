# Helper functions for run_serodynamics().

# Fits the model to one stratum's data and returns the fit alongside the
# prepared inputs, which the postprocessing step needs to re-attach the
# subject and biomarker labels that JAGS discards.
fit_one_stratum <- function(dl_sub,
                            file_mod,
                            decay_type,
                            nchain,
                            nadapt,
                            nburn,
                            nmc,
                            niter,
                            with_pop_params,
                            ...) {
  longdata <- prep_data(dl_sub)
  priorspec <- prep_priors(
    max_antigens = longdata$n_antigen_isos,
    decay_type = decay_type,
    ...
  )

  # thinning needed to produce nmc samples from niter iterations
  nthin <- round(niter / nmc)

  jags_post <- runjags::run.jags(
    model = file_mod,
    data = c(longdata, priorspec),
    inits = initsfunction,
    method = "parallel",
    adapt = nadapt,
    burnin = nburn,
    thin = nthin,
    sample = nmc,
    n.chains = nchain,
    monitor = get_decay_monitors(decay_type, with_pop_params),
    summarise = FALSE
  )

  list(
    jags_post = jags_post,
    longdata = longdata,
    priorspec = priorspec
  )
}

# Turns one stratum's raw `runjags` output into the long-format draws that
# `run_serodynamics()` returns, re-attaching the biomarker and subject labels
# that JAGS drops, and returns the MCMC attributes alongside them.
postprocess_jags_fit <- function(jags_post,
                                 longdata,
                                 decay_type,
                                 with_pop_params,
                                 preclogy_per_iso) {
  jags_packed <- ggmcmc::ggs(jags_post[["mcmc"]])

  # Select necessary attributes by name for robustness across platforms
  mod_atts <- attributes(jags_packed)[
    c("nChains", "nParameters", "nIterations", "nBurnin", "nThin")
  ]

  # extracting antigen-iso combinations to correctly number
  # them by the order they are estimated by the program.
  iso_dat <- tibble::tibble(
    Iso_type = attr(longdata, "antigens"),
    Subnum = as.character(seq_along(attr(longdata, "antigens")))
  )

  jags_unpacked <- jags_packed |>
    unpack_jags() |>
    dplyr::left_join(
      iso_dat,
      by = "Subnum",
      relationship = "many-to-one"
    )

  # Optionally relabel prec.logy Parameter by isotype so that grouping by
  # Parameter in population_params distinguishes per-isotype precision.
  if (with_pop_params && preclogy_per_iso) {
    jags_unpacked <- relabel_preclogy_iso(jags_unpacked)
  }

  ids <- tibble::tibble(
    Subject_mcmc = as.character(attr(longdata, "ids")),
    Subject = as.character(seq_along(attr(longdata, "ids")))
  )

  jags_final <- jags_unpacked |>
    reconcile_subject_ids(ids) |>
    add_fixed_exponential_shape(decay_type)

  list(jags_final = jags_final, mod_atts = mod_atts)
}

# Attaches the attributes that make the returned draws an `sr_model` object:
# the MCMC bookkeeping, the priors and decay function used, the data the fit
# came from, and the optional population parameters and raw `runjags` output.
attach_sr_model_attributes <- function(jags_out,
                                       mod_atts,
                                       priorspec,
                                       decay_type,
                                       data,
                                       strat,
                                       population_params = NULL,
                                       jags_post = NULL) {
  jags_out <- jags_out[, c(
    "Iteration", "Chain", "Parameter", "Iso_type",
    "Stratification", "Subject", "value"
  )]
  jags_out <- rebuild_sr_model_attributes(jags_out, mod_atts)

  if (!is.null(population_params)) {
    jags_out <- jags_out |>
      structure(population_params = population_params)
  }

  # The stratification column, when there is one, is kept so that
  # `plot_residuals()` and friends can compute fitted values and residuals
  # from the draws, through `calc_fit_mod()`.
  original_data <- data |>
    dplyr::select(
      dplyr::all_of(attr(data, "id_var")),
      dplyr::all_of(attr(data, "biomarker_var")),
      dplyr::all_of(attr(data, "timeindays")),
      dplyr::all_of(attr(data, "value_var")),
      dplyr::any_of(if (is.na(strat)) NULL else strat)
    )

  jags_out <- jags_out |>
    structure(
      priors = attributes(priorspec)$used_priors,
      decay_type = decay_type,
      original_data = original_data,
      strat = strat
    )

  if (!is.null(jags_post)) {
    jags_out <- jags_out |>
      structure(jags.post = jags_post)
  }

  jags_out
}

# Splits off one stratum's rows, or returns the whole dataset when the fit is
# unstratified.
subset_stratum <- function(data, strat, stratum) {
  if (is.na(strat)) {
    return(data)
  }

  # `.env$stratum` is the argument, not a column of `data` that happens to
  # carry the same name; `filter()` would otherwise find the column first.
  data |>
    dplyr::filter(.data[[strat]] == .env$stratum)
}

# Pulls the population parameters out of the draws, returning them in the
# column order `run_serodynamics()` documents alongside the remaining draws.
split_population_params <- function(jags_out) {
  population_params <- prep_popparams(jags_out)[, c(
    "Iteration", "Chain", "Parameter", "Iso_type",
    "Stratification", "Population_Parameter", "value"
  )]

  list(
    population_params = population_params,
    jags_out = ex_popparams(jags_out)
  )
}
