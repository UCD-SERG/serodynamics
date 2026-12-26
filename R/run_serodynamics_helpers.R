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

  jags_data <- c(longdata, priorspec)
  monitors <- get_decay_monitors(decay_type, with_pop_params)

  jags_post <- runjags::run.jags(
    model = file_mod,
    data = jags_data,
    inits = initsfunction,
    method = "parallel",
    adapt = nadapt,
    burnin = nburn,
    thin = nthin,
    sample = nmc,
    n.chains = nchain,
    monitor = monitors,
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
  antigens <- attr(longdata, "antigens")
  antigen_numbers <- seq_along(antigens) |>
    as.character()
  iso_dat <- tibble::tibble(
    Iso_type = antigens,
    Subnum = antigen_numbers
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
  relabel_preclogy <- with_pop_params && preclogy_per_iso
  if (relabel_preclogy) {
    jags_unpacked <- relabel_preclogy_iso(jags_unpacked)
  }

  subject_ids <- attr(longdata, "ids") |>
    as.character()
  subject_numbers <- seq_along(subject_ids) |>
    as.character()
  ids <- tibble::tibble(
    Subject_mcmc = subject_ids,
    Subject = subject_numbers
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
  draw_columns <- c(
    "Iteration", "Chain", "Parameter", "Iso_type",
    "Stratification", "Subject", "value"
  )
  # Base `[` rather than dplyr::select(): this is the subsetting the refactor
  # preserves, and every attribute it leaves behind is rebuilt on the next
  # line.
  jags_out <- jags_out[, draw_columns] # nolint: base_subset_linter.
  jags_out <- rebuild_sr_model_attributes(jags_out, mod_atts)

  has_population_params <- !is.null(population_params)
  if (has_population_params) {
    jags_out <- jags_out |>
      structure(population_params = population_params)
  }

  # The stratification column, when there is one, is kept so that
  # `plot_residuals()` and friends can compute fitted values and residuals
  # from the draws, through `calc_fit_mod()`.
  unstratified <- is.na(strat)
  strat_column <- if (unstratified) NULL else strat
  id_var <- attr(data, "id_var")
  biomarker_var <- attr(data, "biomarker_var")
  time_var <- attr(data, "timeindays")
  value_var <- attr(data, "value_var")
  data_columns <- c(id_var, biomarker_var, time_var, value_var)
  original_data <- data |>
    dplyr::select(
      dplyr::all_of(data_columns),
      dplyr::any_of(strat_column)
    )

  used_priors <- attributes(priorspec)$used_priors
  jags_out <- jags_out |>
    structure(
      priors = used_priors,
      decay_type = decay_type,
      original_data = original_data,
      strat = strat
    )

  has_jags_post <- !is.null(jags_post)
  if (has_jags_post) {
    jags_out <- jags_out |>
      structure(jags.post = jags_post)
  }

  jags_out
}

# Splits off one stratum's rows, or returns the whole dataset when the fit is
# unstratified.
subset_stratum <- function(data, strat, stratum) {
  unstratified <- is.na(strat)
  if (unstratified) {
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
  population_columns <- c(
    "Iteration", "Chain", "Parameter", "Iso_type",
    "Stratification", "Population_Parameter", "value"
  )
  all_population_params <- prep_popparams(jags_out)
  # Base `[` for the same reason as in attach_sr_model_attributes().
  population_params <-
    all_population_params[, population_columns] # nolint: base_subset_linter.
  remaining_draws <- ex_popparams(jags_out)

  list(
    population_params = population_params,
    jags_out = remaining_draws
  )
}
