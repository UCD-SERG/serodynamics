# Minimal stand-ins for the pieces `run_serodynamics()` hands the helper, so
# that the attribute bookkeeping can be tested without a JAGS fit.
fake_draws <- function() {
  tibble::tibble(
    Iteration = 1L,
    Chain = 1L,
    Parameter = "y0",
    Iso_type = "HlyE_IgA",
    Stratification = "typhi",
    Subject = "sees_npl_1",
    value = 1,
    # Left over from the reshaping, and dropped by the helper.
    .is_population_parameter = FALSE
  )
}

fake_mod_atts <- function() {
  list(
    nChains = 2L,
    nParameters = 5L,
    nIterations = 100L,
    nBurnin = 10L,
    nThin = 2L
  )
}

fake_data <- function(strat_column = TRUE) {
  data <- tibble::tibble(
    id = "sees_npl_1",
    antigen_iso = "HlyE_IgA",
    timeindays = 10,
    value = 1,
    catchment = "typhi"
  )
  attr(data, "id_var") <- "id"
  attr(data, "biomarker_var") <- "antigen_iso"
  attr(data, "timeindays") <- "timeindays"
  attr(data, "value_var") <- "value"
  keep_strat <- strat_column
  if (keep_strat) {
    return(data)
  }
  dplyr::select(data, -"catchment")
}

fake_priorspec <- function() {
  priorspec <- list()
  attr(priorspec, "used_priors") <- "fake priors"
  priorspec
}

test_that("attach_sr_model_attributes() builds an sr_model with its metadata", {
  draws <- fake_draws()
  mod_atts <- fake_mod_atts()
  priorspec <- fake_priorspec()
  data <- fake_data()

  attached <- attach_sr_model_attributes(
    jags_out = draws,
    mod_atts = mod_atts,
    priorspec = priorspec,
    decay_type = "power",
    data = data,
    strat = "catchment"
  )

  expect_s3_class(attached, "sr_model")

  # The draw columns are fixed, so the reshaping leftovers do not reach callers.
  expected_columns <- c(
    "Iteration", "Chain", "Parameter", "Iso_type",
    "Stratification", "Subject", "value"
  )
  attached_columns <- names(attached)
  expect_identical(attached_columns, expected_columns)

  # The MCMC bookkeeping comes from `mod_atts`, not from whatever dplyr
  # carried along, and `print()` and `summary()` read it from here.
  chains <- attr(attached, "nChains")
  burnin <- attr(attached, "nBurnin")
  thin <- attr(attached, "nThin")
  priors <- attr(attached, "priors")
  decay <- attr(attached, "decay_type")
  strat <- attr(attached, "strat")
  expect_identical(chains, 2L)
  expect_identical(burnin, 10L)
  expect_identical(thin, 2L)
  expect_identical(priors, "fake priors")
  expect_identical(decay, "power")
  expect_identical(strat, "catchment")

  # The stratification column is kept, because `calc_fit_mod()` needs it.
  original_data <- attr(attached, "original_data")
  original_columns <- names(original_data)
  expected_original <- c(
    "id", "antigen_iso", "timeindays", "value", "catchment"
  )
  expect_identical(original_columns, expected_original)

  # Neither optional attribute was passed, so neither is attached.
  attached_population <- attr(attached, "population_params")
  attached_post <- attr(attached, "jags.post")
  expect_null(attached_population)
  expect_null(attached_post)
})

test_that("an unstratified fit keeps no stratification column", {
  draws <- fake_draws()
  mod_atts <- fake_mod_atts()
  priorspec <- fake_priorspec()
  data <- fake_data(strat_column = FALSE)

  attached <- attach_sr_model_attributes(
    jags_out = draws,
    mod_atts = mod_atts,
    priorspec = priorspec,
    decay_type = "exponential",
    data = data,
    strat = NA
  )

  original_data <- attr(attached, "original_data")
  original_columns <- names(original_data)
  expected_original <- c("id", "antigen_iso", "timeindays", "value")
  expect_identical(original_columns, expected_original)

  strat <- attr(attached, "strat")
  strat_is_missing <- is.na(strat)
  expect_true(strat_is_missing)
})

test_that("attach_sr_model_attributes() attaches the optional extras", {
  draws <- fake_draws()
  mod_atts <- fake_mod_atts()
  priorspec <- fake_priorspec()
  data <- fake_data()
  population_params <- tibble::tibble(Population_Parameter = "log(y0)")
  jags_post <- list(fake = TRUE)

  attached <- attach_sr_model_attributes(
    jags_out = draws,
    mod_atts = mod_atts,
    priorspec = priorspec,
    decay_type = "power",
    data = data,
    strat = "catchment",
    population_params = population_params,
    jags_post = jags_post
  )

  attached_population <- attr(attached, "population_params")
  attached_post <- attr(attached, "jags.post")
  expect_identical(attached_population, population_params)
  expect_identical(attached_post, jags_post)
})
