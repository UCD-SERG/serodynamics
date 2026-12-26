# Tests for Stan backend functions
# These tests validate prep_data_stan(), prep_priors_stan(), run_mod_stan()
# and sample_predictive_stan(). Helpers are in helper-stan.R.

test_that("prep_priors_stan results are consistent", {
  prep_priors_stan(max_antigens = 2) |>
    expect_snapshot_value(style = "deparse")
})

test_that("prep_priors_stan priors are modifiable", {
  mu_hyp_param <- c(1.0, 5.0, 0.0, -2.0, -3.0)
  prec_hyp_param <- c(0.01, 0.01, 0.01, 0.01, 0.01)
  omega_param <- c(1.0, 50.0, 1.0, 5.0, 1.0)
  prec_logy_hyp_param <- c(4.0, 1.0)
  prep_priors_stan(
    max_antigens = 2,
    mu_hyp_param = mu_hyp_param,
    prec_hyp_param = prec_hyp_param,
    omega_param = omega_param,
    wishdf_param = 15,
    prec_logy_hyp_param = prec_logy_hyp_param
  ) |>
    expect_snapshot_value(style = "deparse")
})

test_that("prep_priors_stan rejects priors that the model can't use", {
  zero_precision <- c(0, 1, 1, 1, 1)
  missing_omega <- c(1, NA, 1, 1, 1)
  prep_priors_stan(max_antigens = 2, prec_hyp_param = zero_precision) |>
    expect_error("prec_hyp_param.*finite positive", class = "rlang_error")
  prep_priors_stan(max_antigens = 2, omega_param = missing_omega) |>
    expect_error("omega_param.*finite positive", class = "rlang_error")
  prep_priors_stan(max_antigens = 2, wishdf_param = 4) |>
    expect_error("wishdf_param.*must be >= 5", class = "rlang_error")
  prep_priors_stan(max_antigens = 1.5) |>
    expect_error("positive integer", class = "rlang_error")
})

test_that("prep_data_stan validates NA values in input data", {
  case_data_with_na <- simulate_cases(seed = 1, n = 10)
  case_data_with_na$value[1] <- NA

  case_data_with_na |>
    prep_data_stan() |>
    suppressWarnings() |>
    expect_error("Stan data cannot contain NA values", class = "rlang_error")
})

test_that("prep_data_stan results are consistent", {
  prepped_data <- simulate_cases(seed = 1) |>
    prep_data_stan() |>
    suppressWarnings()

  # Check structure
  expected_names <- c(
    "nsubj", "n_antigen_isos", "n_params", "nsmpl",
    "max_nsmpl", "smpl_t", "logy"
  )
  expect_type(prepped_data, "list")
  expect_named(prepped_data, expected_names)

  # Check that data is padded (rectangular arrays)
  logy_dims <- c(prepped_data$nsubj, prepped_data$max_nsmpl, 1)
  smpl_t_dims <- c(prepped_data$nsubj, prepped_data$max_nsmpl)
  prepped_data$logy |>
    dim() |>
    expect_equal(logy_dims)
  prepped_data$smpl_t |>
    dim() |>
    expect_equal(smpl_t_dims)

  # Snapshot the structure
  prepped_data |> expect_snapshot_value(style = "serialize")
})

test_that("Stan data can't have gaps within a subject's observations", {
  times <- matrix(1, ncol = 3)
  logy_dims <- c(1, 3, 1)
  logy <- array(1, dim = logy_dims)
  jags_data <- list(nsubj = 1, n_antigen_isos = 1, nsmpl = 3)

  jags_data$smpl.t <- times
  jags_data$smpl.t[1, 2] <- NA
  jags_data |>
    pad_stan_times(max_nsmpl = 3) |>
    expect_error("NA values in time points", class = "rlang_error")

  jags_data$logy <- logy
  jags_data$logy[1, 2, 1] <- NA
  jags_data |>
    pad_stan_logy(max_nsmpl = 3) |>
    expect_error("NA values in antibody measurements", class = "rlang_error")
})

test_that("Stan data needs at least one observation", {
  check_any_observations(0) |>
    expect_error("No observations found", class = "rlang_error")
})

test_that("run_mod_stan errors when cmdstanr or CmdStan is not available", {
  case_data <- simulate_cases(seed = 1, n = 10)

  local_mocked_bindings(cmdstanr_is_installed = function() FALSE)
  case_data |>
    run_mod_stan() |>
    expect_error("cmdstanr.*is required", class = "rlang_error")

  local_mocked_bindings(
    cmdstanr_is_installed = function() TRUE,
    cmdstan_is_installed = function() FALSE
  )
  case_data |>
    run_mod_stan() |>
    expect_error("CmdStan is not installed", class = "rlang_error")
})

test_that("run_mod_stan checks its input before it samples", {
  local_mocked_bindings(check_stan_available = function() NULL)
  one_antigen <- simulate_cases(seed = 1, n = 5) |>
    dplyr::mutate(strat = "one antigen")
  antigen_isos <- c("HlyE_IgA", "HlyE_IgG")
  two_antigens <- simulate_cases(
    seed = 2,
    n = 5,
    antigen_isos = antigen_isos
  ) |>
    dplyr::mutate(strat = "two antigens")

  one_antigen |>
    run_mod_stan(nchain = 0) |>
    expect_error("nchain.*positive integer", class = "rlang_error")
  one_antigen |>
    run_mod_stan(strat = "missing_column") |>
    expect_error("not found in data", class = "rlang_error")
  one_antigen |>
    dplyr::mutate(strat = NA) |>
    run_mod_stan(strat = "strat") |>
    expect_error("contains NA values", class = "rlang_error")
  one_antigen |>
    dplyr::slice(0) |>
    run_mod_stan(strat = "strat") |>
    expect_error("Input data is empty", class = "rlang_error")
  one_antigen |>
    dplyr::bind_rows(two_antigens) |>
    run_mod_stan(strat = "strat") |>
    suppressWarnings() |>
    expect_error("Inconsistent antigen dimensions", class = "rlang_error")
})

test_that("stratification levels keep their type, except factors", {
  strat <- c(2, 1, 2)
  strat_factor <- factor(strat)
  dataset <- tibble::tibble(number = strat, label = strat_factor)
  number_levels <- c(2, 1)
  label_levels <- c("2", "1")
  dataset |>
    setup_stratification("number") |>
    expect_identical(number_levels)
  dataset |>
    setup_stratification("label") |>
    expect_identical(label_levels)
  dataset |>
    setup_stratification(NA) |>
    expect_identical("None")
})

test_that("factor ids and antigens become character in the output", {
  antigen <- factor("HlyE_IgA")
  subject <- factor("subject 1")
  draws <- tibble::tibble(
    Iteration = 1,
    Chain = 1,
    Parameter = "y0",
    Iso_type = antigen,
    Stratification = "None",
    Subject = subject,
    value = 1
  )
  no_attributes <- list()
  priorspec <- prep_priors_stan(max_antigens = 1)
  output <- draws |>
    format_model_output(
      mod_atts = no_attributes,
      priorspec = priorspec,
      fit_res = NULL
    )
  expect_identical(output$Iso_type, "HlyE_IgA")
  expect_identical(output$Subject, "subject 1")
})

test_that("run_mod_stan works with cmdstanr installed", {
  skip_if_no_cmdstan()
  case_data <- simulate_cases(seed = 1)
  withr::local_seed(1)
  results <- fit_small_stan_model(case_data)

  # Check output structure
  expected_names <- c(
    "Iteration", "Chain", "Parameter", "Iso_type",
    "Stratification", "Subject", "value"
  )
  curve_params <- c("alpha", "shape", "t1", "y0", "y1")
  expect_s3_class(results, "sr_model")
  expect_s3_class(results, "tbl_df")
  expect_named(results, expected_names)
  expect_setequal(results$Parameter, curve_params)
  expect_setequal(results$Subject, case_data$id)

  # Every subject has 5 parameters, 2 chains and 10 iterations
  n_subjects <- dplyr::n_distinct(case_data$id)
  n_rows <- nrow(results)
  expect_equal(n_rows, n_subjects * 5 * 2 * 10)

  # Check attributes
  attrs <- attributes(results)
  default_priors <- prep_priors_stan(max_antigens = 1)
  used_priors <- attributes(default_priors)$used_priors
  expect_equal(attrs$nChains, 2)
  expect_equal(attrs$nIterations, 10)
  expect_equal(attrs$nBurnin, 100)
  expect_equal(attrs$antigens, "HlyE_IgA")
  expect_equal(attrs$priors, used_priors)
  expect_null(attrs$stan.fit)

  # Every observation has a fitted value
  fit_res <- attrs$fitted_residuals
  n_fitted <- nrow(fit_res)
  n_observations <- nrow(case_data)
  expect_equal(n_fitted, n_observations)
  fit_res$fitted |>
    anyNA() |>
    expect_false()
})

test_that("run_mod_stan works with stratification", {
  skip_if_no_cmdstan()
  strat1 <- simulate_cases(seed = 1) |>
    dplyr::mutate(strat = "stratum 1")
  strat2 <- simulate_cases(seed = 2) |>
    dplyr::mutate(strat = "stratum 2")
  dataset <- dplyr::bind_rows(strat1, strat2)
  withr::local_seed(1)
  results <- dataset |> fit_small_stan_model(strat = "strat")

  # Both strata have results
  strata <- c("stratum 1", "stratum 2")
  expect_setequal(results$Stratification, strata)

  # Observations are matched within their own stratum
  fit_res <- attributes(results)$fitted_residuals
  expect_setequal(fit_res$Stratification, strata)
  fit_res$fitted |>
    anyNA() |>
    expect_false()
})

test_that("sample_predictive_stan works with multiple antigens", {
  skip_if_no_cmdstan()
  # Two antigens test parameter extraction for each antigen
  antigen_isos <- c("HlyE_IgA", "HlyE_IgG")
  case_data <- simulate_cases(seed = 2, n = 15, antigen_isos = antigen_isos)
  withr::local_seed(1)
  model_output <- case_data |> fit_small_stan_model(with_post = TRUE)

  time_points <- c(10, 50)
  predictions <- model_output |>
    sample_predictive_stan(time_points = time_points, n_samples = 8)

  # Check structure
  expected_names <- c("samples", "time_points", "summary")
  expected_dims <- c(8, 2, 2)
  expect_s3_class(predictions, "posterior_predictive_stan")
  expect_named(predictions, expected_names)
  predictions$samples |>
    dim() |>
    expect_equal(expected_dims)
  expect_equal(predictions$time_points, time_points)
  expect_named(predictions$summary, antigen_isos)

  # Check that each antigen has summary stats for each time point
  summary_columns <- c("time_point", "mean", "median", "lower_95", "upper_95")
  for (summary_df in predictions$summary) {
    expect_s3_class(summary_df, "data.frame")
    expect_named(summary_df, summary_columns)
    expect_equal(summary_df$time_point, time_points)
  }
})

test_that("predictions follow the population curve", {
  log_params <- c(0.5, 4, 1, -4, -1)
  time_points <- c(0, 1, 30, 200)
  predictions <- log_params |>
    fake_stan_output() |>
    sample_predictive_stan(time_points = time_points)

  natural <- exp(log_params)
  curve <- ab(
    t = time_points,
    y0 = natural[1],
    y1 = natural[1] + natural[2],
    t1 = natural[3],
    alpha = natural[4],
    shape = natural[5] + 1
  )
  summary_df <- predictions$summary$HlyE_IgA
  expect_equal(summary_df$mean, curve, tolerance = 1e-4)
  expect_equal(summary_df$median, curve, tolerance = 1e-4)
})

test_that("sample_predictive_stan works for one time point", {
  log_params <- c(0.5, 4, 1, -4, -1)
  predictions <- log_params |>
    fake_stan_output() |>
    sample_predictive_stan(time_points = 5)
  predictions$summary$HlyE_IgA |>
    nrow() |>
    expect_equal(1)
})

test_that("sample_predictive_stan uses the number of draws asked for", {
  log_params <- c(0.5, 4, 1, -4, -1)
  model_output <- fake_stan_output(log_params, n_draws = 6)
  some_dims <- c(4, 3, 1)
  all_dims <- c(6, 3, 1)

  some <- model_output |> sample_predictive_stan(n_samples = 4)
  some$samples |>
    dim() |>
    expect_equal(some_dims)

  model_output |>
    sample_predictive_stan(n_samples = 7) |>
    expect_warning("only 6 available", class = "rlang_warning")
  all_draws <- model_output |>
    sample_predictive_stan(n_samples = 7) |>
    suppressWarnings()
  all_draws$samples |>
    dim() |>
    expect_equal(all_dims)
})

test_that("sample_predictive_stan errors on input it can't use", {
  not_a_model <- list()
  no_posterior <- structure(not_a_model, class = "sr_model")
  no_antigens <- structure(no_posterior, stan.fit = not_a_model)

  not_a_model |>
    sample_predictive_stan() |>
    expect_error("must be output from", class = "rlang_error")
  no_posterior |>
    sample_predictive_stan() |>
    expect_error("Posterior samples not found", class = "rlang_error")
  no_antigens |>
    sample_predictive_stan() |>
    expect_error("Antigens attribute not found", class = "rlang_error")
})
