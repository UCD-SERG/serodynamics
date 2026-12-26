test_that("params() returns the population-level curve parameters", {
  model <- serodynamics::nepal_sees_jags_output

  population <- params(model, param_source = "population")

  expected_columns <- c(
    "Chain", "Iteration", "Iso_type", "Stratification",
    "y0", "y1", "t1", "alpha", "shape"
  )
  columns <- names(population)
  expect_equal(columns, expected_columns)

  # One row per draw, antigen-isotype and stratum: 2 chains x 500 draws x 2
  # isotypes x 2 strata.
  rows <- nrow(population)
  expect_equal(rows, 4000L)

  # `y1 = y0 + exp(log(y1 - y0))` makes "the peak is above the baseline" true
  # by construction, so check instead that the back-transform reads the right
  # log-scale label for each column: a draw's values must match the
  # `population_params` attribute it was built from.
  pop_params <- attr(model, "population_params")
  first_draw <- pop_params |>
    dplyr::filter(
      .data$Population_Parameter == "mu.par",
      .data$Iso_type == "HlyE_IgA",
      .data$Stratification == "typhi",
      .data$Chain == 1,
      .data$Iteration == 1
    )
  logs <- stats::setNames(first_draw$value, first_draw$Parameter)

  first_row <- population |>
    dplyr::filter(
      .data$Iso_type == "HlyE_IgA",
      .data$Stratification == "typhi",
      .data$Chain == 1,
      .data$Iteration == 1
    )

  expected_y0 <- exp(logs[["log(y0)"]])
  expected_t1 <- exp(logs[["log(t1)"]])
  expected_alpha <- exp(logs[["log(alpha)"]])
  expect_equal(first_row$y0, expected_y0)
  expect_equal(first_row$t1, expected_t1)
  expect_equal(first_row$alpha, expected_alpha)

  # `y1` is a peak above the baseline, not the exponential of its own label.
  rise <- exp(logs[["log(y1 - y0)"]])
  expected_y1 <- expected_y0 + rise
  expect_equal(first_row$y1, expected_y1)

  # This fit uses power decay, so `shape` is `exp(log(shape - 1)) + 1`.
  excess_shape <- exp(logs[["log(shape - 1)"]])
  expected_shape <- excess_shape + 1
  expect_equal(first_row$shape, expected_shape)
  expect_gt(first_row$shape, 1)
})

test_that("params() names the arguments at fault for an absent subset", {
  model <- serodynamics::nepal_sees_jags_output

  # Both sources filter before reshaping, so a subset that matches nothing
  # would otherwise fail deep in the pivot rather than say what was asked for.
  absent_population <- function() {
    params(model, antigen_iso = "nope", param_source = "population")
  }
  absent_predictive <- function() {
    params(model, antigen_iso = "nope", param_source = "predictive")
  }
  absent_stratum <- function() {
    params(model, strat = "nope", param_source = "population")
  }

  # nolint start: nested_call_linter. expect_error() has to receive the call
  # unevaluated, so the call cannot be hoisted into a named result.
  expect_error(
    absent_population(),
    regexp = "antigen_iso",
    class = "rlang_error"
  )
  expect_error(
    absent_predictive(),
    regexp = "antigen_iso",
    class = "rlang_error"
  )
  expect_error(
    absent_stratum(),
    regexp = "strat",
    class = "rlang_error"
  )
  # nolint end
})

test_that("params() defaults to the predictive distribution", {
  model <- serodynamics::nepal_sees_jags_output

  predictive <- params(model)
  named <- params(model, param_source = "predictive")

  expect_equal(predictive, named)

  # Same columns in the same order as the population-level samples, although
  # the two sources build them differently.
  population <- params(model, param_source = "population")
  predictive_columns <- names(predictive)
  population_columns <- names(population)
  expect_equal(predictive_columns, population_columns)

  # The predictive samples are the `newperson` subject's draws, one row per
  # draw rather than one per draw and parameter.
  newperson <- dplyr::filter(model, .data$Subject == "newperson")
  parameters <- unique(newperson$Parameter)
  expected_rows <- nrow(newperson) / length(parameters)
  rows <- nrow(predictive)
  expect_equal(rows, expected_rows)
})

test_that("params() subsets by antigen-isotype and stratum", {
  model <- serodynamics::nepal_sees_jags_output

  subset <- params(model, antigen_iso = "HlyE_IgA", strat = "typhi")

  isotypes <- unique(subset$Iso_type)
  isotypes <- as.character(isotypes)
  expect_equal(isotypes, "HlyE_IgA")

  strata <- unique(subset$Stratification)
  strata <- as.character(strata)
  expect_equal(strata, "typhi")
})

test_that("params() says what to do when there are no population parameters", {
  model <- serodynamics::nepal_sees_jags_output
  attr(model, "population_params") <- NULL

  population <- function() {
    params(model, param_source = "population")
  }

  # nolint start: nested_call_linter. expect_error() has to receive the call
  # unevaluated, so the call cannot be hoisted into a named result.
  expect_error(
    population(),
    regexp = "population_params",
    class = "rlang_error"
  )
  # nolint end
})
