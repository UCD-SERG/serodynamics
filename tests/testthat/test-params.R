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

  # `y1` is the peak, so it is above the baseline it is built from.
  above_baseline <- population$y1 > population$y0
  above_baseline |>
    all() |>
    expect_true()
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
