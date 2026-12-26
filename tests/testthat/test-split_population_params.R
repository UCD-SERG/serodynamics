test_that("split_population_params() separates the two kinds of draw", {
  parameters <- c("y0", "y1", "mu.par", "prec.par")
  subjects <- c("sees_npl_1", "sees_npl_1", "log(y0)", "log(y0)")
  is_population <- c(FALSE, FALSE, TRUE, TRUE)
  values <- c(1, 2, 3, 4)
  draws <- tibble::tibble(
    Iteration = 1L,
    Chain = 1L,
    Parameter = parameters,
    Iso_type = "HlyE_IgA",
    Stratification = "typhi",
    Subject = subjects,
    .is_population_parameter = is_population,
    value = values
  )

  split <- split_population_params(draws)
  population_params <- split$population_params
  remaining_draws <- split$jags_out

  # The population rows leave with `Subject` renamed, which is what makes
  # `population_params` readable as "which population parameter is this".
  expected_population_columns <- c(
    "Iteration", "Chain", "Parameter", "Iso_type",
    "Stratification", "Population_Parameter", "value"
  )
  population_columns <- names(population_params)
  expect_identical(population_columns, expected_population_columns)

  population_values <- population_params$value
  expected_population_values <- c(3, 4)
  expect_identical(population_values, expected_population_values)

  population_names <- population_params$Population_Parameter
  expected_population_names <- c("log(y0)", "log(y0)")
  expect_identical(population_names, expected_population_names)

  # The remaining draws keep every row that was not a population parameter,
  # and lose the flag that marked them.
  remaining_values <- remaining_draws$value
  expected_remaining_values <- c(1, 2)
  expect_identical(remaining_values, expected_remaining_values)

  remaining_columns <- names(remaining_draws)
  flag_remains <- ".is_population_parameter" %in% remaining_columns
  expect_false(flag_remains)
})

test_that("split_population_params() handles a fit with no subject draws", {
  draws <- tibble::tibble(
    Iteration = 1L,
    Chain = 1L,
    Parameter = "mu.par",
    Iso_type = "HlyE_IgA",
    Stratification = "typhi",
    Subject = "log(y0)",
    .is_population_parameter = TRUE,
    value = 3
  )

  split <- split_population_params(draws)

  population_rows <- nrow(split$population_params)
  remaining_rows <- nrow(split$jags_out)
  expect_identical(population_rows, 1L)
  expect_identical(remaining_rows, 0L)
})
