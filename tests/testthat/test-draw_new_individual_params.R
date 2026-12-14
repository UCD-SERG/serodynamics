# No JAGS fit is run here.
# Tests that check structure use the `population_params` attribute
# of the packaged `nepal_sees_jags_output`.
# Tests that need known values or malformed input build it by hand.
# Both run in seconds without `RUN_HEAVY_TESTS`.

# Parameter labels as produced by `unpack_jags()` for power decay.
# These are stated rather than derived from the package,
# so that a change to the parameter set fails the test
# instead of silently redefining what it checks.
power_par_names <- c(
  "log(y0)",
  "log(y1 - y0)",
  "log(t1)",
  "log(alpha)",
  "log(shape - 1)"
)

# Tridiagonal and diagonally dominant,
# so it is symmetric positive definite for any number of parameters.
build_example_precision <- function(par_names) {
  n_par <- length(par_names)
  precision <- diag(2, nrow = n_par)
  precision[abs(row(precision) - col(precision)) == 1] <- 0.5
  dimnames(precision) <- list(par_names, par_names)

  return(precision)
}

# Builds the layout `run_serodynamics()` attaches
# when `with_pop_params = TRUE`.
build_pop_params <- function(mu, # Named vector; names give the parameter order
                             prec, # Precision matrix in that same order
                             n_iter = 2L,
                             n_chain = 2L,
                             iso_types = "HlyE_IgA",
                             strata = "stratum 1") {
  par_names <- names(mu)

  # `unpack_jags()` pastes the two indices of `prec.par` into one label.
  label_grid <- outer(par_names, par_names, paste, sep = ", ")
  precision_labels <- as.vector(label_grid)
  mean_values <- unname(mu)
  precision_values <- as.vector(prec)

  mean_block <- tibble::tibble(
    Parameter = par_names,
    Population_Parameter = "mu.par",
    value = mean_values
  )

  precision_block <- tibble::tibble(
    Parameter = precision_labels,
    Population_Parameter = "prec.par",
    value = precision_values
  )

  iterations <- seq_len(n_iter)
  chains <- seq_len(n_chain)
  draw_keys <- tidyr::expand_grid(
    Iteration = iterations,
    Chain = chains,
    Iso_type = iso_types,
    Stratification = strata
  )

  param_block <- dplyr::bind_rows(mean_block, precision_block)
  pop_params <- tidyr::expand_grid(draw_keys, param_block)

  return(pop_params)
}

# Population parameters from the packaged example fit.
# Every test using it sets `n_draws`, so only a few draws are sampled.
nepal_pop_params <- attr(
  serodynamics::nepal_sees_jags_output,
  "population_params"
)

# Counted from the data rather than stated,
# so a regenerated example fit does not break these tests.
nepal_n_groups <-
  nepal_pop_params |>
  dplyr::distinct(Iso_type, Stratification) |>
  nrow()

test_that(
  desc = "draws have one row per parameter per posterior draw",
  code = {
    withr::local_seed(1)
    new_params <- draw_new_individual_params(nepal_pop_params, n_draws = 2L)

    n_rows <- nrow(new_params)
    n_par <- length(power_par_names)

    # Testing dimensions: two draws in each isotype and stratification group
    expect_equal(n_rows, nepal_n_groups * 2L * n_par)

    # Testing output columns
    output_cols <- names(new_params)
    expected_cols <- c(
      "Iteration", "Chain", "Iso_type", "Stratification",
      "Parameter", "value"
    )
    expect_setequal(output_cols, expected_cols)

    drawn_pars <- unique(new_params$Parameter)
    expect_setequal(drawn_pars, power_par_names)

    has_missing <- anyNA(new_params$value)
    expect_false(has_missing)
  }
)

test_that(
  desc = "parameter order follows mu.par rather than a fixed set",
  code = {
    # Exponential decay has no `shape`,
    # and this order is deliberately not the order used for power decay.
    par_names <- c("log(t1)", "log(y0)", "log(alpha)", "log(y1 - y0)")
    mean_values <- c(0.7, 1, -6.5, 4)
    par_means <- stats::setNames(mean_values, par_names)
    precision <- build_example_precision(par_names)
    pop_params <- build_pop_params(
      par_means,
      precision,
      n_iter = 1L,
      n_chain = 1L
    )

    withr::local_seed(1)
    new_params <- draw_new_individual_params(pop_params)

    expect_equal(new_params$Parameter, par_names)
  }
)

test_that(
  desc = "each posterior draw of each group is sampled separately",
  code = {
    withr::local_seed(1)
    new_params <- draw_new_individual_params(nepal_pop_params, n_draws = 2L)

    draw_keys <-
      new_params |>
      dplyr::distinct(Iteration, Chain, Iso_type, Stratification)

    n_keys <- nrow(draw_keys)
    n_rows <- nrow(new_params)
    n_par <- length(power_par_names)

    # Testing that isotype and stratification split the draws
    expect_gt(nepal_n_groups, 1L)
    expect_equal(n_keys, nepal_n_groups * 2L)
    expect_equal(n_rows, n_keys * n_par)

    # Testing that draws are independent rather than recycled across groups
    n_unique_values <- dplyr::n_distinct(new_params$value)
    expect_gt(n_unique_values, n_rows - 1L)
  }
)

test_that(
  desc = "n_draws limits how many posterior draws are used",
  code = {
    withr::local_seed(1)
    new_params <- draw_new_individual_params(nepal_pop_params, n_draws = 3L)

    n_rows <- nrow(new_params)
    n_par <- length(power_par_names)
    expect_equal(n_rows, nepal_n_groups * 3L * n_par)

    # Testing that draws are sampled rather than taken from the start,
    # which would keep only the first iterations of chain 1
    kept_chains <- dplyr::n_distinct(new_params$Chain)
    expect_gt(kept_chains, 1L)
  }
)

test_that(
  desc = "n_draws applies per stratification and is shared by isotypes",
  code = {
    withr::local_seed(1)
    new_params <- draw_new_individual_params(nepal_pop_params, n_draws = 2L)

    draws_per_group <-
      new_params |>
      dplyr::distinct(Iteration, Chain, Iso_type, Stratification) |>
      dplyr::count(Iso_type, Stratification)

    # Testing that every group keeps n_draws
    n_groups <- nrow(draws_per_group)
    expect_equal(n_groups, nepal_n_groups)

    all_two_draws <- all(draws_per_group$n == 2L)
    expect_true(all_two_draws)

    # Testing that every isotype in a stratification uses the same draws,
    # so a new individual's isotypes can be joined by draw
    isotypes_per_draw <-
      new_params |>
      dplyr::distinct(Iteration, Chain, Iso_type, Stratification) |>
      dplyr::count(Iteration, Chain, Stratification)
    n_isotypes <- dplyr::n_distinct(new_params$Iso_type)

    all_isotypes_shared <- all(isotypes_per_draw$n == n_isotypes)
    expect_true(all_isotypes_shared)
  }
)

test_that(
  desc = "an invalid n_draws is rejected",
  code = {
    draw_new_individual_params(nepal_pop_params, n_draws = -1) |>
      expect_error(class = "draw_new_individual_params_invalid_n_draws_error")

    draw_new_individual_params(nepal_pop_params, n_draws = Inf) |>
      expect_error(class = "draw_new_individual_params_invalid_n_draws_error")
  }
)

test_that(
  desc = "draws recover the population mean and covariance",
  code = {
    mean_values <- c(1, 4, 0.7, -6.5, -0.5)
    par_means <- stats::setNames(mean_values, power_par_names)
    precision <- build_example_precision(power_par_names)
    pop_params <- build_pop_params(
      par_means,
      precision,
      n_iter = 400L,
      n_chain = 1L
    )

    withr::local_seed(1)
    new_params <- draw_new_individual_params(pop_params)

    summaries <-
      new_params |>
      dplyr::summarise(
        mean = mean(value),
        sd = stats::sd(value),
        .by = "Parameter"
      )

    # Sampling from the precision matrix should reproduce its inverse
    expected_cov <- solve(precision)
    expected_var <- diag(expected_cov)
    expected_sd <- sqrt(expected_var) |> unname()

    # Tolerance is roughly six standard errors at 400 draws
    mean_error <- abs(summaries$mean - mean_values) |> max()
    sd_error <- abs(summaries$sd - expected_sd) |> max()
    expect_lt(mean_error, 0.25)
    expect_lt(sd_error, 0.25)

    # Testing that correlations between parameters are kept,
    # which the mean and SD checks above cannot detect.
    # Adjacent parameters correlate at about -0.26 here,
    # so a sampler that drew them independently would fail.
    id_cols <- c("Iteration", "Chain")
    draws_wide <-
      new_params |>
      tidyr::pivot_wider(
        id_cols = dplyr::all_of(id_cols),
        names_from = "Parameter",
        values_from = "value"
      )
    observed_cor <-
      draws_wide |>
      dplyr::select(dplyr::all_of(power_par_names)) |>
      as.matrix() |>
      stats::cor()
    expected_cor <- stats::cov2cor(expected_cov)

    # Tolerance is roughly three standard errors at 400 draws
    cor_error <- abs(observed_cor - expected_cor) |> max()
    expect_lt(cor_error, 0.15)
  }
)

test_that(
  desc = "missing columns are reported",
  code = {
    pop_params <-
      nepal_pop_params |>
      dplyr::select(-"Population_Parameter")

    draw_new_individual_params(pop_params, n_draws = 1L) |>
      expect_error(
        class = "draw_new_individual_params_missing_columns_error",
        regexp = "Population_Parameter"
      )
  }
)

test_that(
  desc = "a non-positive-definite precision matrix is rejected",
  code = {
    mean_values <- c(1, 4, 0.7, -6.5, -0.5)
    par_means <- stats::setNames(mean_values, power_par_names)
    precision <- build_example_precision(power_par_names)
    precision[1, 1] <- -1 # Breaks positive definiteness
    pop_params <- build_pop_params(
      par_means,
      precision,
      n_iter = 1L,
      n_chain = 1L
    )

    draw_new_individual_params(pop_params) |>
      expect_error(
        class = "draw_one_new_individual_not_positive_definite_error"
      )

    # Testing that an asymmetric matrix is rejected too
    asymmetric <- build_example_precision(power_par_names)
    asymmetric[1, 2] <- 0.9
    asymmetric_params <- build_pop_params(
      par_means,
      asymmetric,
      n_iter = 1L,
      n_chain = 1L
    )

    draw_new_individual_params(asymmetric_params) |>
      expect_error(
        class = "draw_one_new_individual_not_positive_definite_error",
        regexp = "symmetric"
      )
  }
)

test_that(
  desc = "rebuild_prec_matrix inverts the label encoding used by unpack_jags",
  code = {
    # Asymmetric on purpose, so swapped rows and columns would fail.
    # `rebuild_prec_matrix()` itself does not check symmetry.
    precision <- build_example_precision(power_par_names)
    precision[1, 2] <- 0.9
    n_par <- length(power_par_names)
    zero_means <- rep(0, n_par)
    par_means <- stats::setNames(zero_means, power_par_names)

    precision_rows <-
      build_pop_params(par_means, precision, n_iter = 1L, n_chain = 1L) |>
      dplyr::filter(Population_Parameter == "prec.par")

    rebuilt <- rebuild_prec_matrix(
      precision_rows,
      par_names = power_par_names
    )

    expect_equal(rebuilt, precision)
  }
)

test_that(
  desc = "rebuild_prec_matrix rejects malformed input",
  code = {
    precision <- build_example_precision(power_par_names)
    n_par <- length(power_par_names)
    zero_means <- rep(0, n_par)
    par_means <- stats::setNames(zero_means, power_par_names)

    precision_rows <-
      build_pop_params(par_means, precision, n_iter = 1L, n_chain = 1L) |>
      dplyr::filter(Population_Parameter == "prec.par")

    # Testing that a short matrix is caught
    short_rows <- dplyr::slice(precision_rows, -1)

    rebuild_prec_matrix(short_rows, par_names = power_par_names) |>
      expect_error(class = "rebuild_prec_matrix_wrong_count_error")

    # Testing that a label without the separator is caught
    unsplittable <- precision_rows
    unsplittable$Parameter[1] <- "log(y0)"

    rebuild_prec_matrix(unsplittable, par_names = power_par_names) |>
      expect_error(class = "rebuild_prec_matrix_malformed_label_error")

    # Testing that a label naming an unknown parameter is caught
    relabelled <- precision_rows
    relabelled$Parameter[1] <- "log(y0), log(not_a_parameter)"

    rebuild_prec_matrix(relabelled, par_names = power_par_names) |>
      expect_error(class = "rebuild_prec_matrix_unknown_parameter_error")

    # Testing that a repeated cell is caught even when the count is right
    repeated <- precision_rows
    repeated$Parameter[2] <- repeated$Parameter[1]

    rebuild_prec_matrix(repeated, par_names = power_par_names) |>
      expect_error(class = "rebuild_prec_matrix_repeated_cell_error")
  }
)
