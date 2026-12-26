test_that(
  desc = "`param_source = \"population\"` diagnoses the `mu.par` draws",
  code = {
    model <- serodynamics::nepal_sees_jags_output |>
      suppressWarnings()
    population_draws <- attr(model, "population_params") |>
      dplyr::filter(
        .data$Population_Parameter == "mu.par",
        .data$Iso_type == "HlyE_IgA",
        .data$Stratification == "typhi",
        .data$Parameter == "log(y0)"
      )

    traceplot <- plot_trace(
      model,
      iso = "HlyE_IgA",
      param = "y0",
      strat = "typhi",
      param_source = "population"
    ) |>
      expect_no_error()

    plotted <- ggplot2::layer_data(traceplot)
    expect_setequal(plotted$y, population_draws$value)

    # The population draws are already on the log scale, so the plot must not
    # log them a second time; the predictive draws are not.
    population_scale <- ggplot2::layer_scales(traceplot)$y
    population_transform <- population_scale$get_transformation()
    expect_equal(population_transform$name, "identity")
  }
)

test_that(
  desc = "the predictive draws keep their log axis",
  code = {
    model <- serodynamics::nepal_sees_jags_output |>
      suppressWarnings()

    traceplot <- plot_trace(
      model,
      iso = "HlyE_IgA",
      param = "y0",
      strat = "typhi"
    )

    predictive_scale <- ggplot2::layer_scales(traceplot)$y
    predictive_transform <- predictive_scale$get_transformation()
    expect_equal(predictive_transform$name, "log-10")
  }
)

test_that(
  desc = "every diagnostic plot accepts `param_source = \"population\"`",
  code = {
    model <- serodynamics::nepal_sees_jags_output |>
      suppressWarnings()
    population_args <- list(
      data = model,
      iso = "HlyE_IgA",
      strat = "typhi",
      param_source = "population"
    )

    density_plots <- do.call(plot_density, population_args)
    density_plot <- density_plots[["typhi"]][["HlyE_IgA"]]
    # `Parameter` already reads `log(y0)` and the values are already logged,
    # so the axis is labeled `value` rather than `log(value)`.
    expect_equal(density_plot$labels$x, "value")

    rhat_plot <- do.call(plot_rhat, population_args)
    ess_plot <- do.call(plot_ess, population_args)
    population_labels <- c(
      "log(alpha)", "log(shape - 1)", "log(t1)", "log(y1 - y0)", "log(y0)"
    )
    rhat_scale <- ggplot2::layer_scales(rhat_plot)$y
    ess_scale <- ggplot2::layer_scales(ess_plot)$y
    rhat_limits <- rhat_scale$get_limits()
    ess_limits <- ess_scale$get_limits()
    expect_equal(rhat_limits, population_labels)
    expect_equal(ess_limits, population_labels)
  }
)

test_that(
  desc = "the population diagnostics are computed from the `mu.par` draws",
  code = {
    # The labels alone would still pass if predictive draws were plotted under
    # population labels, so the statistics themselves are compared against
    # `ggmcmc` run on the stored attribute, independently of the plotting path.
    model <- serodynamics::nepal_sees_jags_output |>
      suppressWarnings()
    population_draws <- attr(model, "population_params") |>
      dplyr::filter(
        .data$Population_Parameter == "mu.par",
        .data$Iso_type == "HlyE_IgA",
        .data$Stratification == "typhi"
      ) |>
      dplyr::select("Iteration", "Chain", "Parameter", "value")

    parameters <- dplyr::n_distinct(population_draws$Parameter)
    attr(population_draws, "nChains") <- attr(model, "nChains")
    attr(population_draws, "nParameters") <- parameters
    attr(population_draws, "nIterations") <- attr(model, "nIterations")
    attr(population_draws, "nBurnin") <- attr(model, "nBurnin")
    attr(population_draws, "nThin") <- attr(model, "nThin")

    expected_rhat_plot <- ggmcmc::ggs_Rhat(population_draws)
    expected_ess_plot <- ggmcmc::ggs_effective(population_draws)
    expected_rhat <- expected_rhat_plot$data
    expected_ess <- expected_ess_plot$data

    population_args <- list(
      data = model,
      iso = "HlyE_IgA",
      strat = "typhi",
      param_source = "population"
    )
    rhat_plot <- do.call(plot_rhat, population_args)
    ess_plot <- do.call(plot_ess, population_args)
    plotted_rhat <- dplyr::arrange(rhat_plot$data, .data$Parameter)
    plotted_ess <- dplyr::arrange(ess_plot$data, .data$Parameter)
    expected_rhat <- dplyr::arrange(expected_rhat, .data$Parameter)
    expected_ess <- dplyr::arrange(expected_ess, .data$Parameter)

    expect_equal(plotted_rhat, expected_rhat, ignore_attr = TRUE)
    expect_equal(plotted_ess, expected_ess, ignore_attr = TRUE)
  }
)

test_that(
  desc = "a model fitted without population parameters says so",
  code = {
    model <- serodynamics::nepal_sees_jags_output |>
      suppressWarnings()
    attr(model, "population_params") <- NULL

    # The class alone matches any `cli_abort()`, so the message is pinned too.
    plot_trace(model, param_source = "population") |>
      expect_error(
        regexp = "does not have a population_params attribute",
        class = "rlang_error"
      )
  }
)

test_that(
  desc = "an unknown `param_source` is rejected",
  code = {
    model <- serodynamics::nepal_sees_jags_output |>
      suppressWarnings()

    plot_density(model, param_source = "hyperparameters") |>
      expect_error(
        regexp = "must be one of",
        class = "rlang_error"
      )
  }
)

test_that(
  desc = "parameter names are translated to the labels each source uses",
  code = {
    curve_params <- c("y0", "y1", "t1", "alpha", "shape")
    population_labels <- c(
      "log(y0)", "log(y1 - y0)", "log(t1)", "log(alpha)", "log(shape - 1)"
    )

    predictive_names <- diagnostic_param_labels(curve_params, "predictive")
    expect_equal(predictive_names, curve_params)

    translated_names <- diagnostic_param_labels(curve_params, "population")
    expect_equal(translated_names, population_labels)

    # A label that already names a population parameter is passed through, so
    # that either spelling works.
    passed_through <- diagnostic_param_labels("log(t1)", "population")
    expect_equal(passed_through, "log(t1)")
  }
)
