test_that(
  desc = "ggmcmc plots accept ggplot2 layers added with `+`",
  code = {
    # The snapshot tests for these functions skip older versions of R,
    # so this test runs on every supported version (#315).
    data <- serodynamics::nepal_sees_jags_output |>
      suppressWarnings()

    plot_functions <- list(
      plot_density = plot_density,
      plot_ess = plot_ess,
      plot_rhat = plot_rhat,
      plot_trace = plot_trace
    )

    for (function_name in names(plot_functions)) {
      plot_function <- plot_functions[[function_name]]
      results <- plot_function(data, strat = "typhi")
      result <- results$typhi$HlyE_IgA + ggplot2::labs(title = "added title")

      expect_s3_class(result, "ggplot")
      expect_identical(result$labels$title, "added title", info = function_name)
      ggplot2::ggplot_build(result) |>
        suppressMessages() |>
        expect_no_error()
    }
  }
)
