test_that(
  desc = "plot_predicted_curve() works with run_serodynamics output and
  on-the-fly dataset",
  code = {
    skip_on_cran()
    skip_if_not(
      Sys.getenv("RUN_HEAVY_TESTS") == "true",
      message = "Skipping heavy test unless RUN_HEAVY_TESTS=true"
    )
    skip_if_not_installed("vdiffr")
    skip_if(getRversion() < "4.4.1")

    # Use the pre-computed package data instead of a fixture
    sr_model <- serodynamics::nepal_sees_jags_output

    # 5a. Plot (linear axes) with both model curves + observed points
    plot1 <- plot_predicted_curve(
      model              = sr_model,
      ids                = "sees_npl_128",
      antigen_iso        = "HlyE_IgA",
      dataset            = serodynamics::nepal_sees,
      show_quantiles     = TRUE,
      log_y              = FALSE,
      log_x              = FALSE,
      show_all_curves    = TRUE
    )
    vdiffr::expect_doppelganger("predicted_curve_linear", plot1)

    # 5b. Plot (log10 axes) with both model curves + observed points
    plot2 <- plot_predicted_curve(
      model              = sr_model,
      ids                = "sees_npl_128",
      antigen_iso        = "HlyE_IgA",
      dataset            = serodynamics::nepal_sees,
      show_quantiles     = TRUE,
      log_y              = TRUE,
      log_x              = FALSE,
      show_all_curves    = TRUE
    )
    vdiffr::expect_doppelganger("predicted_curve_log", plot2)

    # 5c. Plot with log10 x-axis
    plot3 <- plot_predicted_curve(
      model              = sr_model,
      ids                = "sees_npl_128",
      antigen_iso        = "HlyE_IgA",
      dataset            = serodynamics::nepal_sees,
      show_quantiles     = TRUE,
      log_y              = FALSE,
      log_x              = TRUE,
      show_all_curves    = TRUE
    )
    vdiffr::expect_doppelganger("predicted_curve_logx", plot3)

    # 5d. Plot with custom x-axis limits
    plot4 <- plot_predicted_curve(
      model              = sr_model,
      ids                = "sees_npl_128",
      antigen_iso        = "HlyE_IgA",
      dataset            = serodynamics::nepal_sees,
      log_y              = FALSE,
      log_x              = FALSE,
      show_all_curves    = TRUE,
      xlim               = c(0, 500)
    )
    vdiffr::expect_doppelganger("predicted_curve_xlim", plot4)

    # Confirm that exponential models use exponential decay downstream.
    exp_model <- tibble::tibble(
      Chain = 1L,
      Iteration = 1L,
      Iso_type = "test",
      Parameter = c("y0", "y1", "t1", "alpha", "shape"),
      value = c(1, 10, 5, 0.1, 1),
      Subject = "subject-1",
      Stratification = "None"
    )
    attr(exp_model, "decay_type") <- "exponential"

    exp_plot <- plot_predicted_curve(
      model = exp_model,
      ids = "subject-1",
      antigen_iso = "test",
      show_quantiles = FALSE,
      show_all_curves = TRUE,
      facet_by_id = FALSE,
      # This checks the curve's values, and `layer_data()` reports them as the
      # scale transformed them, so the comparison needs the untransformed axis.
      log_y = FALSE
    )

    exp_curve_data <- suppressWarnings(
      ggplot2::layer_data(exp_plot, 1)
    )
    expected <- ab(
      t = 10,
      y0 = 1,
      y1 = 10,
      t1 = 5,
      alpha = 0.1,
      shape = 1,
      decay_type = "exponential"
    )

    expect_equal(
      exp_curve_data$y[exp_curve_data$x == 10],
      expected
    )
  }
)

# Test cases using the helper
testthat::test_that(
  "plot_predicted_curve() works with 2 IDs (faceting, original legend)",
  {
    skip_on_cran()
    skip_if_not(
      Sys.getenv("RUN_HEAVY_TESTS") == "true",
      message = "Skipping heavy JAGS test unless RUN_HEAVY_TESTS=true"
    )
    skip_if_not_installed("vdiffr")
    plot_multi <- plot_predicted_curve(
      model           = serodynamics::nepal_sees_jags_output,
      ids             = c("sees_npl_128", "sees_npl_131"),
      antigen_iso     = "HlyE_IgA",
      dataset         = serodynamics::nepal_sees,
      show_all_curves = TRUE,
      log_y           = FALSE,
      facet_by_id     = TRUE
    )
    vdiffr::expect_doppelganger("predicted-curve-multi-id-2", plot_multi)
  }
)

testthat::test_that(
  "plot_predicted_curve() works with 3 IDs (faceting, log_y)",
  {
    skip_on_cran()
    skip_if_not(
      Sys.getenv("RUN_HEAVY_TESTS") == "true",
      message = "Skipping heavy JAGS test unless RUN_HEAVY_TESTS=true"
    )
    skip_if_not_installed("vdiffr")
    plot_multi <- plot_predicted_curve(
      model           = serodynamics::nepal_sees_jags_output,
      ids             = c("sees_npl_2", "sees_npl_128", "sees_npl_131"),
      antigen_iso     = "HlyE_IgA",
      dataset         = serodynamics::nepal_sees,
      show_all_curves = TRUE,
      log_y           = TRUE,
      facet_by_id     = TRUE
    )
    vdiffr::expect_doppelganger("predicted-curve-multi-id-3", plot_multi)
  }
)

testthat::test_that(
  "plot_predicted_curve() works with 4 IDs (faceting, log_y)",
  {
    skip_on_cran()
    skip_if_not(
      Sys.getenv("RUN_HEAVY_TESTS") == "true",
      message = "Skipping heavy JAGS test unless RUN_HEAVY_TESTS=true"
    )
    skip_if_not_installed("vdiffr")
    plot_multi <- plot_predicted_curve(
      model           = serodynamics::nepal_sees_jags_output,
      ids             = c("sees_npl_2", "sees_npl_133", "sees_npl_128",
                          "sees_npl_131"),
      antigen_iso     = "HlyE_IgA",
      dataset         = serodynamics::nepal_sees,
      show_all_curves = TRUE,
      log_y           = TRUE,
      facet_by_id     = TRUE
    )
    vdiffr::expect_doppelganger("predicted-curve-multi-id-4", plot_multi)
  }
)

# One posterior draw for one subject, enough to build a plot without a fit.
one_draw_model <- function() {
  curve_params <- c("y0", "y1", "t1", "alpha", "shape")
  param_values <- c(1, 10, 5, 0.1, 1.5)
  one_draw <- tibble::tibble(
    Chain = 1L,
    Iteration = 1L,
    Iso_type = "test",
    Parameter = curve_params,
    value = param_values,
    Subject = "subject-1",
    Stratification = "None"
  )
  attr(one_draw, "decay_type") <- "power"
  one_draw
}

one_draw_plot_args <- function() {
  one_draw <- one_draw_model()
  list(
    model = one_draw,
    ids = "subject-1",
    antigen_iso = "test",
    show_quantiles = TRUE,
    show_all_curves = TRUE,
    facet_by_id = FALSE
  )
}

testthat::test_that(
  "plot_predicted_curve() puts the y-axis on the log scale by default",
  {
    skip_on_cran()
    plot_args <- one_draw_plot_args()
    linear_args <- plot_args
    linear_args$log_y <- FALSE

    default_plot <- do.call(plot_predicted_curve, plot_args)
    linear_plot <- do.call(plot_predicted_curve, linear_args)

    default_scales <- ggplot2::layer_scales(default_plot)
    linear_scales <- ggplot2::layer_scales(linear_plot)
    default_transformation <- default_scales$y$get_transformation()
    linear_transformation <- linear_scales$y$get_transformation()

    expect_equal(default_transformation$name, "log-10")
    expect_equal(linear_transformation$name, "identity")
    expect_equal(default_plot$labels$y, "ELISA units (log scale)")
    expect_equal(linear_plot$labels$y, "ELISA units")
  }
)

testthat::test_that(
  "plot_predicted_curve() accepts log_x without a lifecycle deprecation",
  {
    skip_on_cran()
    log_x_args <- one_draw_plot_args()
    log_x_args$log_x <- TRUE

    log_x_plot <- do.call(plot_predicted_curve, log_x_args)

    log_x_scales <- ggplot2::layer_scales(log_x_plot)
    x_transformation <- log_x_scales$x$get_transformation()

    # `scales::pseudo_log_trans()` names its transformation "pseudo_log".
    expect_equal(x_transformation$name, "pseudo_log")
  }
)
