test_that("only the shape parameter is renamed for display", {
  monitored <- c("y0", "y1", "t1", "alpha", "shape")
  displayed <- display_param(monitored)
  expected <- c("y0", "y1", "t1", "alpha", "r")

  expect_equal(displayed, expected)

  # Unknown values pass through, so a column that has already been renamed, or
  # that holds a population parameter, is not altered.
  others <- c("r", "prec.logy")
  passed_through <- display_param(others)
  expect_equal(passed_through, others)

  none <- character()
  empty <- display_param(none)
  expect_equal(empty, none)
})

test_that("the data keeps the name the model monitors", {
  # `display_param()` is for labels only: `run_serodynamics()` returns, and the
  # plots' `param` argument accepts, the monitored name `shape`.
  parameters <- nepal_sees_jags_output$Parameter

  expect_true("shape" %in% parameters)
  expect_false("r" %in% parameters)
})

test_that("the diagnostic plots label the shape parameter r", {
  skip_if(getRversion() < "4.4.1") # 4.3.3 had issues

  data <- suppressWarnings(serodynamics::nepal_sees_jags_output)
  expected_order <- c("alpha", "r", "t1", "y1", "y0")
  expected_strip <- "iso = HlyE_IgA, parameter = r, strat = typhi"

  # These functions return a bare plot or a list of lists of plots, depending
  # on how many combinations the arguments select.
  first_plot <- function(x) {
    not_a_plot <- !inherits(x, "ggplot")
    while (not_a_plot) {
      x <- x[[1]]
      not_a_plot <- !inherits(x, "ggplot")
    }
    x
  }

  y_labels <- function(plot) {
    build <- plot |>
      first_plot() |>
      ggplot2::ggplot_build()
    build$layout$panel_params[[1]]$y$get_labels()
  }

  strip_labels <- function(plot) {
    first <- first_plot(plot)
    labels <- first$data$Parameter
    unique(labels)
  }

  rhat <- plot_rhat(data, iso = "HlyE_IgA", strat = "typhi")
  rhat_labels <- y_labels(rhat)
  expect_equal(rhat_labels, expected_order)

  ess <- plot_ess(data, iso = "HlyE_IgA", strat = "typhi")
  ess_labels <- y_labels(ess)
  expect_equal(ess_labels, expected_order)

  # `plot_density()` and `plot_trace()` build their strip label by pasting the
  # parameter name, so the renaming shows up in the data they plot.
  density <- plot_density(
    data,
    iso = "HlyE_IgA", strat = "typhi", param = "shape"
  )
  density_strip <- strip_labels(density)
  expect_equal(density_strip, expected_strip)

  trace_plot <- plot_trace(
    data,
    iso = "HlyE_IgA", strat = "typhi", param = "shape"
  )
  trace_strip <- strip_labels(trace_plot)
  expect_equal(trace_strip, expected_strip)
})
