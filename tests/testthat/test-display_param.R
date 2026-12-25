test_that("only the shape parameter is renamed for display", {
  expect_equal(
    display_param(c("y0", "y1", "t1", "alpha", "shape")),
    c("y0", "y1", "t1", "alpha", "r")
  )

  # Unknown values pass through, so a column that has already been renamed, or
  # that holds a population parameter, is not altered.
  expect_equal(display_param(c("r", "prec.logy")), c("r", "prec.logy"))
  expect_equal(display_param(character()), character())
})

test_that("the data keeps the name the model monitors", {
  # `display_param()` is for labels only: `run_serodynamics()` returns, and the
  # plots' `param` argument accepts, the monitored name `shape`.
  expect_true("shape" %in% nepal_sees_jags_output$Parameter)
  expect_false("r" %in% nepal_sees_jags_output$Parameter)
})

test_that("the diagnostic plots label the shape parameter r", {
  skip_if(getRversion() < "4.4.1") # 4.3.3 had issues

  data <- suppressWarnings(serodynamics::nepal_sees_jags_output)

  # These functions return a bare plot or a list of lists of plots, depending
  # on how many combinations the arguments select.
  first_plot <- function(x) {
    while (!inherits(x, "ggplot")) {
      x <- x[[1]]
    }
    x
  }

  y_labels <- function(plot) {
    build <- ggplot2::ggplot_build(first_plot(plot))
    build$layout$panel_params[[1]]$y$get_labels()
  }

  rhat <- plot_rhat(data, iso = "HlyE_IgA", strat = "typhi")
  expect_equal(y_labels(rhat), c("alpha", "r", "t1", "y1", "y0"))

  ess <- plot_ess(data, iso = "HlyE_IgA", strat = "typhi")
  expect_equal(y_labels(ess), c("alpha", "r", "t1", "y1", "y0"))

  # `plot_density()` and `plot_trace()` build their strip label by pasting the
  # parameter name, so the renaming shows up in the data they plot.
  density <- plot_density(
    data,
    iso = "HlyE_IgA", strat = "typhi", param = "shape"
  )
  expect_equal(
    unique(first_plot(density)$data$Parameter),
    "iso = HlyE_IgA, parameter = r, strat = typhi"
  )

  trace_plot <- plot_trace(
    data,
    iso = "HlyE_IgA", strat = "typhi", param = "shape"
  )
  expect_equal(
    unique(first_plot(trace_plot)$data$Parameter),
    "iso = HlyE_IgA, parameter = r, strat = typhi"
  )
})
