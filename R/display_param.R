# The JAGS model names the exponent of the power-law decay `shape`
# (`inst/extdata/model.jags`), while the exported `curve_params` column, the
# package documentation, and the manuscript all call it `r`. The two names are
# the same parameter, so anything a reader sees says `r` and only the monitored
# node keeps the name `shape` (#293).
#
# Applied to the values of a `Parameter` column, or passed to a ggplot2 scale's
# `labels` argument, so that the data itself keeps the name `run_serodynamics()`
# returns.
display_param <- function(parameter) {
  dplyr::case_match(parameter, "shape" ~ "r", .default = parameter)
}

# The subject-level parameters, in the order the diagnostic plots show them.
# `plot_rhat()` and `plot_ess()` both order their y axis this way, so the
# vector lives here rather than in each of them.
subject_params <- function() {
  c("alpha", "shape", "t1", "y1", "y0")
}
