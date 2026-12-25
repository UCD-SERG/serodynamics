
#' @title Trace Plot Diagnostics
#' @author Sam Schildhauer
#' @description
#'  plot_trace() takes a [list] output from [serodynamics::run_serodynamics()]
#'  to create trace plots for each chain run in the mcmc estimation.
#'  Defaults will produce every combination of antigen/antibody, parameters,
#'  and stratifications, unless otherwise specified.
#'  Antigen/antibody combinations and stratifications will vary by analysis.
#'  The antibody dynamic curve includes the following parameters:
#'  - y0 = baseline antibody concentration
#'  - y1 = peak antibody concentration
#'  - t1 = time to peak
#'  - shape = shape parameter
#'  - alpha = decay rate
#' @param data A [list] outputted from [run_serodynamics()].
#' @param iso Specify [character] string to produce plots of only a
#' specific antigen/antibody combination, entered with quotes. Default outputs
#' all antigen/antibody combinations.
#' @param param Specify [character] string to produce plots of only a
#' specific parameter, entered with quotes. Options include:
#' - `alpha` = posterior estimate of decay rate
#' - `shape` = posterior estimate of shape parameter
#' - `t1` = posterior estimate of time to peak
#' - `y0` = posterior estimate of baseline antibody concentration
#' - `y1` = posterior estimate of peak antibody concentration
#' @param strat Specify [character] string to produce plots of specific
#' stratification entered in quotes.
#' @param param_source [character]; which posterior draws to diagnose:
#'
#' - `"predictive"` (default): the predictive distribution for a new
#'   individual, which is the `"newperson"` subject in the draws. These are
#'   reported on the antibody response curve's own scale.
#' - `"population"`: the population-level `mu.par` draws, which requires the
#'   model to have been fitted with
#'   `run_serodynamics(..., with_pop_params = TRUE)`. These are reported on
#'   the scale the model samples them on, so `param = "y1"` is labeled
#'   `log(y1 - y0)` and the values can be negative.
#' @return A [list] of [ggplot2::ggplot] objects producing trace
#' plots for all the specified input.
#' @export
#' @example inst/examples/examples-plot_trace.R

plot_trace <- function(data,
                       iso = unique(data$Iso_type),
                       param = unique(data$Parameter),
                       strat = unique(data$Stratification),
                       param_source = "predictive") {

  attributes_jags <- data[["attributes"]]

  param_source <- match_param_source(param_source)
  param <- diagnostic_param_labels(param, param_source)
  draws <- prep_diagnostic_draws(data, param_source)
  # The predictive draws are on the response scale, where a log axis reads
  # better; the population draws are already logged, and can be negative.
  predictive <- param_source == "predictive"
  y_transform <- if (predictive) "log10" else "identity"
  y_labels <- scales::label_comma()

  trace_strat_list <- list()
  for (i in strat) {

    visualize_jags_sub <- draws |>
      dplyr::filter(.data$Stratification == i)

    # Creating open list to store ggplots
    trace_out <- list()
    # Looping through the isos
    for (j in iso) {
      visualize_jags_plot <- visualize_jags_sub |>
        dplyr::filter(.data$Iso_type == j)

      # Will not loop through parameters, as we may want each to show on the
      # same plot by default.
      visualize_jags_plot <- visualize_jags_plot |>
        dplyr::filter(.data$Parameter %in% param)

      visualize_jags_plot <- visualize_jags_plot |>
        # Changing parameter name to reflect the input
        dplyr::mutate(Parameter = paste0("iso = ", j, ", parameter = ",
                                         .data$Parameter, ", strat = ",
                                         i))
      # Assigning attributes, which are needed to run ggs_density
      attributes(visualize_jags_plot) <- c(attributes(visualize_jags_plot),
                                           attributes_jags)
      # Creating density plot
      traceplot <- ggmcmc::ggs_traceplot(visualize_jags_plot) +
        ggplot2::theme_bw() +
        ggplot2::labs(x = "iterations", y = "parameter value") +
        ggplot2::theme(legend.position = "bottom") +
        ggplot2::scale_y_continuous(
          transform = y_transform,
          labels = y_labels
        )
      trace_out[[j]] <- traceplot
    }
    trace_strat_list[[i]] <- trace_out
  }
  #Printing only one plot if only one exists.
  n_plots <- trace_strat_list |> lengths() |> sum()
  single_plot <- n_plots == 1
  if (single_plot) {
    trace_strat_list <- trace_strat_list[[1]][[iso]]
  } 
  trace_strat_list
}
