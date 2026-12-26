
#' @title Rhat Plot Diagnostics
#' @author Sam Schildhauer
#' @description
#'  plot_rhat() takes a [list] output from [serodynamics::run_serodynamics()]
#'  to produce dotplots of potential scale reduction factors (Rhat) for each
#'  chain run in the mcmc estimation. Rhat values analyze the spread of chains
#'  compared to pooled values with a goal of observing rhat < 1.10 for
#'  convergence. 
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
#' - `y0` = posterior estimate of baseline antibody concentration
#' - `y1` = posterior estimate of peak antibody concentration
#' - `t1` = posterior estimate of time to peak
#' - `shape` = posterior estimate of shape parameter
#' - `alpha` = posterior estimate of decay rate
#' @param strat Specify [character] string to produce plots of specific
#' stratification entered in quotes.
#' @inheritParams plot_trace
#' @return A [list] of [ggplot2::ggplot] objects producing dotplots with rhat
#' values for all the specified input.
#' @export
#' @example inst/examples/examples-plot_rhat.R

plot_rhat <- function(data,
                      iso = unique(data$Iso_type),
                      param = unique(data$Parameter),
                      strat = unique(data$Stratification),
                      param_source = "predictive") {

  attributes_jags <- data[["attributes"]]

  param_source <- match_param_source(param_source)
  param <- diagnostic_param_labels(param, param_source)
  draws <- prep_diagnostic_draws(data, param_source)
  # The predictive draws are on the response scale, which this plot diagnoses
  # on the log scale; the population draws are already logged.
  predictive <- param_source == "predictive"
  param_limits <- diagnostic_param_limits(param)

  rhat_strat_list <- list()
  for (i in strat) {

    visualize_jags_sub <- draws |>
      dplyr::filter(.data$Stratification == i)

    # Creating open list to store ggplots
    rhat_out <- list()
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
        dplyr::mutate(value = log_if_predictive(.data$value, predictive))
      # Assigning attributes, which are needed to run ggs_rhat
      attributes(visualize_jags_plot) <- c(attributes(visualize_jags_plot),
                                           attributes_jags)
      # Creating rhat dotplots
      rhatplot <- ggmcmc::ggs_Rhat(visualize_jags_plot) +
        ggplot2::theme_bw() +
        ggplot2::labs(title = "Rhat value",
                      subtitle = plot_title_fun(i, j),
                      x = "Rhat value") +
        ggplot2::scale_y_discrete(limits = param_limits)
      rhat_out[[j]] <- rhatplot
    }
    rhat_strat_list[[i]] <- rhat_out
  }
  #Printing only one plot if only one exists.
  if (sum(lengths(rhat_strat_list)) == 1) {
    rhat_strat_list <- rhat_strat_list[[1]][[iso]]
  } 
  rhat_strat_list
}
