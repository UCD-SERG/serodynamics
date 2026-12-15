#' @title Create Prior Predictive Plot
#' @description
#' Creates prior predictive plots for a specified prior distribution before 
#' fitting a power-law decay model to observed data.
#' Prior preparation uses `decay_type = "power"` and `max_antigens = 1`,
#' so supply five values each for `mu_hyp_param`, `prec_hyp_param`,
#' and `omega_param`.
#' The function generates draws from the hierarchical prior distribution and
#' propagates these draws through the model to obtain distributions of the
#' predictive-level parameters. The resulting plots can be used to assess
#' whether the specified priors imply biologically or scientifically plausible
#' parameter values and model trajectories.
#' 
#' The population means on the transformed scale are drawn using
#' `mu_hyp_param` and `prec_hyp_param`.
#' The between-individual precision is drawn from the Wishart prior
#' specified by `omega_param` and `wishdf_param`.
#' The latent parameter vector \eqn{\mathrm{par}} is then drawn
#' from the corresponding multivariate normal distribution.
#'
#' The hierarchy can be summarized as:
#'
#' \deqn{
#' (\mu_{\mathrm{par}}, \mathrm{prec}_{\mathrm{par}}) \rightarrow
#' \mathrm{par} \rightarrow
#' (y_0, y_1, t_1, \alpha, r)
#' }
#'
#' where the transformed parameters are
#'
#' \deqn{
#' y_0 = \exp(\mathrm{par}_1)
#' }
#'
#' \deqn{
#' y_1 = y_0 + \exp(\mathrm{par}_2)
#' }
#'
#' \deqn{
#' t_1 = \exp(\mathrm{par}_3)
#' }
#'
#' \deqn{
#' \alpha = \exp(\mathrm{par}_4)
#' }
#'
#' \deqn{
#' r = 1 + \exp(\mathrm{par}_5).
#' }
#'
#' The exponential transformations ensure that \eqn{y_0}, \eqn{t_1}, and
#' \eqn{\alpha} are positive. Defining \eqn{y_1} relative to \eqn{y_0}
#' ensures that \eqn{y_1 > y_0}, while the transformation of \eqn{r}
#' ensures that \eqn{r > 1}. 
#'
#' Depending on the requested output, `prior_predict()` displays either the
#' distributions of these prior predictive parameter draws as density plots
#' or the model trajectories implied by the draws. Density plots show the
#' range of transformed parameter values supported by the prior specification. 
#' Trajectory plots show how uncertainty in the prior distributions 
#' affect the model's predicted seroresponse.
#' 
#' @inheritDotParams prep_priors -max_antigens -decay_type
#' @param noise Logical. If `TRUE`, simulate observations by
#'   adding independent Normal observation error on the log
#'   antibody scale. If `FALSE` (default), plot the latent
#'   antibody trajectories without observation error.
#' @param n Number of prior draws. Default is 1000.
#' @param type Character string specifying the output visualization.
#'   `"curves"` plots prior-predictive antibody trajectories and `"density"`
#'   plots marginal parameter densities.
#' @param time Numeric vector giving times at which prior-predictive antibody
#'   trajectories should be evaluated. Defaults to 200 equally spaced points
#'   between 0 and 200.
#' @param log_y Logical. If `TRUE`, prior predictive antibody curves are
#'   displayed on a log10 y-axis. Only applies when `type = "curves"`.
#'   Default is `FALSE`.
#' @param log_x Logical. If `TRUE`, parameter densities are
#'   displayed on a log10 x-axis. Only applies when `type = "density"`.
#'   Default is `FALSE`.
#' @return An object of class `"serodynamics_prior_predict"` containing the
#'   plot and simulated prior draws. The object prints as a ggplot.
#'   Quantiles (2.5%, median, and 97.5%) for each biological model parameter
#'   are stored in the `"prior_summary"` attribute and can be retrieved with
#'   `summary()`.
#'
#' @export
#' @example inst/examples/examples-prior_predict.R
prior_predict <- function(
  ...,
  n = 1000,
  type = c("curves", "density"),
  time = seq(0, 200, length.out = 200),
  log_y = FALSE,
  log_x = FALSE,
  noise = FALSE) {
  
  type <- match.arg(type)
  
  pr <- prep_priors(max_antigens = 1, decay_type = "power", ...)
  validate_prior_predict_inputs(pr = pr, n = n, noise = noise, time = time)
  
  ## ---------------------------------------------------------
  ## Draw from hierarchical priors
  ## ---------------------------------------------------------
  draws <- draw_prior_predictive(pr = pr, n = n)
  
  ## ---------------------------------------------------------
  ## Parameter summaries
  ## ---------------------------------------------------------
  model_parameters <- c("y0", "y1", "t1", "alpha", "shape")
  summary_rows <- lapply(model_parameters, function(param) {
    probs <- c(0.025, 0.5, 0.975)
    qs <- stats::quantile(
      draws[[param]], probs = probs, na.rm = TRUE, names = FALSE
    )
    tibble::tibble(parameter = param, q2.5 = qs[1], median = qs[2],
                   q97.5 = qs[3])
  })
  prior_summary <- dplyr::bind_rows(summary_rows) |>
    as.data.frame()
  ## ---------------------------------------------------------
  ## Plot parameter densities
  ## ---------------------------------------------------------
  plot_density <- type == "density"
  if (plot_density) {
    parameter <- rep(model_parameters, each = n)
    parameter_values <- draws[model_parameters]
    value <- unlist(parameter_values, use.names = FALSE)
    density_data <- tibble::tibble(parameter = parameter, value = value) |>
      as.data.frame()
    density_label <- "Density"
    plot <- density_data |>
      ggplot2::ggplot() +
      ggplot2::aes(x = .data$value) +
      ggplot2::geom_density() +
      ggplot2::facet_wrap(~parameter, scales = "free") +
      ggplot2::labs(x = NULL, y = density_label,
                    title = "Prior parameter distributions") +
      ggplot2::theme_bw()
    if (log_x) {
      plot <- plot +
        ggplot2::scale_x_log10()
    }
    plot_data <- density_data
  }
  
  # ---------------------------------------------------------
  # Prior predictive antibody curves
  # ---------------------------------------------------------
  plot_curves <- type == "curves"
  if (plot_curves) {
    draw_ids <- seq_len(n)
    n_times <- length(time)
    curves <- lapply(draw_ids, function(i) {
      antibody <- ab(t = time, y0 = draws$y0[i], y1 = draws$y1[i],
                     t1 = draws$t1[i], alpha = draws$alpha[i],
                     shape = draws$shape[i], decay_type = "power")
      # Simulated observations on the log scale
      if (noise) {
        antibody[!is.finite(antibody) | antibody <= 0] <- NA_real_
        log_error <- stats::rnorm(n_times, mean = 0, sd = draws$sigma_logy[i])
        antibody <- exp(log(antibody) + log_error)
      }
      tibble::tibble(draw = i, time = time, antibody = antibody)
    })
    curve_data <- dplyr::bind_rows(curves)
    finite <- is.finite(curve_data$antibody)
    n_omitted <- sum(!finite)
    omit_points <- n_omitted > 0
    if (omit_points) {
      warning_text <- paste(
        "{n_omitted} prior-predictive value{?s} {?was/were}",
        "non-finite and omitted from the plot."
      )
      cli::cli_warn(warning_text)
      curve_data <- dplyr::filter(curve_data, is.finite(.data$antibody))
    }

    time_label <- "Time"
    antibody_label <- "Antibody level"
    title <- if (noise) {
      "Prior predictive observations"
    } else {
      "Prior biological trajectories"
    }
    plot <- curve_data |>
      ggplot2::ggplot() +
      ggplot2::aes(x = .data$time, y = .data$antibody, group = .data$draw) +
      ggplot2::geom_line(alpha = 0.08) +
      ggplot2::labs(x = time_label, y = antibody_label, title = title) +
      ggplot2::theme_bw()
    if (log_y) {
      plot <- plot + ggplot2::scale_y_log10()
    }
    plot_data <- as.data.frame(curve_data)
  }
  
  # ---------------------------------------------------------
  # Construct S3 object
  # ---------------------------------------------------------
  out <- list(plot = plot, draws = draws, plot_data = plot_data, 
              type = type, priors = pr)
  class(out) <- "serodynamics_prior_predict"
  attr(out, "prior_summary") <- prior_summary
  out
}
