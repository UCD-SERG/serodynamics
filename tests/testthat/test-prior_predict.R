test_that("prior_predict returns expected object", {
  withr::local_seed(1)
  mu <- c(0.5, 5, 2, -2, -3)
  prec <- rep(1, 5)
  omega <- c(1, 5, 1, 5, 1)
  obs_prec <- c(4, 1)
  pp <- prior_predict(
    mu_hyp_param = mu,
    prec_hyp_param = prec,
    omega_param = omega,
    wishdf_param = 20,
    prec_logy_hyp_param = obs_prec,
    n = 50,
    log_y = TRUE
  )

  y_scale <- pp$plot$scales$get_scales("y")
  expect_s3_class(pp, "serodynamics_prior_predict")
  expect_identical(y_scale$get_transformation()$name, "log-10")
  expect_s3_class(pp$plot, "ggplot")
  nrow(pp$draws) |> expect_equal(50)
})

test_that("summary returns parameter quantiles", {
  withr::local_seed(1)
  mu <- c(0.5, 2, 1, -2, -3)
  prec <- rep(1e8, 5)
  omega <- rep(1e-8, 5)
  obs_prec <- c(4, 1)
  pp <- prior_predict(
    mu_hyp_param = mu,
    prec_hyp_param = prec,
    omega_param = omega,
    wishdf_param = 20,
    prec_logy_hyp_param = obs_prec,
    n = 50
  )

  s <- summary(pp)
  parameters <- c("y0", "y1", "t1", "alpha", "shape")
  columns <- c("parameter", "q2.5", "median", "q97.5")
  expect_equal(s$parameter, parameters)
  expect_named(s, columns)
  transformed_mu <- exp(mu)
  expected_medians <- transformed_mu
  expected_medians[2] <- sum(transformed_mu[1:2])
  expected_medians[5] <- 1 + transformed_mu[5]
  expect_equal(s$median, expected_medians, tolerance = 1e-3)
  all(s$q2.5 <= s$median & s$median <= s$q97.5) |> expect_true()
})

test_that("density output works", {
  withr::local_seed(1)
  mu <- c(0.5, 5, 2, -3, -3)
  prec <- c(0.5, 1.5, 3, 1, 0.5)
  omega <- c(1, 2, 1, 1, 1)
  obs_prec <- c(4, 1)
  pp <- prior_predict(
    mu_hyp_param = mu,
    prec_hyp_param = prec,
    omega_param = omega,
    wishdf_param = 20,
    prec_logy_hyp_param = obs_prec,
    n = 500,
    type = "density",
    log_x = TRUE
  )

  x_scale <- pp$plot$scales$get_scales("x")
  expect_identical(x_scale$get_transformation()$name, "log-10")
  expect_identical(pp$type, "density")
  expect_s3_class(pp$plot, "ggplot")
})

test_that("prior_predict validates simulation options and prior values", {
  mu <- c(0.5, 5, 2, -3, -3)
  prec <- rep(1, 5)
  obs_prec <- c(4, 1)
  priors <- list(
    mu_hyp_param = mu,
    prec_hyp_param = prec,
    omega_param = prec,
    wishdf_param = 20,
    prec_logy_hyp_param = obs_prec
  )
  predict_with <- function(...) {
    overrides <- list(...)
    args <- utils::modifyList(priors, overrides)
    do.call(prior_predict, args)
  }

  predict_with(n = 2.7) |>
    expect_error("`n` must be a positive integer", class = "rlang_error")
  predict_with(noise = NA) |>
    expect_error("`noise` must be TRUE or FALSE", class = "rlang_error")
  invalid_time <- c(0, Inf)
  predict_with(time = invalid_time) |>
    expect_error("`time` must contain finite", class = "rlang_error")
  predict_with(wishdf_param = 4) |>
    expect_error("`wishdf_param`.*at least 5", class = "rlang_error")
  predict_with(wishdf_param = Inf) |>
    expect_error("`wishdf_param`.*at least 5", class = "rlang_error")
  predict_with(wishdf_param = "5") |>
    expect_error("`wishdf_param`.*at least 5", class = "rlang_error")
  invalid_omega <- c(1, 1, 1, 1, 0)
  predict_with(omega_param = invalid_omega) |>
    expect_error("`omega_param` must contain positive", class = "rlang_error")
  invalid_obs_prec <- c(4, 0)
  predict_with(prec_logy_hyp_param = invalid_obs_prec) |>
    expect_error("Observation-precision hyperparameters must be positive",
                 class = "rlang_error")

  predict_with(mu_hyp_param = mu[-5]) |>
    expect_error("Need to specify 5 priors for `mu_hyp_param`",
                 class = "rlang_error")
  predict_with(prec_hyp_param = prec[-5]) |>
    expect_error("Need to specify 5 priors for `prec_hyp_param`",
                 class = "rlang_error")
  predict_with(omega_param = prec[-5]) |>
    expect_error("Need to specify 5 priors for `omega_param`",
                 class = "rlang_error")
  predict_with(wishdf_param = NULL) |>
    expect_error("Need to specify 1 prior for `wishdf_param`",
                 class = "rlang_error")
  predict_with(prec_logy_hyp_param = obs_prec[1]) |>
    expect_error("Need to specify 2 priors for `prec_logy_hyp_param`",
                 class = "rlang_error")
  invalid_prec <- c(1, 1, 1, 1, -0.5)
  predict_with(prec_hyp_param = invalid_prec) |>
    expect_error("Invalid prepared population-mean priors",
                 class = "rlang_error")
  predict_with(n = 0.5) |>
    expect_error("`n` must be a positive integer", class = "rlang_error")
})

test_that("prior_predict simulates observations and prints plots", {
  withr::local_seed(1)
  mu <- c(0.5, 5, 2, -3, -3)
  prec <- rep(1, 5)
  obs_prec <- c(4, 1)
  time <- c(0, 10)
  priors <- list(
    mu_hyp_param = mu,
    prec_hyp_param = prec,
    omega_param = prec,
    wishdf_param = 5,
    prec_logy_hyp_param = obs_prec,
    n = 3,
    time = time
  )
  latent <- do.call(prior_predict, priors)
  withr::local_seed(1)
  priors$noise <- TRUE
  observed <- do.call(prior_predict, priors)

  expect_identical(observed$draws, latent$draws)
  nrow(observed$plot_data) |> expect_equal(6)
  is.finite(observed$plot_data$antibody) |> all() |> expect_true()
  all.equal(observed$plot_data, latent$plot_data) |> isTRUE() |> expect_false()

  pdf_path <- withr::local_tempfile(fileext = ".pdf")
  withr::local_pdf(pdf_path)
  result <- withVisible({
    print(observed)
  })
  expect_identical(result$value, observed)
  expect_false(result$visible)
})

test_that("prior_predict warns and omits non-finite curve values", {
  withr::local_seed(1)
  mu <- c(0, 1000, 0, -2, -3)
  prec <- rep(1, 5)
  obs_prec <- c(4, 1)
  time <- c(0, 1000)
  expect_warning(
    pp <- prior_predict(
      mu_hyp_param = mu,
      prec_hyp_param = prec,
      omega_param = prec,
      wishdf_param = 20,
      prec_logy_hyp_param = obs_prec,
      n = 1,
      time = time
    ),
    "1 prior-predictive value was non-finite",
    class = "rlang_warning"
  )
  expect_equal(pp$plot_data$time, 1000)
  is.finite(pp$plot_data$antibody) |> expect_true()
})

test_that("prior_predict omits points where log-scale noise is undefined", {
  mu <- c(2.54, 2.54, 1, -2, -3)
  prec <- rep(0.01, 5)
  omega <- c(1, 50, 1, 10, 1)
  obs_prec <- c(4, 1)
  priors <- list(
    mu_hyp_param = mu,
    prec_hyp_param = prec,
    omega_param = omega,
    wishdf_param = 20,
    prec_logy_hyp_param = obs_prec,
    n = 50
  )
  withr::local_seed(1)
  latent <- do.call(prior_predict, priors)
  any(latent$plot_data$antibody == 0) |> expect_true()

  withr::local_seed(1)
  priors$noise <- TRUE
  expect_warning(
    observed <- do.call(prior_predict, priors),
    "prior-predictive values were non-finite and omitted from the plot",
    class = "rlang_warning"
  )
  valid <- is.finite(latent$plot_data$antibody) & latent$plot_data$antibody > 0
  expect_identical(observed$draws, latent$draws)
  expect_equal(observed$plot_data$draw, latent$plot_data$draw[valid])
  expect_equal(observed$plot_data$time, latent$plot_data$time[valid])
  is.finite(observed$plot_data$antibody) |> all() |> expect_true()
})
