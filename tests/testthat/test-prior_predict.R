
test_that("prior_predict returns expected object", {
  
  withr::local_seed(1)
  pp <- prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -2, -3),
    prec_hyp_param = rep(1, 5),
    omega_param = c(1, 5, 1, 5, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1),
    n = 50,
    log_y = TRUE
  )
  
  expect_s3_class(pp, "serodynamics_prior_predict")
  expect_identical(
    pp$plot$scales$get_scales("y")$get_transformation()$name,
    "log-10"
  )
  
  expect_s3_class(
    pp$plot,
    "ggplot"
  )
  
  expect_equal(
    nrow(pp$draws),
    50
  )
})

test_that("summary returns parameter quantiles", {
  withr::local_seed(1)
  mu <- c(0.5, 2, 1, -2, -3)
  pp <- prior_predict(
    mu_hyp_param = mu,
    prec_hyp_param = rep(1e8, 5),
    omega_param = rep(1e-8, 5),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1),
    n = 50
  )
  
  s <- summary(pp)
  
  expect_equal(s$parameter,
               c("y0", "y1", "t1", "alpha", "shape"))
  expect_named(s, c("parameter", "q2.5", "median", "q97.5"))
  expected_medians <- c(
    exp(mu[1]), sum(exp(mu[1:2])), exp(mu[3:4]), 1 + exp(mu[5])
  )
  expect_equal(s$median, expected_medians, tolerance = 1e-3)
  expect_true(all(s$q2.5 <= s$median & s$median <= s$q97.5))
})

test_that("density output works", {
  
  withr::local_seed(1)
  pp <- prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = c(0.5, 1.5, 3, 1, 0.5),
    omega_param = c(1, 2, 1, 1, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1),
    n = 500,
    type = "density",
    log_x = TRUE
  )
  expect_identical(
    pp$plot$scales$get_scales("x")$get_transformation()$name,
    "log-10"
  )
  expect_identical(
    pp$type,
    "density"
  )
  
  expect_s3_class(
    pp$plot,
    "ggplot"
  )
})

test_that("prior_predict validates simulation options and prior values", {
  priors <- list(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = rep(1, 5),
    omega_param = rep(1, 5),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1)
  )
  predict_with <- function(...) {
    do.call(prior_predict, utils::modifyList(priors, list(...)))
  }

  expect_error(predict_with(n = 2.7), "`n` must be a positive integer")
  expect_error(predict_with(noise = NA), "`noise` must be TRUE or FALSE")
  expect_error(predict_with(time = c(0, Inf)), "`time` must contain finite")
  expect_error(predict_with(wishdf_param = 4), "`wishdf_param`.*at least 5")
  expect_error(predict_with(wishdf_param = Inf), "`wishdf_param`.*at least 5")
  expect_error(predict_with(wishdf_param = "5"), "`wishdf_param`.*at least 5")
  expect_error(predict_with(omega_param = c(1, 1, 1, 1, 0)),
               "`omega_param` must contain positive")
  expect_error(predict_with(prec_logy_hyp_param = c(4, 0)),
               "Observation-precision hyperparameters must be positive")
})

test_that("prior_predict simulates observations and prints plots", {
  withr::local_seed(1)
  priors <- list(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = rep(1, 5),
    omega_param = rep(1, 5),
    wishdf_param = 5,
    prec_logy_hyp_param = c(4, 1),
    n = 3,
    time = c(0, 10)
  )
  latent <- do.call(prior_predict, priors)
  withr::local_seed(1)
  observed <- do.call(prior_predict, c(priors, noise = TRUE))

  expect_identical(observed$draws, latent$draws)
  expect_equal(nrow(observed$plot_data), 6)
  expect_true(all(is.finite(observed$plot_data$antibody)))
  expect_false(isTRUE(all.equal(observed$plot_data, latent$plot_data)))

  withr::local_pdf(withr::local_tempfile(fileext = ".pdf"))
  result <- withVisible(print(observed))
  expect_identical(result$value, observed)
  expect_false(result$visible)
})

test_that("prior_predict warns and omits non-finite curve values", {
  withr::local_seed(1)
  expect_warning(
    pp <- prior_predict(
      mu_hyp_param = c(0, 1000, 0, -2, -3),
      prec_hyp_param = rep(1, 5),
      omega_param = rep(1, 5),
      wishdf_param = 20,
      prec_logy_hyp_param = c(4, 1),
      n = 1,
      time = c(0, 1000)
    ),
    "1 prior-predictive value was non-finite"
  )
  expect_equal(pp$plot_data$time, 1000)
  expect_true(is.finite(pp$plot_data$antibody))
})

test_that("Omitting inputs for errors", {
  
  withr::local_seed(1)
  prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -3),
    prec_hyp_param = c(0.5, 1.5, 3, 1, 0.5),
    omega_param = c(1, 2, 1, 1, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1)
  ) |>
    expect_error("Need to specify 5")
  
  prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = c(0.5, 1.5, 3, 1),
    omega_param = c(1, 2, 1, 1, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1)
  ) |>
    expect_error("Need to specify 5 priors for `prec_hyp_param`")
  
  prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = c(0.5, 1.5, 3, 1, 0.5),
    omega_param = c(1, 2, 1, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1)
  ) |>
    expect_error("Need to specify 5 priors for `omega_param`")
  
  prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = c(0.5, 1.5, 3, 1.5, 0.5),
    omega_param = c(1, 2, 1, 1, 1),
    prec_logy_hyp_param = c(4, 1)
  ) |>
    expect_error("Need to specify 1 prior for `wishdf_param`")
  
  prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = c(0.5, 1.5, 3, 1, 0.5),
    omega_param = c(1, 2, 1, 1, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4)
  ) |>
    expect_error("Need to specify 2 priors for `prec_logy_hyp_param`")
  
  prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = c(0.5, 1.5, 3, 1, -0.5),
    omega_param = c(1, 2, 1, 1, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1)
  ) |>
    expect_error("Invalid prepared population-mean priors")
  
  prior_predict(
    mu_hyp_param = c(0.5, 5, 2, -3, -3),
    prec_hyp_param = c(0.5, 1.5, 3, 1, 0.5),
    omega_param = c(1, 2, 1, 1, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1),
    n = 0.5
  ) |>
    expect_error("`n` must be a positive")
})

test_that("prior_predict omits points where log-scale noise is undefined", {
  priors <- list(
    mu_hyp_param = c(2.54, 2.54, 1, -2, -3),
    prec_hyp_param = rep(0.01, 5),
    omega_param = c(1, 50, 1, 10, 1),
    wishdf_param = 20,
    prec_logy_hyp_param = c(4, 1),
    n = 50
  )
  latent <- withr::with_seed(1, do.call(prior_predict, priors))
  expect_true(any(latent$plot_data$antibody == 0))

  expect_warning(
    observed <- withr::with_seed(1, do.call(prior_predict, c(priors, noise = TRUE))),
    "prior-predictive values were non-finite and omitted from the plot"
  )
  valid <- is.finite(latent$plot_data$antibody) & latent$plot_data$antibody > 0
  expect_identical(observed$draws, latent$draws)
  expect_equal(observed$plot_data$draw, latent$plot_data$draw[valid])
  expect_equal(observed$plot_data$time, latent$plot_data$time[valid])
  expect_true(all(is.finite(observed$plot_data$antibody)))
})
