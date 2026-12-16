test_that("model.jags initializes when an observation precedes a late t1", {
  skip_on_cran()
  skip_if_not_installed("rjags")

  # Regression test for #320: JAGS evaluates both branches of `ifelse()`,
  # so the power-decay recovery branch used to take `log()` of a negative
  # number for any observation before `t1` when `alpha` was large,
  # and initialization failed with "Invalid parent values".
  fixture_path <-
    testthat::test_path("fixtures", "example_runjags_inputs.rds")
  longdata <- readr::read_rds(fixture_path)

  mu_hyp <- c(1.0, 7.0, 1.0, -4.0, -1.0)
  prec_hyp <- c(1.0, 0.00001, 1.0, 0.001, 1.0)
  omega <- c(1.0, 50.0, 1.0, 10.0, 1.0)
  prec_logy_hyp <- c(4.0, 1.0)
  priors <- prep_priors(
    max_antigens = longdata$n_antigen_isos,
    mu_hyp_param = mu_hyp,
    prec_hyp_param = prec_hyp,
    omega_param = omega,
    wishdf_param = 20,
    prec_logy_hyp_param = prec_logy_hyp
  )
  model_data <- c(longdata, priors)

  # t1 = exp(5), about 148 days, is later than every first sample;
  # alpha = exp(2) and shape = 2 then made the old recovery branch's
  # `log()` argument negative.
  par_dims <- c(longdata$nsubj, longdata$n_antigen_isos, 5L)
  par_init <- array(0, dim = par_dims)
  # `par_init` is an array, not a data frame, so base `[` is the right tool.
  par_init[, , 3] <- 5 # nolint: base_subset_linter.
  par_init[, , 4] <- 2 # nolint: base_subset_linter.
  inits <- list(par = par_init)

  model_file <- serodynamics_example("model.jags")
  rjags::jags.model(
    file = model_file,
    data = model_data,
    inits = inits,
    n.chains = 1,
    n.adapt = 0,
    quiet = TRUE
  ) |>
    suppressWarnings() |>
    expect_no_error()
})
