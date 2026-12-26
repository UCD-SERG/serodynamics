# Helpers for the tests of the Stan functions

skip_if_no_cmdstan <- function() {
  can_run_stan <- cmdstanr_is_installed() && cmdstan_is_installed()
  testthat::skip_if_not(can_run_stan, "CmdStan is not installed")
}

simulate_cases <- function(seed, n = 20, antigen_isos = "HlyE_IgA") {
  withr::local_seed(seed)
  serocalculator::typhoid_curves_nostrat_100 |>
    sim_case_data(n = n, antigen_isos = antigen_isos)
}

# A fit that is too short to trust, but quick
fit_small_stan_model <- function(data, ...) {
  data |>
    run_mod_stan(nchain = 2, nadapt = 100, niter = 10, ...) |>
    suppressWarnings()
}

# Stands in for a CmdStanR fit of one antigen: every draw has the same
# population parameters, and measurement error is close to zero.
# The parameters are log(y0), log(y1 - y0), log(t1), log(alpha), log(shape - 1).
fake_stan_fit <- function(log_params, n_draws = 6) {
  mu_columns <- paste0("mu_par[1,", 1:5, "]")
  columns <- c(mu_columns, "prec_logy[1]")
  values <- c(log_params, 1e12) |>
    rep(each = n_draws) |>
    matrix(nrow = n_draws)
  colnames(values) <- columns
  list(draws = function(variables, format) values)
}

fake_stan_output <- function(...) {
  stan_fit <- fake_stan_fit(...)
  stan_fits <- list(None = stan_fit)
  list() |>
    structure(
      class = "sr_model",
      stan.fit = stan_fits,
      antigens = "HlyE_IgA"
    )
}
