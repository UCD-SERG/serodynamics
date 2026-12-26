test_that("the header describes the sample and the sampler settings", {
  header <- tbl_sum(nepal_sees_jags_output)

  expect_equal(header[["An sr_model"]], "70,000 x 7")

  expected_draws <- paste(
    "2 chains, 500 retained draws per chain,",
    "200 iterations discarded (adaptation and burn-in), thinned by 2"
  )
  expect_equal(header[["Posterior draws"]], expected_draws)

  expect_equal(header[["Parameters"]], "5 (alpha, shape, t1, y0, y1)")
  expect_equal(header[["Antigen-isotypes"]], "2 (HlyE_IgA, HlyE_IgG)")
  expect_equal(header[["Strata"]], "bldculres: 2 (typhi, paratyphi)")
  expect_equal(header[["Decay"]], "power")

  expected_extras <- "population_params, original_data, priors"
  expect_equal(header[["Also attached"]], expected_extras)
})

test_that("the header does not report the monitored-node count", {
  # `nParameters` counts monitored nodes, which differ by stratum, and only the
  # last stratum fitted leaves its value on the object, so it is not a property
  # of the whole object and is deliberately absent from the header.
  monitored <- attr(nepal_sees_jags_output, "nParameters")
  expect_equal(monitored, 502L)

  header <- tbl_sum(nepal_sees_jags_output)

  reports_count <- grepl("502", header, fixed = TRUE)
  reports_count |>
    any() |>
    expect_false()

  reports_nodes <- grepl("node", header, fixed = TRUE)
  reports_nodes |>
    any() |>
    expect_false()
})

test_that("printing an sr_model shows that header", {
  expect_snapshot(nepal_sees_jags_output |> print(n = 3))
})

test_that("a long list of values is truncated", {
  shown <- sr_model_values(nepal_sees_jags_output, "Subject", max_shown = 2)

  # Six distinct values in the column, two shown. Nothing is excluded here, so
  # the count includes the "newperson" pseudo-subject that the header drops.
  expect_equal(shown, "6 (sees_npl_1, sees_npl_2, and 4 more)")
})

test_that("the subjects line counts the people, not the pseudo-subject", {
  # "newperson" is the predictive distribution for a subject with no observed
  # data, so counting it would report one more subject than the study has.
  subjects <- unique(nepal_sees_jags_output$Subject)
  expect_true("newperson" %in% subjects)
  expect_length(subjects, 6)

  header <- tbl_sum(nepal_sees_jags_output)

  expected <- paste(
    "5 (sees_npl_1, sees_npl_2, sees_npl_128, sees_npl_131,",
    "sees_npl_133)"
  )
  expect_equal(header[["Subjects"]], expected)
})

test_that("a fit holding only the pseudo-subject reports no subjects", {
  predictive_only <- dplyr::filter(
    nepal_sees_jags_output,
    .data$Subject == "newperson"
  )

  header <- tbl_sum(predictive_only)
  lines <- names(header)

  expect_false("Subjects" %in% lines)
})

test_that("the discarded count allows for the thinning interval", {
  # ggmcmc records `nBurnin` as the first retained iteration minus `nThin`, so
  # the attribute alone understates the discarded iterations by `nThin - 1`.
  recorded_burnin <- attr(nepal_sees_jags_output, "nBurnin")
  recorded_thin <- attr(nepal_sees_jags_output, "nThin")
  expect_equal(recorded_burnin, 199)
  expect_equal(recorded_thin, 2)

  header <- tbl_sum(nepal_sees_jags_output)
  expect_match(header[["Posterior draws"]], "200 iterations discarded")

  unthinned <- nepal_sees_jags_output
  attr(unthinned, "nThin") <- 1

  unthinned_header <- tbl_sum(unthinned)
  unthinned_draws <- unthinned_header[["Posterior draws"]]
  expect_match(unthinned_draws, "199 iterations discarded")

  # One discarded iteration is reported in the singular.
  single <- nepal_sees_jags_output
  attr(single, "nBurnin") <- 1
  attr(single, "nThin") <- 1

  single_header <- tbl_sum(single)
  expect_match(single_header[["Posterior draws"]], "1 iteration discarded")
})

test_that("lines whose information is absent are left out", {
  # A subset that no longer carries the describing columns.
  subset <- dplyr::select(nepal_sees_jags_output, "Iteration", "value")
  subset_header <- tbl_sum(subset)
  subset_lines <- names(subset_header)

  expect_false("Parameters" %in% subset_lines)
  expect_false("Strata" %in% subset_lines)
  expect_equal(subset_header[["An sr_model"]], "70,000 x 2")

  # An object with none of the attributes run_serodynamics() records.
  bare <- nepal_sees_jags_output
  kept <- c("names", "row.names", "class")
  attributes(bare) <- attributes(bare)[kept]
  bare_header <- tbl_sum(bare)
  bare_lines <- names(bare_header)

  expect_false("Posterior draws" %in% bare_lines)
  expect_false("Decay" %in% bare_lines)
  expect_false("Also attached" %in% bare_lines)
  expect_equal(bare_header[["Parameters"]], "5 (alpha, shape, t1, y0, y1)")
})

test_that("an object with no rows reports no values", {
  empty <- dplyr::filter(nepal_sees_jags_output, FALSE)
  header <- tbl_sum(empty)
  lines <- names(header)

  expect_equal(header[["An sr_model"]], "0 x 7")
  expect_false("Parameters" %in% lines)
  expect_false("Antigen-isotypes" %in% lines)
  expect_false("Subjects" %in% lines)
  expect_false("Strata" %in% lines)
})

test_that("an unstratified fit reports no strata", {
  # `prep_strat_list()` gives an unstratified fit the pseudo-stratum "None",
  # which is not a stratification to report.
  unstratified <- nepal_sees_jags_output
  unstratified$Stratification <- "None"
  attr(unstratified, "strat") <- NA

  header <- tbl_sum(unstratified)
  lines <- names(header)

  expect_false("Strata" %in% lines)
})

test_that("a single chain is described in the singular", {
  one_chain <- nepal_sees_jags_output
  attr(one_chain, "nChains") <- 1L

  header <- tbl_sum(one_chain)

  expect_match(header[["Posterior draws"]], "^1 chain,")
})

test_that("a malformed attribute omits its line instead of erroring", {
  # A print method must not abort, so every attribute the header reads is
  # reduced to a single value or dropped.
  broken <- nepal_sees_jags_output
  attr(broken, "nChains") <- NA_integer_
  attr(broken, "nIterations") <- c(1L, 2L)
  attr(broken, "decay_type") <- c("power", "exponential")

  header <- broken |>
    tbl_sum() |>
    expect_no_error()

  expected_draws <- paste(
    "200 iterations discarded (adaptation and burn-in),",
    "thinned by 2"
  )
  expect_equal(header[["Posterior draws"]], expected_draws)

  lines <- names(header)
  decay_lines <- grepl("^Decay", lines)
  decay_lines |>
    any() |>
    expect_false()
})
