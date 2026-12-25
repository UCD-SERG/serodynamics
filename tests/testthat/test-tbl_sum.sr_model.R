test_that("the header describes the sample and the sampler settings", {
  header <- tbl_sum(nepal_sees_jags_output)

  expect_equal(header[["An sr_model"]], "70,000 x 7")
  expect_equal(
    header[["Posterior draws"]],
    paste(
      "2 chains, 500 retained draws per chain,",
      "199 iterations discarded (adaptation and burn-in), thinned by 2"
    )
  )
  expect_equal(header[["Parameters"]], "5 (alpha, shape, t1, y0, y1)")
  expect_equal(header[["Antigen-isotypes"]], "2 (HlyE_IgA, HlyE_IgG)")
  expect_equal(header[["Strata"]], "bldculres: 2 (typhi, paratyphi)")
  expect_equal(header[["Decay"]], "power")
  expect_equal(
    header[["Also attached"]],
    "population_params, original_data, priors"
  )
})

test_that("the header does not report the monitored-node count", {
  # `nParameters` counts monitored nodes, which differ by stratum, and only the
  # last stratum fitted leaves its value on the object, so it is not a property
  # of the whole object and is deliberately absent from the header.
  expect_equal(attr(nepal_sees_jags_output, "nParameters"), 502L)

  header <- tbl_sum(nepal_sees_jags_output)

  expect_false(any(grepl("502", header, fixed = TRUE)))
  expect_false(any(grepl("node", header, fixed = TRUE)))
})

test_that("printing an sr_model shows that header", {
  expect_snapshot(print(nepal_sees_jags_output, n = 3))
})

test_that("a long list of values is truncated", {
  header <- tbl_sum(nepal_sees_jags_output)

  # Six subjects, five shown.
  expect_equal(
    header[["Subjects"]],
    paste(
      "6 (sees_npl_1, sees_npl_2, sees_npl_128, sees_npl_131,",
      "sees_npl_133, and 1 more)"
    )
  )
})

test_that("lines whose information is absent are left out", {
  # A subset that no longer carries the describing columns, and an object with
  # none of the attributes run_serodynamics() records.
  subset <- dplyr::select(nepal_sees_jags_output, "Iteration", "value")
  expect_false("Parameters" %in% names(tbl_sum(subset)))
  expect_false("Strata" %in% names(tbl_sum(subset)))
  expect_equal(tbl_sum(subset)[["An sr_model"]], "70,000 x 2")

  bare <- nepal_sees_jags_output
  attributes(bare) <- attributes(bare)[c("names", "row.names", "class")]
  expect_false("Posterior draws" %in% names(tbl_sum(bare)))
  expect_false("Decay" %in% names(tbl_sum(bare)))
  expect_false("Also attached" %in% names(tbl_sum(bare)))
  expect_equal(tbl_sum(bare)[["Parameters"]], "5 (alpha, shape, t1, y0, y1)")
})

test_that("an object with no rows reports no values", {
  empty <- nepal_sees_jags_output[0, ]
  header <- tbl_sum(empty)

  expect_equal(header[["An sr_model"]], "0 x 7")
  expect_false("Parameters" %in% names(header))
  expect_false("Antigen-isotypes" %in% names(header))
  expect_false("Subjects" %in% names(header))
  expect_false("Strata" %in% names(header))
})

test_that("an unstratified fit reports no strata", {
  # `prep_strat_list()` gives an unstratified fit the pseudo-stratum "None",
  # which is not a stratification to report.
  unstratified <- nepal_sees_jags_output
  unstratified$Stratification <- "None"
  attr(unstratified, "strat") <- NA

  expect_false("Strata" %in% names(tbl_sum(unstratified)))
})

test_that("a single chain is described in the singular", {
  one_chain <- nepal_sees_jags_output
  attr(one_chain, "nChains") <- 1L

  expect_match(tbl_sum(one_chain)[["Posterior draws"]], "^1 chain,")
})

test_that("a malformed attribute omits its line instead of erroring", {
  # A print method must not abort, so every attribute the header reads is
  # reduced to a single value or dropped.
  broken <- nepal_sees_jags_output
  attr(broken, "nChains") <- NA_integer_
  attr(broken, "nIterations") <- c(1L, 2L)
  attr(broken, "decay_type") <- c("power", "exponential")

  header <- expect_no_error(tbl_sum(broken))

  expect_equal(
    header[["Posterior draws"]],
    "199 iterations discarded (adaptation and burn-in), thinned by 2"
  )
  expect_false(any(grepl("^Decay", names(header))))
})
