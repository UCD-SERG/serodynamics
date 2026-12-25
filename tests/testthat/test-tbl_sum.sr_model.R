test_that("the header describes the sample and the MCMC settings", {
  header <- tbl_sum(nepal_sees_jags_output)

  expect_equal(header[["An sr_model"]], "70,000 x 7")
  expect_equal(
    header[["Posterior draws"]],
    paste(
      "2 chains, 500 iterations, burn-in 199, thinned by 2,",
      "502 monitored nodes"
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

test_that("printing an sr_model shows that header", {
  printed <- capture.output(print(nepal_sees_jags_output, n = 1))

  expect_match(printed[1], "^# An sr_model:")
  expect_true(any(grepl("Posterior draws", printed, fixed = TRUE)))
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
  expect_false("Also attached" %in% names(tbl_sum(bare)))
  expect_equal(tbl_sum(bare)[["Parameters"]], "5 (alpha, shape, t1, y0, y1)")
})

test_that("a single chain is described in the singular", {
  one_chain <- nepal_sees_jags_output
  attr(one_chain, "nChains") <- 1L

  expect_match(tbl_sum(one_chain)[["Posterior draws"]], "^1 chain,")
})
