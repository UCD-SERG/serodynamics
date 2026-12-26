test_that("subset_stratum() returns every row when there is no strat", {
  groups <- c("a", "b")
  data <- tibble::tibble(grp = groups, value = 1:2)

  unstratified <- subset_stratum(data, NA, "None")

  expect_identical(unstratified, data)
})

test_that("subset_stratum() keeps only the stratum's rows", {
  groups <- c("a", "b", "a")
  data <- tibble::tibble(grp = groups, value = 1:3)

  stratum_a <- subset_stratum(data, "grp", "a")
  expected <- c(1L, 3L)

  expect_identical(stratum_a$value, expected)
})

test_that("a column named like the stratum argument does not mask it", {
  # `filter()` looks in the data before the calling environment, so a column
  # named like whatever holds the value being selected stands in for it and
  # silently filters the wrong rows. On `main` that name was the loop variable
  # `i`; here it is this function's `stratum` argument. `.env$stratum` is what
  # prevents it, so the test supplies a column of each name.
  groups <- c("a", "b", "a")
  masking <- c("b", "b", "b")
  data <- tibble::tibble(
    grp = groups,
    stratum = masking,
    i = masking,
    value = 1:3
  )

  stratum_a <- subset_stratum(data, "grp", "a")
  expected <- c(1L, 3L)

  expect_identical(stratum_a$value, expected)
})
