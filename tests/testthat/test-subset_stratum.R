test_that("subset_stratum() returns every row when there is no strat", {
  data <- tibble::tibble(grp = c("a", "b"), value = 1:2)

  expect_identical(subset_stratum(data, NA, "None"), data)
})

test_that("subset_stratum() keeps only the stratum's rows", {
  data <- tibble::tibble(grp = c("a", "b", "a"), value = 1:3)

  expect_identical(
    subset_stratum(data, "grp", "a")$value,
    c(1L, 3L)
  )
})

test_that("a column named like the stratum argument does not mask it", {
  # `filter()` looks in the data before the calling environment, so a column
  # named `stratum` or `i` could stand in for the value being selected and
  # silently filter the wrong rows. `.env$stratum` is what prevents that.
  data <- tibble::tibble(
    grp = c("a", "b", "a"),
    stratum = c("b", "b", "b"),
    i = c("b", "b", "b"),
    value = 1:3
  )

  expect_identical(
    subset_stratum(data, "grp", "a")$value,
    c(1L, 3L)
  )
})
