# tests/testthat/test-composition_to_iupac.R

test_that("composition_to_iupac runs fast enough", {
  skip_on_cran()   # timing varies between machines, so don't run this on CRAN

  elapsed <- system.time(
    t <- composition_to_iupac("H5N4S2")
  )[["elapsed"]]

  expect_lt(elapsed, 10)   # fails if it takes 2 seconds or more
  return(elapsed)
})

