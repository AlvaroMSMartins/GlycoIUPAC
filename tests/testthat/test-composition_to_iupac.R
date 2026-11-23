# tests/testthat/test-composition_to_iupac.R

compositions <- c("H5N4S2", "H5N4S2F1")

for (comp in compositions) {
  test_that(paste("composition_to_iupac runs fast enough for", comp), {
    skip_on_cran()

    elapsed <- system.time(
      composition_to_iupac(comp)
    )[["elapsed"]]

    message(comp, " took ", round(elapsed, 2), " s")
    expect_lt(elapsed, 10)
  })
}
