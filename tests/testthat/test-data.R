test_that("bundled peak data are available", {
  data("POU5F1_peaks", package = "motifProfiler")
  data("NR2F1_peaks", package = "motifProfiler")

  expect_s4_class(POU5F1_peaks, "GRanges")
  expect_s4_class(NR2F1_peaks, "GRanges")
  expect_equal(length(POU5F1_peaks), 5029L)
  expect_equal(length(NR2F1_peaks), 38754L)
  expect_true(all(c("name", "score") %in% names(S4Vectors::mcols(POU5F1_peaks))))
  expect_true(all(c("name", "score") %in% names(S4Vectors::mcols(NR2F1_peaks))))
})
