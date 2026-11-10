test_that("the package entry of inst/gdpnowcast.bib cites the installed version", {
  bib <- system.file("gdpnowcast.bib", package = "IMFNow")
  expect_true(nzchar(bib))
  note <- grep("R package version", readLines(bib), value = TRUE)
  expect_length(note, 1L)
  expect_equal(trimws(sub(".*R package version ([0-9.]+).*", "\\1", note)),
               as.character(utils::packageVersion("IMFNow")))
})
