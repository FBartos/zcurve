context("startup message")

test_that("loading the package points to NEWS and to earlier versions", {
  expect_message(zcurve:::.onAttach(), "news(package = \"zcurve\")", fixed = TRUE, class = "packageStartupMessage")
  expect_message(zcurve:::.onAttach(), "remotes::install_version(\"zcurve\"", fixed = TRUE)
  expect_silent(suppressPackageStartupMessages(zcurve:::.onAttach()))
})
