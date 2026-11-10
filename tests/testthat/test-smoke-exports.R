test_that("core exported functions exist", {
  expect_true(is.function(macroNowcast))
  expect_true(is.function(outputNowcast))
  expect_true(is.function(extract_all_results))
  expect_true(is.function(recursive_nowcast))
  expect_true(is.function(macf))
  expect_true(is.function(macf_impl))
  expect_true(is.function(macf_vec))
  expect_true(is.function(cv_plan_custom))
  expect_true(is.function(rand_forest_ts))
  expect_true(is.function(dfm_reg))
  expect_true(is.function(dfm_fit))
  expect_true(is.function(predict_dfm))
  expect_true(is.function(make_dfm_reg))
  expect_true(is.function(make_rand_forest_ts))
  expect_true(is.function(theme_IMF))
  expect_true(is.function(shap_values))
  expect_true(is.function(impute_predictors_linear))
})

test_that("macf_impl returns scalar numeric on synthetic residuals", {
  set.seed(42)
  truth    <- rnorm(50)
  estimate <- truth + rnorm(50, sd = 0.1)

  result <- macf_impl(truth, estimate)

  expect_type(result, "double")
  expect_length(result, 1)
  expect_true(result >= 0 && result <= 1)
})

test_that(".default_models is a non-empty named list", {
  expect_true(is.list(.default_models))
  expect_true(length(.default_models) > 0)
  expect_true(all(nchar(names(.default_models)) > 0))
})

test_that("theme_IMF returns a ggplot2 theme object", {
  thm <- theme_IMF()
  expect_s3_class(thm, "theme")
})

# TODO: Add integration smoke test for macroNowcast() with data_example
#       once test infrastructure supports loading all dependencies.
#       Example skeleton:
#
# test_that("macroNowcast runs on example data", {
#   data("data_example", package = "IMFNow")
#   bra <- data_example[["BRA"]]
#   fit <- macroNowcast(
#     formula     = gdp ~ .,
#     data        = bra,
#     models_list = .default_models[c("Elast")],  # single fast model
#     grid_levels = 5,
#     seed        = 1
#   )
#   expect_type(fit, "list")
#   expect_true("nowcast" %in% names(fit))
#   expect_true("best_model_name" %in% names(fit))
# })
