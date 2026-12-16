# =============================================================================
# Tests for dfm_reg(), rand_forest_ts(), and their parsnip integration
# =============================================================================

# =============================================================================
# 1. dfm_reg — model specification
# =============================================================================

test_that("dfm_reg returns a parsnip model_spec", {
  spec <- dfm_reg()
  expect_s3_class(spec, "model_spec")
  expect_s3_class(spec, "dfm_reg")
})

test_that("dfm_reg has correct default mode and engine", {
  spec <- dfm_reg()
  expect_equal(spec$mode, "regression")
  expect_equal(spec$engine, "dfms")
})

test_that("dfm_reg captures factors and lags parameters", {
  spec <- dfm_reg(factors = 3, lags = 2)
  args <- spec$args
  expect_true("factors" %in% names(args))
  expect_true("lags" %in% names(args))
})

test_that("dfm_reg with tune() marks parameters for tuning", {
  spec <- dfm_reg(factors = tune(), lags = tune())
  args <- spec$args

  expect_true(is.call(rlang::eval_tidy(args$factors)))
  expect_true(is.call(rlang::eval_tidy(args$lags)))
})

test_that("dfm_reg with NULL parameters has quosure NULLs", {
  spec <- dfm_reg()
  expect_true(rlang::is_quosure(spec$args$factors))
  expect_true(rlang::is_quosure(spec$args$lags))
})

# =============================================================================
# 2. update.dfm_reg
# =============================================================================

test_that("update.dfm_reg modifies parameters", {
  spec <- dfm_reg(factors = 2, lags = 1)
  updated <- update(spec, factors = 4)

  expect_equal(rlang::eval_tidy(updated$args$factors), 4)
})

test_that("update.dfm_reg with fresh = TRUE resets all args", {
  spec <- dfm_reg(factors = 2, lags = 1)
  updated <- update(spec, factors = 5, fresh = TRUE)

  expect_equal(rlang::eval_tidy(updated$args$factors), 5)
})

# =============================================================================
# 3. check_args.dfm_reg
# =============================================================================

test_that("check_args.dfm_reg returns object invisibly (no-op)", {
  spec <- dfm_reg(factors = 3, lags = 2)
  result <- check_args.dfm_reg(spec)
  expect_s3_class(result, "dfm_reg")
})

# =============================================================================
# 4. rand_forest_ts — model specification
# =============================================================================

test_that("rand_forest_ts returns a parsnip model_spec", {
  spec <- rand_forest_ts()
  expect_s3_class(spec, "model_spec")
  expect_s3_class(spec, "rand_forest_ts")
})

test_that("rand_forest_ts has correct default mode and engine", {
  spec <- rand_forest_ts()
  expect_equal(spec$mode, "regression")
  expect_equal(spec$engine, "rangerts")
})

test_that("rand_forest_ts captures mtry, trees, block_size", {
  spec <- rand_forest_ts(mtry = 5, trees = 1000, block_size = 10)
  args <- spec$args

  expect_true("mtry" %in% names(args))
  expect_true("trees" %in% names(args))
  expect_true("block_size" %in% names(args))
})

test_that("rand_forest_ts with tune() marks parameters for tuning", {
  spec <- rand_forest_ts(mtry = tune(), trees = tune(), block_size = tune())
  args <- spec$args

  expect_true(is.call(rlang::eval_tidy(args$mtry)))
  expect_true(is.call(rlang::eval_tidy(args$trees)))
  expect_true(is.call(rlang::eval_tidy(args$block_size)))
})

# =============================================================================
# 5. update.rand_forest_ts
# =============================================================================

test_that("update.rand_forest_ts modifies parameters", {
  spec <- rand_forest_ts(mtry = 3, trees = 500)
  updated <- update(spec, mtry = 10)

  expect_equal(rlang::eval_tidy(updated$args$mtry), 10)
})

# =============================================================================
# 6. check_args.rand_forest_ts
# =============================================================================

test_that("check_args.rand_forest_ts returns object invisibly", {
  spec <- rand_forest_ts(mtry = 5, trees = 1000)
  result <- check_args.rand_forest_ts(spec)
  expect_s3_class(result, "rand_forest_ts")
})

# =============================================================================
# 7. translate.rand_forest_ts
# =============================================================================

test_that("translate.rand_forest_ts defaults to rangerts engine", {
  spec <- rand_forest_ts(mtry = 5, trees = 500)
  spec$engine <- NULL
  translated <- expect_message(translate(spec), "rangerts")
  expect_equal(translated$engine, "rangerts")
})

# =============================================================================
# 8. Model registration (.onLoad models)
# =============================================================================

test_that("dfm_reg model is registered in parsnip", {
  expect_no_error(parsnip::show_model_info("dfm_reg"))
})

test_that("rand_forest_ts model is registered in parsnip", {
  expect_no_error(parsnip::show_model_info("rand_forest_ts"))
})

# =============================================================================
# 9. .default_models
# =============================================================================

test_that(".default_models is a non-empty named list", {
  expect_true(is.list(.default_models))
  expect_true(length(.default_models) > 0)
  expect_true(all(nchar(names(.default_models)) > 0))
})

test_that(".default_models contains expected model names", {
  expected_names <- c("Elast", "PLS", "RF", "XGboost",
                      "BART", "Cubist", "NNETAR", "DFM")
  for (nm in expected_names) {
    expect_true(nm %in% names(.default_models),
                info = paste("Missing model:", nm))
  }
})

test_that("the ARIMAX is in the extended suite, not the default one (0.0.9.7)", {
  expect_false("AR" %in% names(.default_models))
  expect_true("AR" %in% names(.extended_models))
  expect_identical(names(.extended_models)[seq_along(.default_models)], names(.default_models))
  expect_s3_class(.extended_models$AR, "model_spec")
  expect_identical(.extended_models$AR$engine, "auto_arima")
  # the suite of 0.0.9.6 is one expression away
  nine <- c(.default_models, .extended_models["AR"])
  expect_length(nine, 9L); expect_true("AR" %in% names(nine))
})

test_that("each default model is a parsnip model_spec", {
  for (nm in names(.default_models)) {
    expect_s3_class(.default_models[[nm]], "model_spec")
  }
})

test_that("all default models are set to regression mode", {
  for (nm in names(.default_models)) {
    expect_equal(.default_models[[nm]]$mode, "regression",
                 info = paste("Model:", nm))
  }
})

test_that("default models use expected engines", {
  engine_map <- c(
    Elast = "glmnet", PLS = "mixOmics", RF = "rangerts",
    XGboost = "xgboost", BART = "dbarts", Cubist = "Cubist",
    NNETAR = "nnetar", DFM = "dfms"
  )
  for (nm in names(engine_map)) {
    expect_equal(.default_models[[nm]]$engine, engine_map[[nm]],
                 info = paste("Model:", nm))
  }
  # the ARIMAX kept its engine in the extended suite (0.0.9.7)
  expect_equal(.extended_models$AR$engine, "auto_arima")
})
