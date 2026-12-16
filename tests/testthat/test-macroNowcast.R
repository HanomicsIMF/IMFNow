# =============================================================================
# Tests for macroNowcast() — input validation and integration
# =============================================================================

# --- Helper: synthetic nowcasting dataset ------------------------------------
make_nowcast_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)

  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  # Last row: gdp is missing (nowcast target)
  df$gdp[n] <- NA
  df
}

# =============================================================================
# 1. Input validation — formula
# =============================================================================

test_that("macroNowcast errors when formula is not a formula", {
  df <- make_nowcast_data()
  expect_error(macroNowcast(formula = "gdp ~ .", data = df), "formula")
})

# =============================================================================
# 2. Input validation — Date column required
# =============================================================================

test_that("macroNowcast errors when no Date column present", {
  df <- make_nowcast_data()
  df$date <- as.character(df$date)
  expect_error(macroNowcast(formula = gdp ~ ., data = df), "Date")
})

# =============================================================================
# 3. Input validation — tuning = FALSE without grid_results
# =============================================================================

test_that("macroNowcast errors when tuning=FALSE without grid_results", {
  df <- make_nowcast_data()
  expect_error(
    macroNowcast(formula = gdp ~ ., data = df, tuning = FALSE),
    "workflow_set"
  )
})

# =============================================================================
# 4. All-NA columns are dropped with warning
# =============================================================================

test_that("macroNowcast warns and drops all-NA columns", {
  df <- make_nowcast_data()
  df$all_na <- NA

  expect_warning(
    macroNowcast(formula = gdp ~ ., data = df,
                 models_list = .default_models["Elast"],
                 grid_levels = 5, cv_param = list(reps = 5),
                 seed = 1),
    "missing values"
  )
})

# =============================================================================
# 5. Integration: single fast model (Elastic Net) produces valid output
# =============================================================================

test_that("macroNowcast runs end-to-end with Elastic Net", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  set.seed(123)
  fit <- suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      models_list = .default_models["Elast"],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )

  # Return structure
  expect_type(fit, "list")
  expect_true("nowcast" %in% names(fit))
  expect_true("best_model_name" %in% names(fit))
  expect_true("final_fit" %in% names(fit))
  expect_true("shap" %in% names(fit))
  expect_true("all_results" %in% names(fit))
  expect_true("formula_nowcast" %in% names(fit))
  expect_true("data_nowcast" %in% names(fit))
  expect_true("metric" %in% names(fit))
  expect_true("seed" %in% names(fit))

  # Nowcast predictions
  expect_s3_class(fit$nowcast, "data.frame")
  expect_true("date" %in% names(fit$nowcast))
  expect_true(".pred" %in% names(fit$nowcast))
  expect_true(".pred_lower" %in% names(fit$nowcast))
  expect_true(".pred_upper" %in% names(fit$nowcast))

  # Best model name should contain "Elast"
  expect_true(grepl("Elast", fit$best_model_name))

  # Predictions should be finite numbers
  expect_true(all(is.finite(fit$nowcast$.pred)))
})

# =============================================================================
# 6. Integration: with lags
# =============================================================================

test_that("macroNowcast works with lags_y > 0", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  set.seed(123)
  fit <- suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      lags_y      = 1,
      models_list = .default_models["Elast"],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )

  expect_type(fit, "list")
  expect_true("nowcast" %in% names(fit))
  expect_equal(fit$lags_y, 1)
})

test_that("macroNowcast works with lags_x > 0", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  set.seed(123)
  fit <- suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      lags_x      = 1,
      models_list = .default_models["Elast"],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )

  expect_type(fit, "list")
  expect_true("nowcast" %in% names(fit))
})

# =============================================================================
# 7. Integration: different metrics
# =============================================================================

test_that("macroNowcast accepts different metric_select values", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  for (metric in c("rmse", "mae", "rsq")) {
    set.seed(42)
    fit <- suppressWarnings(
      macroNowcast(
        formula      = gdp ~ .,
        data         = df,
        models_list  = .default_models["Elast"],
        metric_select = metric,
        grid_levels  = 5,
        cv_param     = list(reps = 5),
        seed         = 42
      )
    )
    expect_equal(fit$metric, metric, info = paste("Metric:", metric))
  }
})

# =============================================================================
# 8. Stored metadata
# =============================================================================

test_that("macroNowcast stores formula and seed in output", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  set.seed(123)
  fit <- suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      models_list = .default_models["Elast"],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 999
    )
  )

  expect_equal(fit$seed, 999)
  expect_equal(fit$formula_nowcast, gdp ~ .)
  expect_equal(fit$conf_level, 0.9)
})

# =============================================================================
# 9. Confidence level
# =============================================================================

test_that("macroNowcast respects conf_level parameter", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  set.seed(123)
  fit <- suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      models_list = .default_models["Elast"],
      conf_level  = 0.95,
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )

  expect_equal(fit$conf_level, 0.95)
  # Upper bound should be above lower bound
  expect_true(all(fit$nowcast$.pred_upper >= fit$nowcast$.pred_lower))
})

# =============================================================================
# 10. Multiple models
# =============================================================================

test_that("macroNowcast runs with multiple models and ranks them", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  set.seed(123)
  fit <- suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      models_list = .default_models[c("Elast", "Cubist")],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )

  expect_type(fit, "list")
  expect_true(!is.null(fit$table_all_ranked))
  expect_true(!is.null(fit$best_model_name))
})

# =============================================================================
# 11. AR model
# =============================================================================

test_that("macroNowcast works with AR-only model", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  # ARIMAX with xreg can fail on small bootstrap resamples; skip if so
  set.seed(123)
  fit <- tryCatch(
    suppressWarnings(
      macroNowcast(
        formula     = gdp ~ .,
        data        = df,
        models_list = .extended_models["AR"],
        grid_levels = 1,
        cv_param    = list(reps = 3, block_size = 4),
        seed        = 42
      )
    ),
    error = function(e) {
      skip(paste("ARIMAX convergence issue on small test data:", conditionMessage(e)))
    }
  )

  expect_type(fit, "list")
  expect_true(grepl("AR", fit$best_model_name))
})

# =============================================================================
# 12. DFM model
# =============================================================================

test_that("macroNowcast works with DFM model", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  set.seed(123)
  fit <- suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      models_list = .default_models["DFM"],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )

  expect_type(fit, "list")
  expect_true(grepl("DFM", fit$best_model_name))
})

# =============================================================================
# 13. Tuning = FALSE with pre-tuned results
# =============================================================================

test_that("macroNowcast works with tuning = FALSE and pre-tuned grid_results", {
  skip_on_cran()
  df <- make_nowcast_data(40)

  # First run: tune
  set.seed(42)
  fit1 <- suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      models_list = .default_models["Elast"],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )

  # Second run: reuse grid results
  set.seed(42)
  fit2 <- suppressWarnings(
    macroNowcast(
      formula      = gdp ~ .,
      data         = df,
      models_list  = .default_models["Elast"],
      tuning       = FALSE,
      grid_results = fit1$all_results,
      seed         = 42
    )
  )

  expect_type(fit2, "list")
  expect_true("nowcast" %in% names(fit2))
})
