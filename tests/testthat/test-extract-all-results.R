# =============================================================================
# Tests for extract_all_results()
# =============================================================================

# These tests depend on a successful macroNowcast run, so they are integration
# tests and skip on CRAN.

# --- Helper: run a minimal nowcast for testing -------------------------------
run_minimal_nowcast <- function() {
  set.seed(42)
  n <- 40
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))

  df <- data.frame(
    date = dates,
    gdp  = gdp,
    cpi  = rnorm(n, 2, 0.3),
    ip   = rnorm(n, 50, 5)
  )
  df$gdp[n] <- NA

  suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      models_list = .default_models[c("Elast", "Cubist")],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )
}

# =============================================================================
# 1. Return structure
# =============================================================================

test_that("extract_all_results returns a data frame with correct columns", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  expect_s3_class(res, "data.frame")
  expect_true(".model_desc" %in% names(res))
  expect_true("date" %in% names(res))
  expect_true(".pred" %in% names(res))
  expect_true(".pred_lower" %in% names(res))
  expect_true(".pred_upper" %in% names(res))
})

# =============================================================================
# 2. Ensemble row is present
# =============================================================================

test_that("extract_all_results includes an Ensemble model", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  model_names <- unique(res$.model_desc)
  expect_true("Ensemble" %in% model_names)
})

# =============================================================================
# 3. All requested models are present
# =============================================================================

test_that("extract_all_results includes all individual models", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  model_names <- unique(res$.model_desc)
  # Should have at least Elast, Cubist, and Ensemble
  expect_gte(length(model_names), 3)
})

# =============================================================================
# 4. Subset of models via model_names parameter
# =============================================================================

test_that("extract_all_results works with a single model name", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  best <- fit$best_model_name

  res <- suppressWarnings(extract_all_results(fit, model_names = best))

  model_names <- unique(res$.model_desc)
  # Should have the single model + Ensemble
  expect_true(any(grepl(gsub("normalized_", "", best), model_names)))
})

# =============================================================================
# 5. Predictions are numeric and finite
# =============================================================================

test_that("extract_all_results predictions are finite", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  expect_true(all(is.finite(res$.pred)))
})

# =============================================================================
# 6. Confidence intervals are ordered correctly
# =============================================================================

test_that("pred_lower <= pred <= pred_upper", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  expect_true(all(res$.pred_lower <= res$.pred, na.rm = TRUE))
  expect_true(all(res$.pred <= res$.pred_upper, na.rm = TRUE))
})

# =============================================================================
# 7. Date column is of class Date
# =============================================================================

test_that("extract_all_results date column is Date class", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  expect_s3_class(res$date, "Date")
})

# =============================================================================
# 8. Multi-level confidence intervals
# =============================================================================

test_that("extract_all_results returns conf_level column", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  expect_true("conf_level" %in% names(res))
})

test_that("extract_all_results returns intervals at all default confidence levels", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  expected_levels <- c(0.80, 0.90, 0.95, 0.99)
  actual_levels   <- sort(unique(res$conf_level))
  for (cl in expected_levels) {
    expect_true(cl %in% actual_levels,
                info = paste("Missing confidence level:", cl))
  }
})

test_that("wider confidence levels produce wider intervals", {
  skip_on_cran()
  fit <- run_minimal_nowcast()
  res <- suppressWarnings(extract_all_results(fit))

  # For the Ensemble model, the 99% interval should be at least as wide as the 80% interval
  ens <- res %>% dplyr::filter(.model_desc == "Ensemble")
  if (nrow(ens) > 0 && all(c(0.80, 0.99) %in% ens$conf_level)) {
    width_80 <- mean(ens$.pred_upper[ens$conf_level == 0.80] - ens$.pred_lower[ens$conf_level == 0.80], na.rm = TRUE)
    width_99 <- mean(ens$.pred_upper[ens$conf_level == 0.99] - ens$.pred_lower[ens$conf_level == 0.99], na.rm = TRUE)
    expect_true(width_99 >= width_80)
  }
})
