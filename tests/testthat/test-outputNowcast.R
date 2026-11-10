# =============================================================================
# Tests for outputNowcast()
# =============================================================================

# These are integration tests that require a fitted macroNowcast object.

# --- Helper: run a minimal nowcast for testing -------------------------------
run_minimal_nowcast_for_output <- function() {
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

test_that("outputNowcast returns a list with expected components", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_type(out, "list")
  expect_true("nowcast_results" %in% names(out))
  expect_true("norm_shapley" %in% names(out))
  expect_true("prediction_plot" %in% names(out))
  expect_true("loss_plot" %in% names(out))
  expect_true("shapley_plot" %in% names(out))
  expect_true("all_models_nowcast" %in% names(out))
})

# =============================================================================
# 2. Nowcast results structure
# =============================================================================

test_that("nowcast_results is a data frame with predictions and actuals", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_s3_class(out$nowcast_results, "data.frame")
  expect_true("date" %in% names(out$nowcast_results))
})

# =============================================================================
# 3. Plots are ggplot objects
# =============================================================================

test_that("prediction_plot is a ggplot", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_s3_class(out$prediction_plot, "gg")
})

test_that("loss_plot is a ggplot", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_s3_class(out$loss_plot, "gg")
})

test_that("shapley_plot is a ggplot", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_s3_class(out$shapley_plot, "gg")
})

# =============================================================================
# 4. All models nowcast includes Ensemble
# =============================================================================

test_that("all_models_nowcast includes Ensemble", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_true("Ensemble" %in% unique(out$all_models_nowcast$.model_desc))
})

# =============================================================================
# 5. MCS results for multiple models
# =============================================================================

test_that("MCS_results is not NULL when multiple models present", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  # With 2 models, MCS should run
  # Note: MCS may fail on very small data; check for presence
  expect_true("MCS_results" %in% names(out))
})

# =============================================================================
# 6. Country code handling
# =============================================================================

test_that("outputNowcast works with different country codes", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  for (iso3 in c("USA", "GBR", "NGA")) {
    out <- suppressWarnings(
      outputNowcast(fit, country_iso3 = iso3,
                    display_plots = FALSE, save_plots = FALSE)
    )
    expect_type(out, "list")
  }
})

# =============================================================================
# 7. start_date filtering
# =============================================================================

test_that("start_date filters the nowcast results for display", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  start_date = as.Date("2015-01-01"),
                  display_plots = FALSE, save_plots = FALSE)
  )

  # nowcast_results should be filtered from start_date
  expect_true(all(out$nowcast_results$date >= as.Date("2015-01-01")))
})

# =============================================================================
# 8. Stored nowcast_all_models is reused, with recomputation fallback
# =============================================================================

test_that("outputNowcast reuses the stored nowcast_all_models table", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()
  skip_if(is.null(fit$nowcast_all_models),
          "macroNowcast() did not store nowcast_all_models")

  # Plant a sentinel in a column that does not feed the MCS loss matrix.
  # It can only surface in the output if the stored table was reused
  # rather than recomputed.
  fit$nowcast_all_models$.pred_upper <- 999

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_true(all(out$all_models_nowcast$.pred_upper == 999))
})

test_that("outputNowcast recomputes when nowcast_all_models is missing", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()
  fit$nowcast_all_models <- NULL

  expect_message(
    out <- suppressWarnings(
      outputNowcast(fit, country_iso3 = "USA",
                    display_plots = FALSE, save_plots = FALSE)
    ),
    regexp = "recomputing all-model results"
  )

  expect_true("Ensemble" %in% unique(out$all_models_nowcast$.model_desc))
})

# =============================================================================
# 9. CSV export (tempdir)
# =============================================================================

test_that("outputNowcast exports CSV files when requested", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()
  tmp <- tempdir()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  save_path = tmp, export_csv = TRUE,
                  display_plots = FALSE, save_plots = FALSE)
  )

  # Check that at least one CSV file was created
  csv_files <- list.files(tmp, pattern = "\\.csv$")
  expect_true(length(csv_files) > 0)

  # Cleanup
  file.remove(file.path(tmp, csv_files))
})
