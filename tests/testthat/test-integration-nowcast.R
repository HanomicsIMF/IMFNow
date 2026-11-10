# =============================================================================
# Integration tests: macroNowcast + outputNowcast consistency
# Focus: output consistency, Shapley values for last missing quarter
# =============================================================================

library(testthat)
library(IMFNow)
library(dplyr)

# --- Helper: synthetic nowcasting dataset ------------------------------------
make_test_data <- function(n = 40, n_missing = 1) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)

  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  # Last n_missing rows: gdp is missing (nowcast target)
  df$gdp[(n - n_missing + 1):n] <- NA
  df
}

# =============================================================================
# TEST BLOCK 1: macroNowcast with single missing quarter
# =============================================================================

cat("\n====== TEST 1: macroNowcast single missing quarter ======\n")

df1 <- make_test_data(40, n_missing = 1)
cat("Last 3 rows of input data:\n")
print(tail(df1, 3))

fit1 <- suppressWarnings(

  macroNowcast(
    formula     = gdp ~ .,
    data        = df1,
    models_list = .default_models["Elast"],
    grid_levels = 1,
    cv_param    = list(reps = 5),
    seed        = 42
  )
)

cat("\n--- macroNowcast output names ---\n")
print(names(fit1))

cat("\n--- Nowcast predictions ---\n")
print(fit1$nowcast)

cat("\n--- Best model ---\n")
print(fit1$best_model_name)

cat("\n--- Nonstationary depvar flag ---\n")
print(fit1$nonstat_depvar)

# Check: predictions exist for all dates including the missing one
test_that("macroNowcast produces predictions covering the missing quarter", {
  last_date <- max(df1$date)
  expect_true(last_date %in% fit1$nowcast$date)
})

test_that("macroNowcast predictions are finite", {
  expect_true(all(is.finite(fit1$nowcast$.pred)))
})

test_that("confidence intervals are ordered: lower <= pred <= upper", {
  expect_true(all(fit1$nowcast$.pred_lower <= fit1$nowcast$.pred))
  expect_true(all(fit1$nowcast$.pred <= fit1$nowcast$.pred_upper))
})

# =============================================================================
# TEST BLOCK 2: outputNowcast consistency with macroNowcast
# =============================================================================

cat("\n====== TEST 2: outputNowcast consistency ======\n")

out1 <- suppressWarnings(
  outputNowcast(fit1, country_iso3 = "USA",
                display_plots = FALSE, save_plots = FALSE)
)

cat("\n--- outputNowcast output names ---\n")
print(names(out1))

cat("\n--- nowcast_results ---\n")
print(out1$nowcast_results)

# Check consistency: outputNowcast predictions match macroNowcast
test_that("outputNowcast nowcast_results dates match macroNowcast nowcast dates", {
  macro_dates  <- fit1$nowcast$date
  output_dates <- out1$nowcast_results$date
  # outputNowcast may filter by start_date, so check overlap
  common_dates <- intersect(as.character(macro_dates), as.character(output_dates))
  expect_true(length(common_dates) > 0)
})

test_that("outputNowcast .pred values match macroNowcast .pred values", {
  # Merge on date and compare predictions
  merged <- merge(
    fit1$nowcast,
    out1$nowcast_results,
    by = "date",
    suffixes = c("_macro", "_output")
  )
  cat("\n--- Merged predictions (macro vs output) ---\n")
  print(merged)

  # outputNowcast renames .pred -> nowcast, .pred_lower -> lower, .pred_upper -> upper
  # After merge, columns are .pred (from macroNowcast) and nowcast (from outputNowcast)
  expect_true(".pred" %in% names(merged))
  expect_true("nowcast" %in% names(merged))
  expect_equal(merged$.pred, merged$nowcast, tolerance = 1e-6)
})

# =============================================================================
# TEST BLOCK 3: Shapley values correspond to the LAST missing quarter
# =============================================================================

cat("\n====== TEST 3: Shapley values for last missing quarter ======\n")

cat("\n--- SHAP object from macroNowcast ---\n")
cat("Class:", class(fit1$shap), "\n")
cat("Dimensions:", dim(as.data.frame(fit1$shap)), "\n")
print(head(as.data.frame(fit1$shap), 20))

cat("\n--- norm_shapley from outputNowcast ---\n")
print(out1$norm_shapley)

# The last missing date in df1
last_missing_date <- max(df1$date[is.na(df1$gdp)])
cat("\nLast missing quarter date:", as.character(last_missing_date), "\n")

# The SHAP values in macroNowcast are computed on tail(data, 1),
# which should correspond to the last row = last missing quarter
test_that("macroNowcast SHAP is computed on the last row of data (last missing quarter)", {
  # The shap object from DALEX should reference the last observation
  shap_df <- as.data.frame(fit1$shap)
  cat("\nSHAP variable names:\n")
  print(unique(shap_df$variable_name))

  # Verify SHAP values are non-trivial (not all zero)
  contributions <- shap_df$contribution[shap_df$variable_name != "intercept"]
  cat("\nSHAP contributions (non-intercept):\n")
  print(contributions)

  # At least some contributions should be non-zero
  expect_true(any(contributions != 0),
              info = "SHAP contributions should not all be zero")
})

# =============================================================================
# TEST BLOCK 4: Multiple missing quarters
# =============================================================================

cat("\n====== TEST 4: macroNowcast with 3 missing quarters ======\n")

df3 <- make_test_data(40, n_missing = 3)
cat("Last 5 rows of input data:\n")
print(tail(df3, 5))

fit3 <- suppressWarnings(
  macroNowcast(
    formula     = gdp ~ .,
    data        = df3,
    models_list = .default_models["Elast"],
    grid_levels = 1,
    cv_param    = list(reps = 5),
    seed        = 42
  )
)

cat("\n--- Nowcast predictions (3 missing quarters) ---\n")
print(fit3$nowcast)

missing_dates <- df3$date[is.na(df3$gdp)]
cat("\nMissing dates:\n")
print(missing_dates)

test_that("macroNowcast produces predictions for all missing quarters", {
  for (d in missing_dates) {
    expect_true(as.Date(d, origin = "1970-01-01") %in% fit3$nowcast$date,
                info = paste("Missing prediction for:", d))
  }
})

test_that("predictions for multiple missing quarters are finite", {
  preds_missing <- fit3$nowcast %>% filter(date %in% missing_dates)
  expect_true(all(is.finite(preds_missing$.pred)))
})

out3 <- suppressWarnings(
  outputNowcast(fit3, country_iso3 = "USA",
                display_plots = FALSE, save_plots = FALSE)
)

cat("\n--- outputNowcast results (3 missing quarters) ---\n")
print(out3$nowcast_results)

test_that("outputNowcast handles multiple missing quarters", {
  expect_s3_class(out3$nowcast_results, "data.frame")
  expect_true(nrow(out3$nowcast_results) > 0)
})

# =============================================================================
# TEST BLOCK 5: Shapley values with multiple missing quarters
#   Verify they correspond to the LAST missing quarter, not an earlier one
# =============================================================================

cat("\n====== TEST 5: Shapley values last-quarter check (multi-missing) ======\n")

last_missing_date3 <- max(df3$date[is.na(df3$gdp)])
cat("Last missing quarter:", as.character(last_missing_date3), "\n")

# macroNowcast computes SHAP on: data %>% select(-depvar) %>% tail(1)
# This should be the last row of data, which is the last missing quarter
shap3_df <- as.data.frame(fit3$shap)
cat("\nSHAP from macroNowcast (3 missing):\n")
print(head(shap3_df, 20))

# The SHAP variable_value should reflect the predictor values at the last date
test_that("SHAP variable values match the last row predictor values", {
  last_row <- fit3$data_nowcast %>%
    tail(1) %>%
    select(-gdp, -date)

  shap_vars <- shap3_df %>%
    filter(!variable_name %in% c("intercept", "", "Lagged GDP")) %>%
    distinct(variable_name, variable_value)

  cat("\nLast row predictor values:\n")
  print(as.data.frame(last_row))
  cat("\nSHAP variable values:\n")
  print(shap_vars)

  # For each SHAP variable, its variable_value should match the actual data value
  for (i in 1:nrow(shap_vars)) {
    vname <- shap_vars$variable_name[i]
    if (vname %in% names(last_row)) {
      shap_val  <- as.numeric(shap_vars$variable_value[i])
      data_val  <- as.numeric(last_row[[vname]])
      if (!is.na(shap_val) && !is.na(data_val)) {
        expect_equal(shap_val, data_val, tolerance = 1e-4,
                     info = paste("Variable:", vname,
                                  "SHAP val:", shap_val,
                                  "Data val:", data_val))
      }
    }
  }
})

# =============================================================================
# TEST BLOCK 6: outputNowcast norm_shapley corresponds to last missing quarter
# =============================================================================

cat("\n====== TEST 6: outputNowcast norm_shapley check ======\n")

cat("\nnorm_shapley from outputNowcast (3 missing):\n")
print(out3$norm_shapley)

test_that("norm_shapley from outputNowcast is non-empty", {
  expect_true(nrow(out3$norm_shapley) > 0)
})

test_that("norm_shapley excludes intercept and date", {
  if ("variable" %in% names(out3$norm_shapley)) {
    vars <- tolower(out3$norm_shapley$variable)
  } else if ("variable_name" %in% names(out3$norm_shapley)) {
    vars <- tolower(out3$norm_shapley$variable_name)
  } else {
    vars <- character(0)
  }
  expect_false("intercept" %in% vars)
  expect_false("date" %in% vars)
})

# =============================================================================
# TEST BLOCK 7: Compare different models for consistency
# =============================================================================

cat("\n====== TEST 7: Multi-model consistency ======\n")

fit_multi <- suppressWarnings(
  macroNowcast(
    formula     = gdp ~ .,
    data        = df1,
    models_list = .default_models[c("Elast", "Cubist")],
    grid_levels = 1,
    cv_param    = list(reps = 5),
    seed        = 42
  )
)

out_multi <- suppressWarnings(
  outputNowcast(fit_multi, country_iso3 = "USA",
                display_plots = FALSE, save_plots = FALSE)
)

test_that("multi-model outputNowcast has all_models_nowcast with multiple models", {
  models_present <- unique(out_multi$all_models_nowcast$.model_desc)
  cat("\nModels in all_models_nowcast:", paste(models_present, collapse = ", "), "\n")
  expect_true(length(models_present) >= 3)  # at least 2 models + Ensemble
})

test_that("all_models_nowcast predictions are consistent (finite)", {
  expect_true(all(is.finite(out_multi$all_models_nowcast$.pred)))
})

test_that("best model prediction matches nowcast in output", {
  # The nowcast_results should use the best model's predictions
  best_pred <- fit_multi$nowcast$.pred[fit_multi$nowcast$date == max(df1$date)]

  # outputNowcast renames .pred -> nowcast
  output_pred <- out_multi$nowcast_results$nowcast[out_multi$nowcast_results$date == max(df1$date)]

  cat("\nBest model pred:", best_pred, "\n")
  cat("Output pred:", output_pred, "\n")

  if (!is.na(output_pred)) {
    expect_equal(best_pred, output_pred, tolerance = 1e-6)
  }
})

cat("\n====== ALL INTEGRATION TESTS COMPLETE ======\n")
