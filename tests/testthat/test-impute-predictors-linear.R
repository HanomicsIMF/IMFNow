# =============================================================================
# Tests for impute_predictors_linear()
# =============================================================================
# This file replaces the former test-diagnose-missingness.R. The old
# diagnose_missingness() helper produced a missingness summary and an optional
# heatmap but did not impute. Imputation is now done inline by
# impute_predictors_linear() (for the ARIMAX route in macroNowcast) and by
# recipes::step_impute_linear() (for every other model family); the tests below
# cover the standalone helper.

# --- Helpers -----------------------------------------------------------------

make_panel <- function(trailing_NAs = FALSE, all_NA_col = FALSE) {
  set.seed(42)
  x1 <- seq_len(20)
  df <- data.frame(
    date = seq(as.Date("2020-01-01"), by = "quarter", length.out = 20),
    x1   = x1,
    x2   = 2 * x1 + rnorm(20, sd = 0.1),
    x3   = -1 * x1 + rnorm(20, sd = 0.1)
  )
  if (trailing_NAs) {
    df$x2[20] <- NA
    df$x3[19:20] <- NA
  }
  if (all_NA_col) df$x4 <- NA_real_
  df
}

# =============================================================================
# 1. Trivial case: no NAs returns input unchanged
# =============================================================================

test_that("impute_predictors_linear() is a no-op when there are no NAs", {
  df  <- make_panel(trailing_NAs = FALSE)
  out <- impute_predictors_linear(df)
  expect_equal(out, df)
})

# =============================================================================
# 2. Trailing NAs in predictors are filled in
# =============================================================================

test_that("impute_predictors_linear() fills trailing predictor NAs", {
  df  <- make_panel(trailing_NAs = TRUE)
  expect_true(anyNA(df))
  out <- impute_predictors_linear(df)
  # Date column is preserved verbatim.
  expect_identical(out$date, df$date)
  # x1 was never NA.
  expect_identical(out$x1, df$x1)
  # x2 and x3 should now be complete.
  expect_false(anyNA(out$x2))
  expect_false(anyNA(out$x3))
  # Imputed values should be roughly on the same line as the underlying
  # linear relationship (tolerant: the fit is on noisy data).
  expect_equal(out$x2[20], 2 * out$x1[20], tolerance = 1)
  expect_equal(out$x3[20], -1 * out$x1[20], tolerance = 1)
})

# =============================================================================
# 3. predictor_vars limits which columns are considered
# =============================================================================

test_that("predictor_vars limits which columns are imputed", {
  df  <- make_panel(trailing_NAs = TRUE)
  # Restrict to x2 only — x3 should remain NA in rows 19:20.
  out <- impute_predictors_linear(df, predictor_vars = c("x1", "x2"))
  expect_false(anyNA(out$x2))
  expect_true(all(is.na(out$x3[19:20])))
})

# =============================================================================
# 4. training_rows restricts the fit
# =============================================================================

test_that("training_rows restricts which rows the lm uses for fitting", {
  df  <- make_panel(trailing_NAs = TRUE)
  # Fitting on the first 10 rows only — the imputed value should still be
  # finite and close to the true linear relationship since x1 is just 1:20
  # and the noise is small.
  out <- impute_predictors_linear(df, training_rows = 1:10)
  expect_false(anyNA(out$x2[20]))
})

# =============================================================================
# 5. Falls back to forward fill when no regression is possible
# =============================================================================

test_that("forward fills a row where every predictor is missing, with a warning", {
  # Every predictor is NA in row 20: no regression is possible, so each cell
  # is forward filled from row 19 (the training mean would be used only when
  # nothing precedes the row). See test-multi-missing.R for rows with
  # several gaps and at least one observed predictor.
  df <- make_panel(trailing_NAs = FALSE)
  df$x1[20] <- NA
  df$x2[20] <- NA
  df$x3[20] <- NA
  expect_warning(out <- impute_predictors_linear(df), "no regression possible")
  # Every cell in row 20 is now imputed, from row 19.
  expect_false(anyNA(out[20, c("x1", "x2", "x3")]))
  expect_equal(unlist(out[20, c("x1", "x2", "x3")]), unlist(df[19, c("x1", "x2", "x3")]))
})

# =============================================================================
# 6. data must be a data frame
# =============================================================================

test_that("non-data-frame input errors out", {
  expect_error(impute_predictors_linear(1:10), "data frame")
})

# =============================================================================
# 7. Empty predictor set returns input unchanged
# =============================================================================

test_that("empty predictor_vars returns input unchanged", {
  df  <- make_panel(trailing_NAs = TRUE)
  out <- impute_predictors_linear(df, predictor_vars = character(0))
  expect_equal(out, df)
})

test_that("bounds = TRUE keeps a regressed value inside the column's training range and records the cell", {
  set.seed(3)
  n <- 30
  x1 <- seq_len(n) + rnorm(n, sd = 0.3)
  d <- data.frame(date = seq(as.Date("2015-01-01"), by = "quarter", length.out = n),
                  x1 = x1, x2 = 3 * x1 + rnorm(n, sd = 0.3), x3 = -x1 + rnorm(n, sd = 0.3))
  preds <- c("x1", "x2", "x3")
  train <- 1:(n - 1)
  # the last row is far outside the training rows: the regression extrapolates
  d$x1[n] <- 500; d$x2[n] <- NA; d$x3[n] <- NA
  free <- impute_predictors_linear(d, preds, training_rows = train)
  expect_gt(free$x2[n], max(d$x2[train]))
  expect_null(attr(free, "imputation_bounded"))
  kept <- impute_predictors_linear(d, preds, training_rows = train, bounds = TRUE)
  expect_equal(kept$x2[n], max(d$x2[train]))
  expect_equal(kept$x3[n], min(d$x3[train]))
  bd <- attr(kept, "imputation_bounded")
  expect_identical(sort(bd$column), c("x2", "x3"))
  expect_identical(unique(bd$date), d$date[n])
  expect_equal(bd$value[bd$column == "x2"], free$x2[n])
  expect_equal(bd$bounded[bd$column == "x2"], max(d$x2[train]))
  # a value inside the range is untouched and nothing is recorded
  d2 <- d; d2$x1[n] <- 15
  inside <- impute_predictors_linear(d2, preds, training_rows = train, bounds = TRUE)
  expect_null(attr(inside, "imputation_bounded"))
  expect_equal(inside$x2[n], impute_predictors_linear(d2, preds, training_rows = train)$x2[n])
})
