# =============================================================================
# Tests for train_test_split()
# =============================================================================

# --- Helper: synthetic time series data frame --------------------------------
make_ts_df <- function(n = 20, start = as.Date("2020-01-01"), by = "quarter") {
  dates <- seq(start, by = by, length.out = n)
  data.frame(
    date = dates,
    gdp  = rnorm(n, 100, 5),
    cpi  = rnorm(n, 2, 0.5),
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# 1. Basic functionality
# =============================================================================

test_that("proportion split returns correct structure", {
  df <- make_ts_df(20)
  res <- train_test_split(df, split = 0.8)

  expect_type(res, "list")
  expect_named(res, c("train", "test", "split_date", "n_train", "n_test"))
  expect_s3_class(res$train, "data.frame")
  expect_s3_class(res$test, "data.frame")
  expect_s3_class(res$split_date, "Date")
  expect_equal(res$n_train + res$n_test, nrow(df))
})

test_that("proportion split produces correct sizes", {
  df <- make_ts_df(20)
  res <- train_test_split(df, split = 0.8)

  expect_equal(res$n_train, floor(20 * 0.8))
  expect_equal(res$n_test, 20 - floor(20 * 0.8))
})

test_that("count-based split holds out correct number", {
  df <- make_ts_df(20)
  res <- train_test_split(df, split = 5)

  expect_equal(res$n_test, 5)
  expect_equal(res$n_train, 15)
})

test_that("date-based split works correctly", {
  df <- make_ts_df(20, start = as.Date("2020-01-01"), by = "quarter")
  split_date <- as.Date("2022-01-01")
  res <- train_test_split(df, split = split_date)

  expect_true(all(res$train$date <= split_date))
  expect_true(all(res$test$date > split_date))
  expect_equal(res$split_date, max(res$train$date))
})

# =============================================================================
# 2. Data ordering
# =============================================================================

test_that("unsorted data is sorted by date before splitting", {
  df <- make_ts_df(20)
  shuffled <- df[sample(nrow(df)), ]
  res <- train_test_split(shuffled, split = 0.8)

  expect_true(all(diff(res$train$date) > 0))
  expect_true(all(diff(res$test$date) > 0))
  expect_true(max(res$train$date) < min(res$test$date))
})

# =============================================================================
# 3. Train and test are non-overlapping and exhaustive
# =============================================================================

test_that("train and test together contain all rows", {
  df <- make_ts_df(20)
  res <- train_test_split(df, split = 0.75)

  combined <- rbind(res$train, res$test)
  combined <- combined[order(combined$date), ]
  df_sorted <- df[order(df$date), ]
  expect_equal(combined$date, df_sorted$date)
})

# =============================================================================
# 4. Edge cases for split values
# =============================================================================

test_that("split = 1 holds out exactly 1 observation", {
  df <- make_ts_df(10)
  res <- train_test_split(df, split = 1)

  expect_equal(res$n_test, 1)
  expect_equal(res$n_train, 9)
})

test_that("split close to 0 still leaves >= 2 training obs", {
  df <- make_ts_df(10)
  # 0.2 * 10 = 2 training obs
  res <- train_test_split(df, split = 0.2)
  expect_gte(res$n_train, 2)
})

test_that("split = n-1 errors (training set < 2)", {
  df <- make_ts_df(3)
  expect_error(train_test_split(df, split = 2), "at least 2 observations")
})

# =============================================================================
# 5. Input validation
# =============================================================================

test_that("error when no Date column present", {
  df <- data.frame(x = 1:10, y = rnorm(10))
  expect_error(train_test_split(df, split = 0.5), "Date")
})

test_that("error when split is negative", {
  df <- make_ts_df(10)
  expect_error(train_test_split(df, split = -1), "positive")
})

test_that("error when split is non-numeric and non-Date", {
  df <- make_ts_df(10)
  expect_error(train_test_split(df, split = "half"), "numeric.*Date")
})

test_that("error when count split >= nrow(data)", {
  df <- make_ts_df(10)
  expect_error(train_test_split(df, split = 10), "less than the total")
})

test_that("error when date split is before all data", {
  df <- make_ts_df(10, start = as.Date("2020-01-01"))
  expect_error(train_test_split(df, split = as.Date("2019-01-01")), "before all observations")
})

test_that("error when date split is after all data", {
  df <- make_ts_df(10, start = as.Date("2020-01-01"))
  expect_error(train_test_split(df, split = as.Date("2030-01-01")), "after all observations")
})

# =============================================================================
# 6. Depvar warnings
# =============================================================================

test_that("warning when depvar not found in data", {
  df <- make_ts_df(10)
  expect_warning(train_test_split(df, split = 0.8, depvar = "nonexistent"), "not found")
})

test_that("warning when depvar is entirely NA in test set", {
  df <- make_ts_df(10)
  df$gdp[9:10] <- NA
  expect_warning(train_test_split(df, split = 0.8, depvar = "gdp"), "entirely missing")
})

test_that("no warning when depvar has some non-NA values in test set", {
  df <- make_ts_df(10)
  expect_silent(train_test_split(df, split = 0.8, depvar = "gdp"))
})

# =============================================================================
# 7. Tibble input
# =============================================================================

test_that("tibble input is handled correctly", {
  df <- dplyr::tibble(
    date = seq(as.Date("2020-01-01"), by = "month", length.out = 20),
    value = rnorm(20)
  )
  res <- train_test_split(df, split = 0.8)
  expect_equal(res$n_train + res$n_test, 20)
})

# =============================================================================
# 8. Multiple Date columns
# =============================================================================

test_that("uses first Date column when multiple exist", {
  df <- data.frame(
    date1 = seq(as.Date("2020-01-01"), by = "month", length.out = 10),
    date2 = seq(as.Date("2021-01-01"), by = "month", length.out = 10),
    x = rnorm(10)
  )
  res <- train_test_split(df, split = 0.5)
  expect_equal(res$n_train, 5)
  expect_true(max(res$train$date1) < min(res$test$date1))
})
