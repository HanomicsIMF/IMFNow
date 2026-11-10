# =============================================================================
# Tests for cv_plan_custom()
# =============================================================================

# --- Helper: small training tibble -------------------------------------------
make_train_data <- function(n = 40) {
  dplyr::tibble(
    date = seq(as.Date("2010-01-01"), by = "quarter", length.out = n),
    gdp  = rnorm(n, 100, 5),
    cpi  = rnorm(n, 2, 0.5),
    ip   = rnorm(n, 50, 10)
  )
}

# =============================================================================
# 1. Return structure
# =============================================================================

test_that("cv_plan_custom returns an rsample rset object", {
  set.seed(42)
  data_train <- make_train_data(40)
  cv <- cv_plan_custom(data_train, reps = 5, block_size = 8)

  expect_s3_class(cv, "rset")
  expect_true("splits" %in% names(cv))
})

test_that("cv_plan_custom creates the expected number of resamples", {
  set.seed(42)
  data_train <- make_train_data(40)
  cv <- cv_plan_custom(data_train, reps = 5, block_size = 8)

  expect_equal(nrow(cv), 5)
})

# =============================================================================
# 2. Split sizes (circular block bootstrap: train = n-4, assess = 4)
# =============================================================================

test_that("each split has assessment size of min(block_size, 4)", {
  set.seed(42)
  data_train <- make_train_data(40)
  # block_size = 8 > 4, so assess = 4
  cv <- cv_plan_custom(data_train, reps = 5, block_size = 8)
  for (i in 1:nrow(cv)) {
    expect_equal(nrow(rsample::assessment(cv$splits[[i]])), 4)
  }

  # block_size = 3 (after cap), so assess = 3
  set.seed(42)
  small_data <- make_train_data(12)  # max_block_size = floor(12/4) = 3
  cv_small <- cv_plan_custom(small_data, reps = 3, block_size = 4)
  for (i in 1:nrow(cv_small)) {
    expect_equal(nrow(rsample::assessment(cv_small$splits[[i]])), 3)
  }
})

test_that("each split has analysis size of n_obs - assess_size", {
  set.seed(42)
  n <- 40
  data_train <- make_train_data(n)
  cv <- cv_plan_custom(data_train, reps = 5, block_size = 8)

  for (i in 1:nrow(cv)) {
    analysis_data <- rsample::analysis(cv$splits[[i]])
    expect_equal(nrow(analysis_data), n - 4)
  }
})

# =============================================================================
# 3. Explicit vs auto block size
# =============================================================================

test_that("explicit block_size is respected (no error)", {
  set.seed(42)
  data_train <- make_train_data(40)
  expect_no_error(cv_plan_custom(data_train, reps = 3, block_size = 5))
})

test_that("auto block_size works when block_size = NULL", {
  set.seed(42)
  data_train <- make_train_data(40)
  expect_no_error(cv_plan_custom(data_train, reps = 3, block_size = NULL))
})

test_that("block_size is capped to n/4", {
  set.seed(42)
  n <- 20
  data_train <- make_train_data(n)
  # block_size = 10 > floor(20/4) = 5, should be capped
  cv <- cv_plan_custom(data_train, reps = 3, block_size = 10)
  # Should still produce valid splits (no error)
  expect_equal(nrow(cv), 3)
  for (i in 1:nrow(cv)) {
    expect_equal(nrow(rsample::assessment(cv$splits[[i]])), 4)
  }
})

# =============================================================================
# 4. Reproducibility with same seed
# =============================================================================

test_that("same seed produces identical CV splits", {
  data_train <- make_train_data(40)

  set.seed(123)
  cv1 <- cv_plan_custom(data_train, reps = 5, block_size = 8)

  set.seed(123)
  cv2 <- cv_plan_custom(data_train, reps = 5, block_size = 8)

  for (i in 1:nrow(cv1)) {
    a1 <- rsample::assessment(cv1$splits[[i]])
    a2 <- rsample::assessment(cv2$splits[[i]])
    expect_equal(a1, a2)
  }
})

# =============================================================================
# 5. Circular block structure
# =============================================================================

test_that("assessment observations are contiguous (circular block)", {
  set.seed(42)
  n <- 40
  data_train <- make_train_data(n)
  cv <- cv_plan_custom(data_train, reps = 10, block_size = 8)

  for (i in 1:nrow(cv)) {
    assess_data <- rsample::assessment(cv$splits[[i]])
    # The 4 assessment rows should have consecutive dates (quarterly)
    date_diffs <- diff(assess_data$date)
    # Allow for circular wrapping: diffs should be ~91 days (one quarter)
    # or a large negative jump (wrapping from end to start)
    expect_true(all(date_diffs > 0 | date_diffs < -1000),
                info = paste("Split", i, "has non-contiguous assessment dates"))
  }
})

# =============================================================================
# 6. Minimum viable data
# =============================================================================

test_that("works with smallest viable dataset", {
  set.seed(42)
  # n=12: max_block_size = 3, block_size capped to 3, assess = 3, train = 9
  data_train <- make_train_data(12)
  cv <- cv_plan_custom(data_train, reps = 2, block_size = 4)
  expect_equal(nrow(cv), 2)
  expect_equal(nrow(rsample::assessment(cv$splits[[1]])), 3)
  expect_equal(nrow(rsample::analysis(cv$splits[[1]])), 9)
})

# =============================================================================
# 7. Different reps values
# =============================================================================

test_that("single rep works", {
  set.seed(42)
  data_train <- make_train_data(40)
  cv <- cv_plan_custom(data_train, reps = 1, block_size = 8)
  expect_equal(nrow(cv), 1)
})

test_that("large reps value works", {
  set.seed(42)
  data_train <- make_train_data(40)
  cv <- cv_plan_custom(data_train, reps = 50, block_size = 8)
  expect_equal(nrow(cv), 50)
})

# =============================================================================
# 8. Non-numeric columns are handled
# =============================================================================

test_that("data with character columns still works with explicit block_size", {
  set.seed(42)
  data_train <- dplyr::tibble(
    date   = seq(as.Date("2010-01-01"), by = "quarter", length.out = 20),
    label  = sample(letters, 20, replace = TRUE),
    value  = rnorm(20)
  )
  expect_no_error(cv_plan_custom(data_train, reps = 3, block_size = 5))
})

# =============================================================================
# 9. No data leakage between training and assessment
# =============================================================================

test_that("assessment observations do not appear in the training set", {
  set.seed(42)
  n <- 40
  data_train <- make_train_data(n)
  cv <- cv_plan_custom(data_train, reps = 5, block_size = 8)

  for (i in 1:nrow(cv)) {
    train_dates  <- rsample::analysis(cv$splits[[i]])$date
    assess_dates <- rsample::assessment(cv$splits[[i]])$date
    overlap <- intersect(as.character(train_dates), as.character(assess_dates))
    expect_equal(length(overlap), 0,
                 info = paste("Split", i, "has training/assessment date overlap"))
  }
})

# =============================================================================
# 10. depvar argument for optimal block length
# =============================================================================

test_that("depvar argument is accepted without error", {
  set.seed(42)
  data_train <- make_train_data(40)
  expect_no_error(cv_plan_custom(data_train, reps = 3, block_size = NULL, depvar = "gdp"))
})
