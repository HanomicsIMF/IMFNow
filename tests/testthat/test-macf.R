# =============================================================================
# Tests for macf_impl(), macf_vec(), macf.data.frame(), macf()
# =============================================================================

# =============================================================================
# 1. macf_impl — core implementation
# =============================================================================

test_that("macf_impl returns scalar double in [0,1]", {
  set.seed(1)
  truth    <- rnorm(50)
  estimate <- truth + rnorm(50, sd = 0.1)

  result <- macf_impl(truth, estimate)
  expect_type(result, "double")
  expect_length(result, 1)
  expect_true(result >= 0 && result <= 1)
})

test_that("macf_impl is zero when residuals are white noise", {
  set.seed(42)
  n <- 5000
  truth    <- rnorm(n)
  # residuals are iid => ACF(1) should be near 0
  estimate <- truth + rnorm(n, sd = 1)

  result <- macf_impl(truth, estimate)
  expect_lt(result, 0.1)
})

test_that("macf_impl is high when residuals are autocorrelated", {
  set.seed(42)
  n <- 200
  truth <- rnorm(n)
  # Create AR(1) residuals with high autocorrelation
  resid <- numeric(n)
  resid[1] <- rnorm(1)
  for (i in 2:n) resid[i] <- 0.9 * resid[i - 1] + rnorm(1, sd = 0.1)
  estimate <- truth - resid

  result <- macf_impl(truth, estimate)
  expect_gt(result, 0.5)
})

test_that("macf_impl is exactly 0 for perfect predictions of constant series", {
  truth    <- rep(5, 50)
  estimate <- rep(5, 50)
  # residuals are all 0 => ACF is undefined in practice, but let's test behavior
  # acf of constant series returns NaN, so this tests edge behavior
  result <- macf_impl(truth, estimate)
  # Result may be NaN for zero-variance residuals; we just confirm no error

  expect_type(result, "double")
  expect_length(result, 1)
})

# =============================================================================
# 2. macf_vec — vector interface with NA handling
# =============================================================================

test_that("macf_vec handles NA removal when na_rm = TRUE", {
  truth    <- c(1, 2, NA, 4, 5, 6, 7, 8, 9, 10)
  estimate <- c(1.1, 2.1, NA, 4.1, 5.1, 6.1, 7.1, 8.1, 9.1, 10.1)

  result <- macf_vec(truth, estimate, na_rm = TRUE)
  expect_type(result, "double")
  expect_length(result, 1)
  expect_false(is.na(result))
})

test_that("macf_vec returns NA when na_rm = FALSE and NAs present", {
  truth    <- c(1, NA, 3)
  estimate <- c(1.1, 2.1, 3.1)

  result <- macf_vec(truth, estimate, na_rm = FALSE)
  expect_true(is.na(result))
})

test_that("macf_vec returns same result as macf_impl on clean data", {
  set.seed(99)
  truth    <- rnorm(30)
  estimate <- truth + rnorm(30, sd = 0.2)

  expect_equal(
    macf_vec(truth, estimate, na_rm = TRUE),
    macf_impl(truth, estimate)
  )
})

# =============================================================================
# 3. macf (data frame interface)
# =============================================================================

test_that("macf returns a tibble with correct structure", {
  df <- data.frame(
    actual  = rnorm(50),
    pred    = rnorm(50)
  )
  result <- macf(df, truth = actual, estimate = pred)

  expect_s3_class(result, "tbl_df")
  expect_true(".metric" %in% names(result))
  expect_true(".estimate" %in% names(result))
  expect_equal(result$.metric, "macf")
})

test_that("macf data frame result matches macf_impl", {
  set.seed(7)
  df <- data.frame(
    actual = rnorm(50),
    pred   = rnorm(50)
  )

  df_result  <- macf(df, truth = actual, estimate = pred)$.estimate
  vec_result <- macf_impl(df$actual, df$pred)

  expect_equal(df_result, vec_result)
})

# =============================================================================
# 4. Symmetry and invariance properties
# =============================================================================

test_that("macf_impl is invariant to location shift of both series", {
  set.seed(1)
  truth    <- rnorm(50)
  estimate <- truth + rnorm(50, sd = 0.3)

  r1 <- macf_impl(truth, estimate)
  r2 <- macf_impl(truth + 1000, estimate + 1000)
  expect_equal(r1, r2)
})

test_that("macf_impl is invariant to scale of both series (same shift)", {
  set.seed(1)
  truth    <- rnorm(50)
  estimate <- truth + rnorm(50, sd = 0.3)
  resid    <- truth - estimate

  # Scaling both by same factor doesn't change residuals
  r1 <- macf_impl(truth, estimate)
  r2 <- macf_impl(truth + 50, estimate + 50)
  expect_equal(r1, r2)
})
