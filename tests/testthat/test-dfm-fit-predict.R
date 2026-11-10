# =============================================================================
# Tests for dfm_fit() and predict_dfm()
# =============================================================================

# --- Helper: synthetic multivariate data with latent factor structure --------
make_dfm_data <- function(n = 60, k = 5) {
  set.seed(42)
  # One latent factor driving all series
  factor <- cumsum(rnorm(n))
  loadings <- runif(k, 0.5, 1.5)

  df <- data.frame(
    date = seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  )

  for (i in 1:k) {
    df[[paste0("x", i)]] <- factor * loadings[i] + rnorm(n, sd = 0.5)
  }
  df$y <- factor * 1.2 + rnorm(n, sd = 0.3)

  df
}

# =============================================================================
# 1. dfm_fit — basic functionality
# =============================================================================

test_that("dfm_fit returns a DFM object", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df, r = 2, p = 1)

  expect_true(inherits(fit, "dfm"))
})

test_that("dfm_fit works with explicit predictor formula", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ x1 + x2 + x3, data = df, r = 2, p = 1)

  expect_true(inherits(fit, "dfm"))
})

test_that("dfm_fit with dot formula uses all non-date columns", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df, r = 2, p = 1)

  # The fitted model should include all x columns plus y
  expect_true(inherits(fit, "dfm"))
})

test_that("dfm_fit respects r (number of factors)", {
  df <- make_dfm_data(60, 5)

  fit1 <- dfm_fit(y ~ ., data = df, r = 1, p = 1)
  fit2 <- dfm_fit(y ~ ., data = df, r = 3, p = 1)

  # Different number of factors should produce different factor matrices
  expect_equal(ncol(fit1$F_pca), 1)
  expect_equal(ncol(fit2$F_pca), 3)
})

test_that("dfm_fit respects p (number of lags)", {
  df <- make_dfm_data(60, 5)

  fit1 <- dfm_fit(y ~ ., data = df, r = 2, p = 1)
  fit2 <- dfm_fit(y ~ ., data = df, r = 2, p = 2)

  # Both should produce valid DFM objects
  expect_true(inherits(fit1, "dfm"))
  expect_true(inherits(fit2, "dfm"))
})

# =============================================================================
# 2. predict_dfm — basic functionality
# =============================================================================

test_that("predict_dfm returns numeric vector", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df, r = 2, p = 1)
  preds <- predict_dfm(fit, new_data = df)

  expect_type(preds, "double")
  expect_true(length(preds) > 0)
})

test_that("predict_dfm length matches input data", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df, r = 2, p = 1)
  preds <- predict_dfm(fit, new_data = df)

  expect_equal(length(preds), nrow(df))
})

test_that("predict_dfm produces reasonable in-sample predictions", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df, r = 2, p = 1)
  preds <- predict_dfm(fit, new_data = df)

  # In-sample predictions should correlate with actual values
  cor_val <- cor(preds, df$y, use = "complete.obs")
  expect_gt(cor_val, 0.5)
})

# =============================================================================
# 3. predict_dfm — out-of-sample forecasting
# =============================================================================

test_that("predict_dfm handles out-of-sample data (more rows)", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df[1:55, ], r = 2, p = 1)

  # new_data has 5 more rows than training
  preds <- predict_dfm(fit, new_data = df)
  expect_equal(length(preds), nrow(df))
})

# =============================================================================
# 4. dfm_fit — additional arguments pass through
# =============================================================================

test_that("dfm_fit passes extra arguments to DFM", {
  df <- make_dfm_data(60, 5)
  # tol and max.iter are valid dfms::DFM arguments
  fit <- dfm_fit(y ~ ., data = df, r = 2, p = 1, tol = 1e-04, max.iter = 500)
  expect_true(inherits(fit, "dfm"))
})

# =============================================================================
# 5. predict_dfm — ragged-edge nowcast conditions on the new rows
# =============================================================================

test_that("dfm_fit stores the information needed to re-estimate", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df, r = 2, p = 1, tol = 1e-04, max.iter = 500)
  meta <- attr(fit, "imfnow")
  expect_equal(meta$r, 2)
  expect_equal(meta$p, 1)
  expect_equal(meta$dots, list(tol = 1e-04, max.iter = 500))
  expect_equal(meta$y_name, "y")
  expect_equal(dim(meta$X_train), c(60, 6))
})

test_that("in-sample predictions equal the rescaled common component (unchanged behaviour)", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df, r = 2, p = 1)
  preds <- predict_dfm(fit, new_data = df)
  st <- as.data.frame(attr(fit$X_imp, "stats"))
  cc <- fit$F_qml %*% t(fit$C)
  manual <- cc[, 1] * st$SD[1] + st$Mean[1]
  expect_equal(preds, as.numeric(manual), tolerance = 1e-10)
})

test_that("new rows are nowcast from their own predictor values", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df[1:55, ], r = 1, p = 1)

  base <- predict_dfm(fit, new_data = df)
  expect_equal(length(base), 60)

  # Shift the predictors of the five new rows upwards: with positive loadings
  # the nowcast must rise. (A plain factor forecast would ignore these
  # values entirely.)
  df_up <- df
  xcols <- paste0("x", 1:5)
  df_up[56:60, xcols] <- df_up[56:60, xcols] + 3 * sapply(df[xcols], sd)
  up <- predict_dfm(fit, new_data = df_up)

  expect_equal(up[1:55], base[1:55])              # in-sample rows untouched
  expect_false(isTRUE(all.equal(up[56:60], base[56:60])))
  expect_true(all(up[56:60] > base[56:60]))
})

test_that("a single new row is nowcast from that row (the jackknife case)", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df[1:55, ], r = 1, p = 1)
  p56 <- predict_dfm(fit, new_data = df[56, , drop = FALSE])
  p57 <- predict_dfm(fit, new_data = df[57, , drop = FALSE])
  expect_length(p56, 1)
  expect_false(isTRUE(all.equal(p56, p57)))
  # and it is consistent with the first new row of a block prediction
  block <- predict_dfm(fit, new_data = df[1:56, ])
  expect_equal(block[56], p56, tolerance = 1e-6)
})

test_that("objects without the training record keep the factor-forecast path", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df[1:55, ], r = 1, p = 1)
  legacy <- fit
  attr(legacy, "imfnow") <- NULL
  st <- as.data.frame(attr(fit$X_imp, "stats"))
  fc <- predict(fit, h = 5)$X_fcst
  expected_new <- as.numeric(fc[, 1] * st$SD[1] + st$Mean[1])
  preds <- predict_dfm(legacy, new_data = df)
  expect_equal(preds[56:60], expected_new, tolerance = 1e-8)
})

test_that("the DFM engine responds to trailing-row predictors inside macroNowcast", {
  skip_on_cran()
  df <- make_dfm_data(50, 4)
  df$gdp <- df$y; df$y <- NULL
  df$gdp[50] <- NA
  fit_fun <- function(d) suppressWarnings(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models["DFM"],
                 grid_levels = 3, cv_param = list(reps = 4), seed = 3,
                 compute_intervals = FALSE, compute_shap = FALSE,
                 difference = "none")
  )
  fit_a <- fit_fun(df)
  df_b <- df
  df_b[50, paste0("x", 1:4)] <- df_b[50, paste0("x", 1:4)] + 3 * sapply(df[paste0("x", 1:4)], sd)
  fit_b <- fit_fun(df_b)
  expect_false(isTRUE(all.equal(tail(fit_a$nowcast$.pred, 1), tail(fit_b$nowcast$.pred, 1))))
})
