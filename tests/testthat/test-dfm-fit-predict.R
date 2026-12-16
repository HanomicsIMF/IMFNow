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

# =============================================================================
# 0.0.8.5: in-sample rows are matched wherever they sit in new_data; a row that is not a training row no longer turns every row new
# =============================================================================

test_that("predict_dfm matches the training rows wherever they sit and nowcasts the others", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df[1:55, ], r = 1, p = 1)
  base <- predict_dfm(fit, new_data = df)
  expect_gt(sd(base[1:55]), 0.1)
  # a row that is not a training row (one predictor missing, another moved)
  # between the training rows 30 and 31
  foreign <- df[31, ]
  foreign$x1 <- NA; foreign$x2 <- foreign$x2 + 5
  new <- rbind(df[1:30, ], foreign, df[31:60, ])
  p <- predict_dfm(fit, new_data = new)
  expect_length(p, 61)
  expect_equal(p[1:30], base[1:30])
  expect_equal(p[32:56], base[31:55])
  expect_true(is.finite(p[31]))
  expect_true(all(is.finite(p[57:61])))
  # not a constant, as the block comparison of 0.0.8.4 made it
  expect_gt(sd(p[c(1:30, 32:56)]), 0.1)
  # a subset of the training rows, out of order, gets each row's own value
  sub <- predict_dfm(fit, new_data = df[c(40, 3, 17), ])
  expect_equal(sub, base[c(40, 3, 17)])
})

test_that("the DFM's fitted values and nowcast are not a constant when a historical row is out of the fitted sample", {
  skip_on_cran()
  df <- make_dfm_data(50, 4)
  df$gdp <- df$y; df$y <- NULL
  df$gdp[50] <- NA
  df[20, c("x1", "x2")] <- NA               # a historical row out of the fitted sample
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = df, models_list = .default_models["DFM"],
                 grid_levels = 3, cv_param = list(reps = 4), seed = 3,
                 conf_method = "split", compute_shap = FALSE, difference = "none")))
  expect_false(df$date[20] %in% fit$nowcast$date)
  fitted <- fit$nowcast$.pred[fit$nowcast$date %in% fit$data_fit$date]
  expect_gt(sd(fitted), 0.05 * sd(df$gdp, na.rm = TRUE))
  rc <- fit$diagnostics$refit_check
  expect_false(isTRUE(rc$constant[rc$.model_desc == "normalized_DFM"]))
})

# =============================================================================
# 0.0.8.6: the state space is rebuilt when the object stores none (dfms
# before 1.0), and the fallback warning says why
# =============================================================================

test_that("predict_dfm rebuilds the state space from A, C, Q, R and nowcasts as with the stored one", {
  df <- make_dfm_data(60, 6)
  for (rp in list(c(1, 1), c(1, 4), c(2, 3))) {
    fit <- dfm_fit(y ~ ., data = df[1:55, ], r = rp[1], p = rp[2])
    skip_if(is.null(fit$ss_full), "this dfms stores no state space; the rebuilt path is the only one")
    old <- fit; old$ss_full <- NULL          # what dfms 0.3.0 returns
    ss <- IMFNow:::.dfm_state_space(old)
    expect_true(ss$rebuilt)
    expect_equal(dim(ss$A), c(prod(rp), prod(rp)))
    expect_equal(as.numeric(ss$A[seq_len(rp[1]), , drop = FALSE]), as.numeric(fit$A))
    expect_equal(as.numeric(ss$C[, seq_len(rp[1]), drop = FALSE]), as.numeric(fit$C))
    stored  <- predict_dfm(fit, new_data = df)
    rebuilt <- expect_no_warning(predict_dfm(old, new_data = df))
    expect_equal(rebuilt[1:55], stored[1:55])
    # the stored state space carries the EM's initial state and covariance,
    # the rebuilt one a zero state and the unconditional covariance: after
    # 55 training rows they differ at the third decimal of the nowcast
    expect_equal(rebuilt[56:60], stored[56:60], tolerance = 1e-2)
  }
  # and the rebuilt path responds to the predictors of the new rows
  fit <- dfm_fit(y ~ ., data = df[1:55, ], r = 1, p = 1); fit$ss_full <- NULL
  base <- predict_dfm(fit, new_data = df)
  up <- df; xcols <- paste0("x", 1:6)
  up[56:60, xcols] <- up[56:60, xcols] + 3 * sapply(df[xcols], sd)
  expect_true(all(predict_dfm(fit, new_data = up)[56:60] > base[56:60]))
})

test_that("the fallback warning says why the factor forecast is used", {
  df <- make_dfm_data(60, 5)
  fit <- dfm_fit(y ~ ., data = df[1:55, ], r = 1, p = 1)
  none <- fit; none$ss_full <- NULL; none$Q <- NULL     # nothing to rebuild from
  expect_null(IMFNow:::.dfm_state_space(none))
  rlang::reset_warning_verbosity("imfnow_dfm_smoother_fallback_no_ss")
  expect_warning(p <- predict_dfm(none, new_data = df[56:57, ]),
                 "neither a stored state space nor the matrices .* ignores the predictors")
  expect_length(p, 2)
  expect_true(all(is.finite(p)))
})
