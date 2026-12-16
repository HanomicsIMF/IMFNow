# =============================================================================
# lags_y > 0 with several nowcast rows (0.0.8.3).
# Background: with two nowcast rows the interval step failed, and with five
# rows the tuning call; reproduced on data_example before the fix.
# =============================================================================

# A stationary target with signal in the predictors, so that the target is
# not differenced (the nowcast and the lag cells are then on one scale) and
# the Elastic Net is not a constant.
.tl_data <- function(n = 40, n_now = 1, seed = 42) {
  set.seed(seed)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  gdp   <- 2 + 3 * (cpi - 2) + 0.2 * (ip - 50) + rnorm(n, 0, 0.5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[seq(n - n_now + 1, n)] <- NA
  df
}

# `$nowcast` holds the prediction rows of every date; the nowcast rows are
# the dates without a target.
.tl_now <- function(fit, df) {
  nc <- fit$nowcast[fit$nowcast$date %in% df$date[is.na(df$gdp)], ]
  nc[order(nc$date), ]
}

.tl_fit <- function(df, lags_y = 1, ...) {
  suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = df, lags_y = lags_y, models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 5), seed = 42, compute_shap = FALSE, ...)))
}

# -----------------------------------------------------------------------------
# 1. The filling rule, on its own
# -----------------------------------------------------------------------------

test_that(".fill_target_lags() fills the nowcast rows' lag cells from history and the model's own predictions", {
  n <- 10
  d <- data.frame(date = seq(as.Date("2020-01-01"), by = "quarter", length.out = n),
                  y = c(1:7, NA, NA, NA), x = 101:110)
  d$l1y <- dplyr::lag(d$y, 1)
  d$l2y <- dplyr::lag(d$y, 2)
  # row 8: l1y = 7, l2y = 6 known; row 9: l1y NA (row 8), l2y = 7; row 10: both NA
  expect_true(is.na(d$l1y[9])); expect_equal(d$l2y[9], 7); expect_true(all(is.na(d[10, c("l1y", "l2y")])))

  calls <- list()
  pf <- function(row) { calls[[length(calls) + 1]] <<- row; 1000 + row$x }
  out <- IMFNow:::.fill_target_lags(d, "y", 2L, pf)

  # row 8 is predicted (1108) and row 9 (1109); row 10 needs no prediction
  expect_length(calls, 2)
  expect_equal(calls[[1]]$date, d$date[8])
  expect_equal(calls[[2]]$date, d$date[9])
  expect_equal(out$l1y[8], 7); expect_equal(out$l2y[8], 6)
  expect_equal(out$l1y[9], 1108); expect_equal(out$l2y[9], 7)
  expect_equal(out$l1y[10], 1109); expect_equal(out$l2y[10], 1108)
  # the row handed to the predictor had its lag cells filled first
  expect_equal(calls[[2]]$l1y, 1108)
  # known cells untouched, target untouched
  expect_equal(out$l1y[1:8], d$l1y[1:8]); expect_identical(out$y, d$y)
  used <- attr(out, "recursive_predictions")
  expect_equal(used$date, d$date[8:9]); expect_equal(used$.pred, c(1108, 1109))
})

test_that(".fill_target_lags() does nothing without lag columns, nowcast rows, or lags", {
  d <- data.frame(date = seq(as.Date("2020-01-01"), by = "quarter", length.out = 5),
                  y = c(1, 2, 3, 4, NA), x = 1:5)
  pf <- function(row) stop("must not be called")
  expect_identical(IMFNow:::.fill_target_lags(d, "y", 0L, pf), d)
  expect_identical(IMFNow:::.fill_target_lags(d, "y", 1L, pf), d)     # no lag column
  d$l1y <- dplyr::lag(d$y)
  out <- IMFNow:::.fill_target_lags(d, "y", 1L, pf)                   # one nowcast row: lag known
  expect_equal(out$l1y, d$l1y); expect_null(attr(out, "recursive_predictions"))
  d2 <- d; d2$y[5] <- 5; d2$l1y <- dplyr::lag(d2$y)
  expect_identical(IMFNow:::.fill_target_lags(d2, "y", 1L, pf), d2)   # no nowcast row
  expect_equal(IMFNow:::.target_lag_cols("gdp", 3), c("l1gdp", "l2gdp", "l3gdp"))
  expect_length(IMFNow:::.target_lag_cols("gdp", 0), 0)
})

# -----------------------------------------------------------------------------
# 2. macroNowcast() with several nowcast rows and a lagged target
# -----------------------------------------------------------------------------

test_that("macroNowcast() nowcasts three quarters with lags_y = 1, intervals and record included", {
  skip_on_cran()
  df  <- .tl_data(n = 40, n_now = 3)
  fit <- .tl_fit(df, lags_y = 1)
  expect_equal(fit$nonstat_depvar, 0)
  nc <- .tl_now(fit, df)

  expect_equal(nrow(nc), 3)
  expect_equal(nc$date, tail(df$date, 3))
  expect_true(all(is.finite(nc$.pred)))
  expect_true(all(is.finite(c(nc$.pred_lower, nc$.pred_upper))))
  expect_false(isTRUE(fit$intervals_failed))

  # the interval step ran: Ensemble rows for the three dates at the primary
  # level, finite point and bounds
  am  <- fit$nowcast_all_models
  ens <- am[am$.model_desc == "Ensemble" & am$date %in% tail(df$date, 3) & am$conf_level == 0.9, ]
  expect_equal(nrow(ens), 3)
  expect_true(all(is.finite(ens$.pred)))
  expect_true(all(is.finite(c(ens$.pred_lower, ens$.pred_upper))))
  expect_gt(nrow(fit$nowcast_oos), 0)
  expect_false(anyNA(fit$nowcast_oos$.pred_oos))

  # the stored data keeps the raw lag cells; the filled data of the best
  # model carries its own predictions, and the second row's lag is the
  # first row's nowcast
  d <- fit$data_nowcast
  expect_true(is.na(d$l1gdp[nrow(d) - 1]))
  filled <- IMFNow:::.fill_target_lags_model(fit$final_fit, d, "gdp", 1)
  expect_false(anyNA(filled$l1gdp[-1]))
  expect_equal(filled$l1gdp[nrow(d) - 1], nc$.pred[1], tolerance = 1e-8)
  expect_equal(filled$l1gdp[nrow(d)],     nc$.pred[2], tolerance = 1e-8)
  expect_false(isTRUE(all.equal(nc$.pred[1], nc$.pred[2])))   # not a constant model
})

test_that("macroNowcast() with lags_y = 2 and three nowcast rows fills both lag columns", {
  skip_on_cran()
  df  <- .tl_data(n = 40, n_now = 3, seed = 7)
  fit <- .tl_fit(df, lags_y = 2)
  expect_equal(fit$nonstat_depvar, 0)
  nc <- .tl_now(fit, df)
  expect_equal(nrow(nc), 3)
  expect_true(all(is.finite(nc$.pred)))
  expect_false(isTRUE(fit$intervals_failed))
  filled <- IMFNow:::.fill_target_lags_model(fit$final_fit, fit$data_nowcast, "gdp", 2)
  n <- nrow(filled)
  expect_equal(filled$l1gdp[n], nc$.pred[2], tolerance = 1e-8)
  expect_equal(filled$l2gdp[n], nc$.pred[1], tolerance = 1e-8)
  expect_equal(filled$l2gdp[n - 1], filled$l1gdp[n - 2])   # the last observed value
})

test_that("macroNowcast() nowcasts five quarters with lags_y = 1", {
  skip_on_cran()
  df  <- .tl_data(n = 44, n_now = 5, seed = 11)
  fit <- .tl_fit(df, lags_y = 1)
  expect_equal(fit$nonstat_depvar, 0)
  nc <- .tl_now(fit, df)
  expect_equal(nrow(nc), 5)
  expect_true(all(is.finite(nc$.pred)))
  expect_false(isTRUE(fit$intervals_failed))
  am  <- fit$nowcast_all_models
  expect_equal(sum(am$.model_desc == "Ensemble" & am$date %in% tail(df$date, 5) & am$conf_level == 0.9), 5)
  filled <- IMFNow:::.fill_target_lags_model(fit$final_fit, fit$data_nowcast, "gdp", 1)
  n <- nrow(filled)
  expect_equal(filled$l1gdp[(n - 3):n], nc$.pred[1:4], tolerance = 1e-8)
})

test_that("one nowcast row with lags_y = 1 and a predictor missing at the start takes the ordinary path", {
  skip_on_cran()
  # Until 0.0.8.2 the recursive branch was chosen whenever data had more
  # rows than the fitted sample, which a late-starting predictor also causes.
  df <- .tl_data(n = 40, n_now = 1)
  df$ip[1:3] <- NA
  fit <- .tl_fit(df, lags_y = 1)
  nc  <- .tl_now(fit, df)
  expect_equal(nrow(nc), 1)
  expect_true(is.finite(nc$.pred))
  expect_true(all(is.finite(c(nc$.pred_lower, nc$.pred_upper))))
  expect_false(isTRUE(fit$intervals_failed))
})

# -----------------------------------------------------------------------------
# 3. The exported helper
# -----------------------------------------------------------------------------

test_that("recursive_nowcast() forecasts the nowcast rows of a modeltime table", {
  skip_on_cran()
  df  <- .tl_data(n = 40, n_now = 3)
  fit <- .tl_fit(df, lags_y = 1)
  d   <- fit$data_nowcast
  d_train <- d[!is.na(d$gdp), ]
  d_test  <- d[is.na(d$gdp), ]
  tab <- modeltime::modeltime_table(fit$final_fit)
  out <- recursive_nowcast(tab, d_train, d_test, "gdp", "Elast", conf_level = 0.9, seed = 42)
  expect_equal(nrow(out), 3)
  expect_equal(as.Date(out$.index), d_test$date)
  expect_equal(unique(out$.model_desc), "Elast")
  expect_equal(out$.value, .tl_now(fit, df)$.pred, tolerance = 1e-8)
})
