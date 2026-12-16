# =============================================================================
# The ARIMAX regressor matrix, the univariate fallback of .ar_predict_impl()
# and the shared rolling-AR helper .ar_rolling_table() (0.0.8.1).
# =============================================================================

uga_fitted_units <- function() {
  # The Uganda panel in the units the baseline fit uses (exports and reer are
  # differenced by the KPSS pass), complete rows only.
  d <- IMFNow::data_example[["UGA"]]
  d$exports <- c(NA, diff(d$exports)); d$reer <- c(NA, diff(d$reer))
  d[stats::complete.cases(d), ]
}

# -----------------------------------------------------------------------------
# 1. .xreg_cols_keep(): constant and collinear columns leave the matrix
# -----------------------------------------------------------------------------

test_that(".xreg_cols_keep() drops constant and collinear columns and keeps the rest", {
  set.seed(1)
  x <- cbind(a = rnorm(30), b = rnorm(30), peg = 0, twice_a = 2 * rnorm(30))
  x[, "twice_a"] <- 2 * x[, "a"]
  expect_equal(IMFNow:::.xreg_cols_keep(x), c("a", "b"))
  expect_equal(IMFNow:::.xreg_cols_keep(x[, c("a", "b")]), c("a", "b"))
  expect_equal(IMFNow:::.xreg_cols_keep(cbind(peg = rep(0, 30))), character(0))
  expect_equal(IMFNow:::.xreg_cols_keep(NULL), character(0))
  # a column equal to a constant plus another (collinear with the intercept and a)
  x2 <- cbind(a = x[, "a"], shifted = x[, "a"] + 3)
  expect_equal(IMFNow:::.xreg_cols_keep(x2), "a")
})

# -----------------------------------------------------------------------------
# 2. .ar_predict_impl(): a constant regressor no longer empties the AR, and the
#    univariate fallback works where the ARIMAX search fails
# -----------------------------------------------------------------------------

test_that(".ar_predict_impl() predicts with a constant regressor in the data", {
  d <- uga_fitted_units(); d$peg <- 0
  p <- IMFNow:::.ar_predict_impl(d[1:30, ], d[31, , drop = FALSE], "gdp")
  expect_true(is.finite(p))
  # the constant column changes nothing: same prediction as without it
  p0 <- IMFNow:::.ar_predict_impl(d[1:30, -which(names(d) == "peg")], d[31, -which(names(d) == "peg"), drop = FALSE], "gdp")
  expect_equal(p, p0)
})

test_that(".ar_predict_impl() falls back to a univariate ARIMA where the ARIMAX search fails", {
  # On the Uganda panel the ARIMAX search fails at training sizes 10 and 11
  # ("non-finite value supplied by optim"); until 0.0.8.0 the fallback died on
  # "object 'xr_train' not found" and the record of those windows was NA.
  d <- uga_fitted_units()
  for (tt in c(11L, 12L)) {
    tr <- d[seq_len(tt - 1L), ]; te <- d[tt, , drop = FALSE]
    xr <- as.matrix(tr[, setdiff(names(tr), c("date", "gdp"))])
    arimax_fails <- inherits(try(forecast::auto.arima(tr$gdp, xreg = xr, seasonal = FALSE, D = 0, ic = "bic"),
                                 silent = TRUE), "try-error")
    skip_if_not(arimax_fails, "the ARIMAX search succeeds here; the fallback is not reached")
    p <- IMFNow:::.ar_predict_impl(tr, te, "gdp")
    expect_true(is.finite(p))
    # the fallback is the univariate ARIMA of the order auto.arima() selects without regressors
    fit_u <- forecast::auto.arima(tr$gdp, seasonal = FALSE, D = 0, ic = "bic")
    fit_c <- forecast::Arima(tr$gdp, order = forecast::arimaorder(fit_u), method = "CSS")
    expect_equal(p, as.numeric(forecast::forecast(fit_c, h = 1)$mean))
  }
})

test_that("a constant regressor leaves the AR record complete (fit-based)", {
  skip_on_cran()
  d <- IMFNow::data_example[["UGA"]]; d$peg <- 0
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .extended_models[c("Elast", "AR")],
                 grid_levels = 3, cv_param = list(reps = 5), seed = 42, compute_shap = FALSE)))
  oos <- fit$nowcast_oos
  ar  <- oos[oos$.model_desc == "normalized_AR", ]
  expect_gt(nrow(ar), 0)
  expect_false(anyNA(ar$.pred_oos))
  expect_true("Ensemble" %in% oos$.model_desc)
  expect_length(fit$diagnostics$empty_records, 0)
  expect_equal(nrow(fit$diagnostics$failed_fits), 0)
})

# -----------------------------------------------------------------------------
# 3. .ar_rolling_table(): labels are the dates the windows predict
# -----------------------------------------------------------------------------

make_ar_data <- function(n = 44, seed = 42) {
  # a strongly autoregressive target with noise predictors, in levels
  set.seed(seed)
  dates <- seq(as.Date("2012-01-01"), by = "quarter", length.out = n)
  e <- rnorm(n); gdp <- numeric(n); gdp[1] <- e[1]
  for (i in 2:n) gdp[i] <- 0.85 * gdp[i - 1] + e[i]
  df <- data.frame(date = dates, gdp = 5 + gdp, x1 = rnorm(n, 50, 5), x2 = rnorm(n, 2, 0.3))
  df$gdp[n] <- NA
  df
}

# What the helper should produce for one window: the order chosen on all of
# data_fit, a 24-row CSS refit ending at fitted row u, the forecast of the next
# fitted row with that row's regressors.
hand_window <- function(data, data_fit, u, target = "gdp", level = 0.9) {
  xreg_cols <- setdiff(names(data_fit), c("date", target))
  xf <- as.matrix(data_fit[, xreg_cols]); xa <- as.matrix(data[, xreg_cols])
  refit <- forecast::auto.arima(data_fit[[target]], xreg = xf, seasonal = FALSE, D = 0, ic = "bic")
  ord <- forecast::arimaorder(refit)
  rows <- max(1, u - 23):u
  fit <- forecast::Arima(data_fit[[target]][rows], order = ord, xreg = xf[rows, , drop = FALSE], method = "CSS")
  pred_date <- data_fit$date[u + 1]
  fc <- forecast::forecast(fit, h = 1, level = level, xreg = xa[data$date == pred_date, , drop = FALSE])
  list(date = pred_date, value = as.numeric(fc$mean))
}

test_that(".ar_rolling_table() labels every window with the quarter it predicts", {
  df <- make_ar_data()
  cases <- list(
    clean    = df,
    interior = { d <- df; d$gdp[20] <- NA; d },
    leading  = { d <- df; d$x1[1:3] <- NA; d })
  for (nm in names(cases)) {
    data <- cases[[nm]]; data_fit <- stats::na.omit(data)
    xreg_all <- as.matrix(data[, c("x1", "x2")])
    tab <- IMFNow:::.ar_rolling_table(data, data_fit, "gdp", xreg_all = xreg_all, conf_level = 0.9)
    expected_dates <- c(data_fit$date[11:nrow(data_fit)], data$date[data$date > max(data_fit$date)])
    expect_equal(tab$.index, expected_dates, info = nm)
    expect_false(anyDuplicated(tab$.index) > 0, info = nm)
    expect_true(all(is.finite(tab$.value)), info = nm)
    # one window after the dropped rows, recomputed by hand
    u <- nrow(data_fit) - 2L
    h <- hand_window(data, data_fit, u)
    expect_equal(tab$.value[tab$.index == h$date], h$value, tolerance = 1e-8, info = nm)
    # exactly one nowcast row, the quarter after the last fitted date
    expect_equal(sum(tab$.index > max(data_fit$date)), 1L, info = nm)
  }
})

test_that(".ar_rolling_table() returns an empty table with too few fitted rows", {
  df <- make_ar_data(n = 12)
  tab <- IMFNow:::.ar_rolling_table(df, stats::na.omit(df)[1:9, ], "gdp", xreg_all = as.matrix(df[, c("x1", "x2")]))
  expect_equal(nrow(tab), 0L)
  expect_named(tab, c(".index", ".value", ".conf_lo", ".conf_hi"))
})

test_that("macroNowcast() returns with the AR as best model when rows were dropped, with the AR rows labelled by date", {
  skip_on_cran()
  d <- make_ar_data(); d$gdp[20] <- NA          # an interior missing outturn
  # a one-model suite, so that the AR is the best model whatever the draw
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .extended_models["AR"],
                 grid_levels = 3, cv_param = list(reps = 5), seed = 42,
                 compute_shap = FALSE, difference = "none")))
  expect_identical(fit$best_model_name, "normalized_AR")
  # until 0.0.8.0 this call stopped with "Row index ... is used more than once for assignment"
  expect_s3_class(fit$nowcast, "data.frame")
  expect_equal(fit$nowcast$date[nrow(fit$nowcast)], d$date[nrow(d)])
  data_fit <- stats::na.omit(fit$data_nowcast)
  tab <- IMFNow:::.ar_rolling_table(fit$data_nowcast, data_fit, "gdp",
                                    xreg_all = as.matrix(fit$data_nowcast[, c("x1", "x2")]), conf_level = 0.9)
  ar <- fit$nowcast_all_models
  ar <- ar[ar$.model_desc == "normalized_AR" & ar$conf_level == 0.9, ]
  common <- intersect(as.character(ar$date), as.character(tab$.index))
  expect_gt(length(common), 20)
  expect_equal(ar$.pred[match(common, as.character(ar$date))],
               tab$.value[match(common, as.character(tab$.index))], tolerance = 1e-8)
  # and the best model's own table carries the same values
  expect_equal(fit$nowcast$.pred[match(common, as.character(fit$nowcast$date))],
               tab$.value[match(common, as.character(tab$.index))], tolerance = 1e-8)
})
