# =============================================================================
# `difference` argument of macroNowcast(): override and replay of the
# automatic (KPSS) differencing decision
# =============================================================================

make_diff_data <- function(n = 40, random_walk = TRUE) {
  set.seed(7)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp <- if (random_walk) cumsum(rnorm(n, 0.5, 1)) else rnorm(n, 3, 1)
  df <- data.frame(date = dates, gdp = gdp,
                   cpi = rnorm(n, 2, 0.3), ip = rnorm(n, 50, 5))
  df$gdp[n] <- NA
  df
}

fast_fit <- function(df, ...) {
  suppressWarnings(
    macroNowcast(formula = gdp ~ ., data = df,
                 models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 4), seed = 1,
                 compute_intervals = FALSE, compute_shap = FALSE, ...)
  )
}

test_that("difference = 'auto' records a KPSS decision for every series", {
  skip_on_cran()
  fit <- fast_fit(make_diff_data())
  d <- fit$differencing
  expect_s3_class(d, "data.frame")
  expect_setequal(d$variable, c("gdp", "cpi", "ip"))
  expect_true(all(d$rule == "kpss"))
  expect_true(all(!is.na(d$kpss_d)))
  expect_equal(as.integer(d$differenced[d$variable == "gdp"]), fit$nonstat_depvar)
})

test_that("difference = 'none' never differences and runs no test", {
  skip_on_cran()
  df <- make_diff_data(random_walk = TRUE)
  expect_no_warning(
    fit <- macroNowcast(formula = gdp ~ ., data = df,
                        models_list = .default_models["Elast"],
                        grid_levels = 3, cv_param = list(reps = 4), seed = 1,
                        compute_intervals = FALSE, compute_shap = FALSE,
                        difference = "none"),
    message = "unit root"
  )
  expect_equal(fit$nonstat_depvar, 0)
  expect_true(all(fit$differencing$rule == "none"))
  expect_false(any(fit$differencing$differenced))
  expect_true(all(is.na(fit$differencing$kpss_d)))
  expect_null(fit$data_nowcast_orig)
})

test_that("a vector of names forces differencing of exactly those series", {
  skip_on_cran()
  df <- make_diff_data(random_walk = FALSE)
  fit <- fast_fit(df, difference = c("gdp", "ip"))
  d <- fit$differencing
  expect_equal(fit$nonstat_depvar, 1)
  expect_true(all(d$rule == "user"))
  expect_equal(d$differenced[match(c("gdp", "cpi", "ip"), d$variable)], c(TRUE, FALSE, TRUE))
  # Nowcast is back-transformed to levels: it must be on the scale of gdp,
  # not of its first difference, and the original data are kept.
  expect_false(is.null(fit$data_nowcast_orig))
  expect_true(abs(tail(fit$nowcast$.pred, 1) - mean(df$gdp, na.rm = TRUE)) < 5)
})

test_that("a previous fit's differencing table is replayed", {
  skip_on_cran()
  df <- make_diff_data(random_walk = FALSE)
  fit1 <- fast_fit(df, difference = c("gdp"))
  fit2 <- fast_fit(df, difference = fit1$differencing)
  expect_equal(fit2$differencing$differenced, fit1$differencing$differenced)
  expect_true(all(fit2$differencing$rule == "user"))
  expect_equal(fit2$nowcast$.pred, fit1$nowcast$.pred)
})

test_that("unknown variable names and malformed values error", {
  df <- make_diff_data()
  expect_error(macroNowcast(gdp ~ ., data = df, difference = c("gdp", "nope")), "nope")
  expect_error(macroNowcast(gdp ~ ., data = df, difference = 1), "difference")
  expect_error(macroNowcast(gdp ~ ., data = df, difference = data.frame(a = 1)), "variable")
})
