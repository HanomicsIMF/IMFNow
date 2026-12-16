# =============================================================================
# The refit consistency check (0.0.8.4): the in-sample error
# of each model's fit against its cross-validated error; flagged above k
# times, or when the fitted values are constant. Background: a Cubist fitted
# on rows with extrapolated predictors can have fitted values of plus or
# minus a large constant on every date, and a DFM constant fitted values.
# =============================================================================

.rc_table <- function(dates, ...) {
  m <- list(...)
  do.call(rbind, lapply(names(m), function(nm) data.frame(.model_desc = nm, .index = dates, .value = m[[nm]])))
}

test_that(".refit_check() compares the in-sample error with the cross-validated one and flags the broken fits", {
  set.seed(1)
  n <- 40
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  y <- rnorm(n, 2, 2)
  data_fit <- data.frame(date = dates, gdp = y)
  tab <- .rc_table(dates,
                   normalized_A = y + rnorm(n, 0, 0.5),          # a sane fit: in-sample below CV
                   normalized_B = 45 * rep(c(1, -1), n / 2),      # an exploding Cubist
                   normalized_C = rep(1.16, n))                   # the constant DFM
  ranked <- list(data = data.frame(wflow_id = c("normalized_A", "normalized_B", "normalized_C"),
                                   mean = c(2, 6.5, 2.1)))
  rc <- IMFNow:::.refit_check(tab, data_fit, "gdp", c("normalized_A", "normalized_B", "normalized_C"),
                              ranked, "rmse", k = 3)
  expect_identical(rc$.model_desc, c("normalized_A", "normalized_B", "normalized_C"))
  expect_identical(rc$metric, rep("rmse", 3))
  expect_equal(rc$cv, c(2, 6.5, 2.1))
  expect_equal(rc$insample[1], sqrt(mean((tab$.value[1:n] - y)^2)))
  expect_lt(rc$ratio[1], 1); expect_false(rc$flagged[1]); expect_false(rc$constant[1])
  expect_gt(rc$ratio[2], 3); expect_true(rc$flagged[2]); expect_false(rc$constant[2])
  expect_true(rc$constant[3]); expect_true(rc$flagged[3]); expect_equal(rc$sd_fitted[3], 0)
  expect_identical(rc$k, rep(3, 3))
  # mae when the tuning metric is mae; rmse with NA ratio for another metric
  rc_mae <- IMFNow:::.refit_check(tab, data_fit, "gdp", "normalized_A", ranked, "mae", k = 3)
  expect_identical(rc_mae$metric, "mae")
  expect_equal(rc_mae$insample, mean(abs(tab$.value[1:n] - y)))
  rc_rsq <- IMFNow:::.refit_check(tab, data_fit, "gdp", "normalized_B", ranked, "rsq", k = 3)
  expect_identical(rc_rsq$metric, "rmse"); expect_true(is.na(rc_rsq$ratio)); expect_false(rc_rsq$flagged)
  # the flag off: the table stays, nothing flagged, not even the constant
  rc_off <- IMFNow:::.refit_check(tab, data_fit, "gdp", c("normalized_B", "normalized_C"), ranked, "rmse", k = NULL)
  expect_false(any(rc_off$flagged)); expect_true(all(is.na(rc_off$k))); expect_true(rc_off$constant[2])
  # a model without a table row or a CV mean: NA, not an error
  rc_na <- IMFNow:::.refit_check(tab, data_fit, "gdp", "normalized_Z", ranked, "rmse", k = 3)
  expect_true(is.na(rc_na$insample)); expect_true(is.na(rc_na$ratio)); expect_false(rc_na$flagged)
  expect_identical(nrow(IMFNow:::.refit_check(tab[0, ], data_fit, "gdp", "normalized_A", ranked, "rmse")), 0L)
  expect_identical(names(IMFNow:::.empty_refit_check()), names(rc))
})

test_that("macroNowcast() warns once on a flagged fit and carries the table in diagnostics", {
  skip_on_cran()
  set.seed(42)
  n <- 40
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  cpi <- rnorm(n, 2, 0.3); ip <- rnorm(n, 50, 5)
  gdp <- 2 + 3 * (cpi - 2) + 0.2 * (ip - 50) + rnorm(n, 0, 0.5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip); df$gdp[n] <- NA
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = df, models_list = .default_models["Elast"], grid_levels = 3,
                 cv_param = list(reps = 5), seed = 42, compute_shap = FALSE)))
  rc <- fit$diagnostics$refit_check
  expect_s3_class(rc, "data.frame")
  expect_identical(rc$.model_desc, "normalized_Elast")
  expect_true(is.finite(rc$ratio)); expect_false(rc$flagged)
  # the warning, through the extract step with a broken prediction table:
  # mock the check to flag the model and read the warning of macroNowcast()
  flagged <- rc; flagged$ratio <- 7; flagged$insample <- 7 * rc$cv; flagged$flagged <- TRUE
  testthat::local_mocked_bindings(.refit_check = function(...) flagged, .package = "IMFNow")
  expect_warning(
    suppressMessages(macroNowcast(gdp ~ ., data = df, models_list = .default_models["Elast"], grid_levels = 3,
                                  cv_param = list(reps = 5), seed = 42, compute_shap = FALSE)),
    "is not the model the tuning validated")
})
