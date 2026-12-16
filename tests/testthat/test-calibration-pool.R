# =============================================================================
# Calibration-pool option: `calib_exclude` (a date range) and `calib_start`
# (a date) drop out-of-sample errors from the pool every conformal band is
# calibrated on (per-model, Ensemble, AR-anchored); the quantile rule, the
# record and the point predictions are unchanged.
# =============================================================================

make_cp_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

# the package's interval rule on a pool of absolute errors
cp_half_width <- function(e, level) {
  s <- sort(e[is.finite(e)]); n <- length(s)
  if (n < 5) return(NA_real_)
  k <- ceiling(level * (n + 1)); if (k > n) Inf else s[k]
}

cp_fit <- function(...) {
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(42)
  suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = make_cp_data(40), models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 42, compute_shap = FALSE, ...)
  ))
}

EXCL <- as.Date(c("2014-01-01", "2015-12-31"))

# =============================================================================
# 1. The pool specification and its validation
# =============================================================================

test_that("the pool specification validates its arguments and selects the dates", {
  d <- seq(as.Date("2012-01-01"), by = "quarter", length.out = 20)

  spec <- IMFNow:::.calib_pool_spec(NULL, NULL)
  expect_null(spec$exclude); expect_null(spec$start)
  expect_true(all(IMFNow:::.calib_pool_keep(d, spec)))

  spec <- IMFNow:::.calib_pool_spec(c("2014-01-01", "2015-12-31"), NULL)
  expect_s3_class(spec$exclude, "Date")
  keep <- IMFNow:::.calib_pool_keep(d, spec)
  expect_identical(keep, !(d >= as.Date("2014-01-01") & d <= as.Date("2015-12-31")))
  expect_identical(sum(!keep), 8L)
  # both ends included
  expect_false(IMFNow:::.calib_pool_keep(as.Date("2014-01-01"), spec))
  expect_false(IMFNow:::.calib_pool_keep(as.Date("2015-12-31"), spec))
  expect_true(IMFNow:::.calib_pool_keep(as.Date("2016-01-01"), spec))

  spec <- IMFNow:::.calib_pool_spec(NULL, "2015-01-01")
  expect_identical(IMFNow:::.calib_pool_keep(d, spec), d >= as.Date("2015-01-01"))

  # the two combine
  spec <- IMFNow:::.calib_pool_spec(EXCL, as.Date("2013-01-01"))
  expect_identical(IMFNow:::.calib_pool_keep(d, spec),
                   d >= as.Date("2013-01-01") & !(d >= EXCL[1] & d <= EXCL[2]))

  expect_error(IMFNow:::.calib_pool_spec("2014-01-01", NULL), "range of two dates")
  expect_error(IMFNow:::.calib_pool_spec(c("2015-12-31", "2014-01-01"), NULL), "is after the last")
  expect_error(IMFNow:::.calib_pool_spec(c("not a date", "2014-01-01"), NULL), "must hold dates")
  expect_error(IMFNow:::.calib_pool_spec(NULL, c("2014-01-01", "2015-01-01")), "single date")
  expect_error(macroNowcast(gdp ~ ., data = make_cp_data(40), calib_exclude = "2014-01-01"),
               "range of two dates")
})

# =============================================================================
# 2. A fit with an excluded range: the pool, the record, the bands
# =============================================================================

test_that("calib_exclude drops the dates from every band's pool and nothing else", {
  skip_on_cran()
  fit  <- cp_fit(calib_exclude = EXCL)
  base <- cp_fit()
  best <- fit$best_model_name

  # the pool is recorded, with the excluded dates out of it
  cp <- fit$calibration_pool
  expect_identical(cp$exclude, EXCL); expect_null(cp$start)
  expect_s3_class(cp$dates, "data.frame")
  oos_dates <- sort(unique(fit$nowcast_oos$date))
  expect_identical(cp$dates$date, oos_dates)
  expect_identical(cp$dates$in_pool, !(oos_dates >= EXCL[1] & oos_dates <= EXCL[2]))
  expect_identical(sum(!cp$dates$in_pool), 8L)
  expect_equal(attr(fit$nowcast_all_models, "calibration_pool"), cp$dates)
  expect_true(all(base$calibration_pool$dates$in_pool))
  expect_null(base$calibration_pool$exclude)

  # the out-of-sample record, the point predictions, the benchmarks and the
  # anchored record are those of the unrestricted fit
  expect_equal(fit$nowcast_oos, base$nowcast_oos)
  expect_equal(fit$nowcast$.pred, base$nowcast$.pred)
  expect_equal(fit$nowcast_all_models$.pred, base$nowcast_all_models$.pred)
  expect_equal(fit$benchmarks, base$benchmarks)
  expect_equal(fit$anchored$oos, base$anchored$oos)
  expect_equal(fit$anchored$nowcast$.pred, base$anchored$nowcast$.pred)
  expect_equal(fit$anchored$nowcast$w_ar, base$anchored$nowcast$w_ar)

  # the per-model band of the best model: the order statistic of the
  # absolute errors of the record restricted to the pool, at every level
  oos <- fit$nowcast_oos[fit$nowcast_oos$.model_desc == best, ]
  err_all  <- abs(oos$actual - oos$.pred_oos)
  err_pool <- err_all[!(oos$date >= EXCL[1] & oos$date <= EXCL[2])]
  nd <- max(fit$nowcast_all_models$date)
  for (cl in sort(unique(fit$nowcast_all_models$conf_level))) {
    r <- fit$nowcast_all_models[fit$nowcast_all_models$.model_desc == best &
                                  fit$nowcast_all_models$conf_level == cl &
                                  fit$nowcast_all_models$date == nd, ]
    b <- base$nowcast_all_models[base$nowcast_all_models$.model_desc == best &
                                   base$nowcast_all_models$conf_level == cl &
                                   base$nowcast_all_models$date == nd, ]
    expect_equal(r$.pred_upper - r$.pred, cp_half_width(err_pool, cl), info = cl)
    expect_equal(r$.pred - r$.pred_lower, cp_half_width(err_pool, cl), info = cl)
    expect_equal(b$.pred_upper - b$.pred, cp_half_width(err_all, cl), info = cl)
  }
  # the pool is smaller, so the 99 percent band is infinite in both fits and
  # the lower levels differ between the two pools
  hw <- function(f, cl) { r <- f$nowcast_all_models[f$nowcast_all_models$.model_desc == best &
                                                       f$nowcast_all_models$conf_level == cl &
                                                       f$nowcast_all_models$date == nd, ]; r$.pred_upper - r$.pred }
  expect_identical(hw(fit, 0.99), Inf)
  expect_false(isTRUE(all.equal(hw(fit, 0.8), hw(base, 0.8))) &&
                 isTRUE(all.equal(hw(fit, 0.9), hw(base, 0.9))))
  # the headline nowcast carries the best model's band at conf_level
  r <- fit$nowcast_all_models[fit$nowcast_all_models$.model_desc == best &
                                fit$nowcast_all_models$conf_level == fit$conf_level &
                                fit$nowcast_all_models$date == nd, ]
  expect_equal(fit$nowcast$.pred_upper[fit$nowcast$date == nd], r$.pred_upper)

  # the Ensemble band (a single model: the Ensemble is that model, with the
  # studentised pool when it has at least 5 scores): calibrated on the pool
  # dates only, so it equals the unrestricted band only by accident
  e <- fit$nowcast_all_models[fit$nowcast_all_models$.model_desc == "Ensemble" &
                                fit$nowcast_all_models$date == nd, ]
  expect_true(all(is.finite(e$.pred_lower[e$conf_level <= 0.9])))

  # the output step says which pool the bands were calibrated on
  expect_message(
    out <- suppressWarnings(outputNowcast(fit, country_iso3 = "UGA", display_plots = FALSE, save_plots = FALSE)),
    "2014-01-01 to 2015-12-31 excluded \\(20 calibration dates in the pool, 8 out\\)")
  expect_identical(out$calibration_pool, list(exclude = EXCL, start = NULL, n_in_pool = 20L, n_out_of_pool = 8L))
  out_b <- suppressMessages(suppressWarnings(outputNowcast(base, country_iso3 = "UGA", display_plots = FALSE, save_plots = FALSE)))
  expect_identical(out_b$calibration_pool$n_out_of_pool, 0L)

  # the anchored band: the order statistic of the combination errors on the
  # pool dates, and n_scores counts those only
  for (nm in c("Anchored_Ensemble", "Anchored_Best")) {
    a <- fit$anchored$oos[fit$anchored$oos$.model_desc == nm, ]
    err <- abs(a$actual - a$.pred_oos)
    err_p <- err[!(a$date >= EXCL[1] & a$date <= EXCL[2])]
    rows <- fit$anchored$nowcast[fit$anchored$nowcast$.model_desc == nm, ]
    expect_true(all(rows$n_scores == sum(is.finite(err_p))), info = nm)
    expect_true(sum(is.finite(err_p)) < sum(is.finite(err)), info = nm)
    for (cl in rows$conf_level) {
      r <- rows[rows$conf_level == cl, ]
      expect_equal(r$.pred_upper - r$.pred, cp_half_width(err_p, cl), info = paste(nm, cl))
    }
    b <- base$anchored$nowcast[base$anchored$nowcast$.model_desc == nm, ]
    expect_true(all(b$n_scores == sum(is.finite(err))), info = nm)
  }
})

# =============================================================================
# 3. calib_start, alone and with the range; a start before the record is a
#    no-op
# =============================================================================

test_that("calib_start drops the dates before it and combines with calib_exclude", {
  skip_on_cran()
  start <- as.Date("2016-01-01")
  fit  <- cp_fit(calib_exclude = EXCL, calib_start = start)
  best <- fit$best_model_name
  cp <- fit$calibration_pool
  expect_identical(cp$start, start)
  oos_dates <- cp$dates$date
  expect_identical(cp$dates$in_pool, oos_dates >= start & !(oos_dates >= EXCL[1] & oos_dates <= EXCL[2]))
  oos <- fit$nowcast_oos[fit$nowcast_oos$.model_desc == best, ]
  err_pool <- abs(oos$actual - oos$.pred_oos)[oos$date >= start]
  nd <- max(fit$nowcast_all_models$date)
  r <- fit$nowcast_all_models[fit$nowcast_all_models$.model_desc == best &
                                fit$nowcast_all_models$conf_level == 0.8 &
                                fit$nowcast_all_models$date == nd, ]
  expect_equal(r$.pred_upper - r$.pred, cp_half_width(err_pool, 0.8))

  # a start before the first calibration date changes nothing
  fit0 <- cp_fit(calib_start = "2000-01-01")
  base <- cp_fit()
  expect_true(all(fit0$calibration_pool$dates$in_pool))
  expect_equal(fit0$nowcast_all_models, base$nowcast_all_models)
  expect_equal(fit0$anchored$nowcast, base$anchored$nowcast)
})

# =============================================================================
# 4. A pool too small for a band: NA bounds, the existing warning
# =============================================================================

test_that("a pool with fewer than five scores gives NA bounds with the usual warning", {
  skip_on_cran()
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(42)
  expect_warning(
    fit <- suppressMessages(
      macroNowcast(gdp ~ ., data = make_cp_data(40), models_list = .default_models["Elast"],
                   grid_levels = 3, cv_param = list(reps = 3), seed = 42, compute_shap = FALSE,
                   calib_start = "2019-01-01")),
    "Fewer than 5 finite best-configuration calibration scores")
  expect_true(sum(fit$calibration_pool$dates$in_pool) < 5)
  nd <- max(fit$nowcast_all_models$date)
  r <- fit$nowcast_all_models[fit$nowcast_all_models$.model_desc == fit$best_model_name &
                                fit$nowcast_all_models$date == nd, ]
  expect_true(all(is.na(r$.pred_lower)))
  expect_true(all(is.na(fit$anchored$nowcast$.pred_lower)))
  expect_false(anyNA(fit$anchored$nowcast$.pred))
  expect_true(all(fit$anchored$nowcast$n_scores < 5))
})

# =============================================================================
# 5. The split path honours the pool too
# =============================================================================

test_that("the split calibration honours the pool", {
  skip_on_cran()
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(42)
  d <- make_cp_data(40)
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 42, compute_shap = FALSE,
                 conf_method = "split", calib_exclude = c("2017-01-01", "2017-12-31"))))
  best <- fit$best_model_name
  cp <- fit$calibration_pool$dates
  oos <- fit$nowcast_oos[fit$nowcast_oos$.model_desc == best, ]
  expect_identical(cp$date, oos$date)
  expect_identical(sum(!cp$in_pool), 4L)
  err_pool <- abs(oos$actual - oos$.pred_oos)[cp$in_pool]
  nd <- max(fit$nowcast_all_models$date)
  r <- fit$nowcast_all_models[fit$nowcast_all_models$.model_desc == best &
                                fit$nowcast_all_models$conf_level == 0.8 &
                                fit$nowcast_all_models$date == nd, ]
  expect_equal(r$.pred_upper - r$.pred, cp_half_width(err_pool, 0.8))
})
