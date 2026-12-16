# =============================================================================
# Univariate benchmarks: naive
# carry-forward, four-quarter moving average and AR(1), from the target's own
# history before each date; returned by macroNowcast() in $benchmarks on the
# scale of the out-of-sample record and in levels for the nowcast dates, and
# placed by outputNowcast() next to the models in the out-of-sample loss table.
# =============================================================================

make_bm_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

# The definitions of the offline evaluation scripts of the working paper.
offline_uni <- function(y, dates, t) {
  h <- y[dates < t & !is.na(y)]
  ar1 <- tryCatch(as.numeric(predict(arima(h, order = c(1, 0, 0)), n.ahead = 1)$pred), error = function(e) NA_real_)
  c(naive = tail(h, 1), ma4 = mean(tail(h, 4)), ar1 = ar1)
}

.bm_cache <- new.env(parent = emptyenv())
bm_fixture <- function() {
  if (is.null(.bm_cache$fit)) {
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    set.seed(42)
    .bm_cache$fit <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = make_bm_data(40),
                   models_list = .default_models[c("Elast", "PLS")],
                   grid_levels = 5, cv_param = list(reps = 5), seed = 42, shap_B = 10L)
    ))
  }
  .bm_cache$fit
}

# =============================================================================
# 1. univariate_benchmarks() matches the offline definitions
# =============================================================================

test_that("univariate_benchmarks() gives the naive, MA(4) and AR(1) forecasts of the offline scripts", {
  d <- make_bm_data(40)
  d$gdp[c(5, 20)] <- NA                     # gaps in the history are skipped, not carried
  at <- d$date[c(2, 4, 6, 21, 30, 40)]
  b <- univariate_benchmarks(d$gdp, d$date, at)

  expect_identical(names(b), c("date", "Naive", "MA4", "AR1", "window_n", "horizon"))
  expect_identical(b$date, at)
  # the dates after the gaps (rows 6 and 21) are two steps from the last
  # observed value: since 0.0.8.4 their AR(1) forecast is the two-step one
  # (the offline scripts forecast every date one step ahead)
  expect_identical(b$horizon, c(1L, 1L, 2L, 2L, 1L, 1L))
  for (i in seq_along(at)) {
    ref <- offline_uni(d$gdp, d$date, at[i])
    expect_equal(b$Naive[i], unname(ref["naive"]), info = format(at[i]))
    expect_equal(b$MA4[i],   unname(ref["ma4"]),   info = format(at[i]))
    if (b$window_n[i] >= 3 && b$horizon[i] == 1L) expect_equal(b$AR1[i], unname(ref["ar1"]), info = format(at[i]))
  }
  h21 <- d$gdp[1:19][!is.na(d$gdp[1:19])]      # the gap at row 5 is skipped
  expect_equal(b$AR1[4], as.numeric(predict(arima(h21, order = c(1, 0, 0)), n.ahead = 2)$pred)[2])
  expect_identical(b$window_n, c(1L, 3L, 4L, 18L, 27L, 37L))
  expect_true(is.na(b$AR1[1]))               # one observation: no AR(1)
  expect_equal(b$Naive[4], d$gdp[19])        # the gap at row 20 is skipped
  expect_equal(nrow(univariate_benchmarks(d$gdp, d$date, as.Date(character(0)))), 0L)
})

# =============================================================================
# 2. macroNowcast() returns them on the record's scale and in levels for the
#    nowcast date
# =============================================================================

test_that("macroNowcast() returns benchmarks on the out-of-sample record's scale and for the nowcast date", {
  skip_on_cran()
  fit <- bm_fixture()
  d   <- make_bm_data(40)
  bm  <- fit$benchmarks

  expect_type(bm, "list")
  expect_s3_class(bm$oos, "data.frame")
  expect_identical(names(bm$oos), setdiff(names(fit$nowcast_oos), "n_members"))   # the record's layout without the Ensemble's member count
  expect_setequal(unique(bm$oos$.model_desc), c("Naive", "MA4", "AR1"))
  oos_dates <- sort(unique(fit$nowcast_oos$date))
  expect_identical(sort(unique(bm$oos$date)), oos_dates)

  # the fixture target is a random walk: differenced, so the record is in
  # first differences and the naive forecast of a difference is zero
  expect_identical(fit$nonstat_depvar, 1)
  naive <- bm$oos[bm$oos$.model_desc == "Naive", ]
  expect_true(all(naive$.pred_oos == 0))
  ref_actual <- unique(fit$nowcast_oos[, c("date", "actual")])
  expect_equal(naive$actual, ref_actual$actual[match(naive$date, ref_actual$date)])

  # MA4 and AR1 are the level forecasts minus the last observed level
  t <- oos_dates[10]
  lvl <- offline_uni(d$gdp, d$date, t)
  expect_equal(bm$oos$.pred_oos[bm$oos$.model_desc == "MA4" & bm$oos$date == t], unname(lvl["ma4"] - lvl["naive"]))
  expect_equal(bm$oos$.pred_oos[bm$oos$.model_desc == "AR1" & bm$oos$date == t], unname(lvl["ar1"] - lvl["naive"]))

  # nowcast date: level forecasts from the observed history
  nd <- d$date[40]
  expect_identical(unique(bm$nowcast$date), nd)
  lvl <- offline_uni(d$gdp, d$date, nd)
  expect_equal(bm$nowcast$.pred[bm$nowcast$.model_desc == "Naive"], unname(lvl["naive"]))
  expect_equal(bm$nowcast$.pred[bm$nowcast$.model_desc == "MA4"],   unname(lvl["ma4"]))
  expect_equal(bm$nowcast$.pred[bm$nowcast$.model_desc == "AR1"],   unname(lvl["ar1"]))
  expect_identical(unique(bm$nowcast$window_n), 39L)

  # the models' record is untouched
  expect_false(any(c("Naive", "MA4", "AR1") %in% fit$nowcast_oos$.model_desc))
})

# =============================================================================
# 3. outputNowcast(): loss table with the benchmarks, exports
# =============================================================================

test_that("outputNowcast() reports the benchmarks in the out-of-sample loss table and the exports", {
  skip_on_cran()
  fit <- bm_fixture()
  tmp <- withr::local_tempdir()
  out <- suppressWarnings(suppressMessages(
    outputNowcast(fit, country_iso3 = "UGA", start_date = as.Date("2010-01-01"),
                  save_path = tmp, export_csv = TRUE, display_plots = FALSE, save_plots = FALSE)))

  lt <- out$oos_loss_table
  expect_s3_class(lt, "data.frame")
  expect_identical(names(lt), c("model", "kind", "n", "rmse", "mae", "me", "rmse_rel_naive"))
  expect_setequal(lt$model, c(fit$all_results$wflow_id, "Ensemble", "Naive", "MA4", "AR1",
                              "Anchored_Ensemble", "Anchored_Best"))
  expect_identical(lt$kind[lt$model == "Naive"], "benchmark")
  expect_identical(lt$kind[lt$model == "Ensemble"], "ensemble")
  expect_equal(lt$rmse_rel_naive[lt$model == "Naive"], 1)
  expect_true(all(diff(lt$rmse) >= 0))
  # the same dates for everyone: the dates where the Ensemble is finite
  n_ens <- sum(is.finite(fit$nowcast_oos$.pred_oos[fit$nowcast_oos$.model_desc == "Ensemble"]))
  expect_true(all(lt$n <= n_ens))
  expect_identical(lt$n[lt$model == "Ensemble"], n_ens)
  # RMSE recomputed by hand for the naive benchmark on those dates
  ens_dates <- fit$nowcast_oos$date[fit$nowcast_oos$.model_desc == "Ensemble" & is.finite(fit$nowcast_oos$.pred_oos)]
  nv <- fit$benchmarks$oos[fit$benchmarks$oos$.model_desc == "Naive" & fit$benchmarks$oos$date %in% ens_dates, ]
  expect_equal(lt$rmse[lt$model == "Naive"], sqrt(mean((nv$.pred_oos - nv$actual)^2)))

  expect_equal(out$benchmarks_nowcast, fit$benchmarks$nowcast)
  expect_true(file.exists(file.path(tmp, "loss_out_of_sample.csv")))
  expect_true(file.exists(file.path(tmp, "nowcast_benchmarks.csv")))
  oos_csv <- read.csv(file.path(tmp, "nowcast_out_of_sample.csv"))
  expect_true(all(c("Naive", "MA4", "AR1") %in% oos_csv$.model_desc))
  expect_equal(nrow(oos_csv), nrow(fit$nowcast_oos) + nrow(fit$benchmarks$oos) + nrow(fit$anchored$oos))
  # the MCS still runs on the models and the Ensemble only
  expect_false(any(c("Naive", "MA4", "AR1") %in% rownames(out$MCS_results)))
})

# =============================================================================
# 4. A target kept in levels (not differenced) gets benchmarks too
#    (0.0.7.1 and earlier returned empty benchmarks in that case)
# =============================================================================

test_that("benchmarks are computed when the target is not differenced", {
  skip_on_cran()
  d <- make_bm_data(40)
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(42)
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 42,
                 difference = "none", compute_shap = FALSE)
  ))
  expect_identical(fit$nonstat_depvar, 0)
  bm <- fit$benchmarks
  expect_false(is.null(bm))

  # nowcast date: level forecasts from the 39 observed values
  expect_identical(unique(bm$nowcast$window_n), 39L)
  lvl <- offline_uni(d$gdp, d$date, d$date[40])
  expect_equal(bm$nowcast$.pred[bm$nowcast$.model_desc == "Naive"], unname(lvl["naive"]))
  expect_equal(bm$nowcast$.pred[bm$nowcast$.model_desc == "MA4"],   unname(lvl["ma4"]))
  expect_equal(bm$nowcast$.pred[bm$nowcast$.model_desc == "AR1"],   unname(lvl["ar1"]))

  # out-of-sample record: in levels, the naive forecast is the last observed level
  expect_true(all(bm$oos$window_n > 0))
  expect_false(anyNA(bm$oos$.pred_oos[bm$oos$.model_desc == "Naive"]))
  t <- sort(unique(bm$oos$date))[5]
  expect_equal(bm$oos$.pred_oos[bm$oos$.model_desc == "Naive" & bm$oos$date == t],
               unname(offline_uni(d$gdp, d$date, t)["naive"]))
})

# =============================================================================
# 5. The horizon (0.0.8.4): a date two steps after the last
#    observed value takes the two-step AR(1) forecast; naive and MA(4) do not
#    depend on the horizon
# =============================================================================

test_that("univariate_benchmarks() iterates the AR(1) over the horizon from the last observed value", {
  d <- make_bm_data(40)
  d$gdp[39:40] <- NA                        # two nowcast rows
  b <- univariate_benchmarks(d$gdp, d$date, d$date[39:40])
  expect_identical(b$horizon, c(1L, 2L))
  expect_identical(b$window_n, c(38L, 38L))
  h <- d$gdp[1:38]
  ar <- as.numeric(predict(arima(h, order = c(1, 0, 0)), n.ahead = 2)$pred)
  expect_equal(b$AR1, ar)
  expect_false(isTRUE(all.equal(b$AR1[1], b$AR1[2])))
  expect_equal(b$Naive, rep(h[38], 2))
  expect_equal(b$MA4, rep(mean(h[35:38]), 2))
  # a historical date is one step from the value before it, as before
  b1 <- univariate_benchmarks(d$gdp, d$date, d$date[20])
  expect_identical(b1$horizon, 1L)
  expect_equal(b1$AR1, unname(offline_uni(d$gdp, d$date, d$date[20])["ar1"]))
})
