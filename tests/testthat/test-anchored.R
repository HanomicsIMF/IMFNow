# =============================================================================
# AR-anchored nowcast: the Ensemble and the best model each combined with
# the AR(1) benchmark, w x AR(1) + (1 - w) x nowcast, w chosen
# leave-future-out on the out-of-sample record; returned by macroNowcast()
# in $anchored with a conformal band, placed by outputNowcast() next to the
# models in the out-of-sample loss table and the exports.
# =============================================================================

make_anc_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

# An independent definition of the leave-future-out combination, written
# outside the package.
offline_lfo_combine <- function(y, m, a, min_prior = 8L, wgrid = seq(0, 1, by = 0.1)) {
  n <- length(y); out <- rep(NA_real_, n); w_used <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    prior <- which(seq_len(n) < i & !is.na(y) & !is.na(m) & !is.na(a))
    if (length(prior) < min_prior || is.na(m[i]) || is.na(a[i])) next
    mse <- sapply(wgrid, function(w) mean((w * a[prior] + (1 - w) * m[prior] - y[prior])^2))
    w <- wgrid[which.min(mse)]; w_used[i] <- w; out[i] <- w * a[i] + (1 - w) * m[i]
  }
  list(pred = out, w = w_used)
}

# The additive conformal half-width of the package's intervals.
offline_half_width <- function(e, level) {
  s <- sort(e[is.finite(e)]); n <- length(s)
  if (n < 5) return(NA_real_)
  k <- ceiling(level * (n + 1)); if (k > n) Inf else s[k]
}

.anc_cache <- new.env(parent = emptyenv())
anc_fixture <- function() {
  if (is.null(.anc_cache$fit)) {
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    set.seed(42)
    .anc_cache$fit <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = make_anc_data(40),
                   models_list = .default_models[c("Elast", "Cubist")],
                   grid_levels = 5, cv_param = list(reps = 5), seed = 42, shap_B = 10L)
    ))
  }
  .anc_cache$fit
}

# =============================================================================
# 1. anchored_nowcast() and anchor_weight() match the offline definition
# =============================================================================

test_that("anchored_nowcast() reproduces the leave-future-out combination of the evaluation scripts", {
  set.seed(7)
  n <- 30
  d <- seq(as.Date("2015-01-01"), by = "quarter", length.out = n)
  y <- as.numeric(arima.sim(list(ar = 0.7), n)) + 3
  a <- c(NA, 3 + 0.7 * (y[-n] - 3)) + rnorm(n, 0, 0.2)
  m <- y + rnorm(n, 0, 1.5)
  m[c(4, 12)] <- NA                     # the suite missing at two dates
  a[20] <- NA                           # and the AR(1) at one

  out <- anchored_nowcast(y, m, a, d)
  ref <- offline_lfo_combine(y, m, a)

  expect_identical(names(out), c("date", ".pred", "w_ar", "n_prior"))
  expect_identical(out$date, d)
  expect_equal(out$.pred, ref$pred)
  expect_equal(out$w_ar, ref$w)
  expect_true(all(out$w_ar[!is.na(out$w_ar)] %in% seq(0, 1, by = 0.1)))

  # no value until eight prior dates with all three components; a missing
  # component gives NA at that date but still no weight is "spent"
  first <- which(!is.na(out$.pred))[1]
  expect_identical(out$n_prior[first], 8L)
  expect_true(all(is.na(out$.pred[seq_len(first - 1)])))
  expect_true(is.na(out$.pred[12]) && is.na(out$.pred[20]))
  expect_identical(out$n_prior[13], out$n_prior[12])   # row 12 (NA suite) is not a prior error for row 13
  expect_identical(out$n_prior[n], sum(is.finite(y[-n]) & is.finite(m[-n]) & is.finite(a[-n])))

  # the weight at the end of the record is anchor_weight() on the whole record
  # minus the last date, and anchor_weight() on the whole record is what the
  # nowcast uses
  expect_equal(out$w_ar[n], anchor_weight(y[-n], m[-n], a[-n]))
  w_all <- anchor_weight(y, m, a)
  sse <- sapply(seq(0, 1, by = 0.1), function(w) sum((w * a + (1 - w) * m - y)^2, na.rm = TRUE))
  expect_equal(w_all, seq(0, 1, by = 0.1)[which.min(sse)])
  expect_true(is.na(anchor_weight(y[1:7], m[1:7], a[1:7])))
  expect_true(is.na(anchor_weight(y[1:9], m[1:9], a[1:9], min_prior = 9L)))   # row 1 has NA ar

  # a smaller grid and a longer minimum are honoured; dates out of order are sorted
  out2 <- anchored_nowcast(y, m, a, d, grid = c(0, 0.5, 1), min_prior = 12L)
  expect_true(all(out2$w_ar[!is.na(out2$w_ar)] %in% c(0, 0.5, 1)))
  expect_identical(out2$n_prior[which(!is.na(out2$.pred))[1]], 12L)
  perm <- sample(n)
  out3 <- anchored_nowcast(y[perm], m[perm], a[perm], d[perm])
  expect_equal(out3, out)

  # the anchored value never does worse than the better component on the
  # record it was chosen on: in-sample, the chosen w has SSE <= w = 0 and w = 1
  ok <- is.finite(y) & is.finite(m) & is.finite(a)
  sse_w <- sum((w_all * a[ok] + (1 - w_all) * m[ok] - y[ok])^2)
  expect_lte(sse_w, min(sum((m[ok] - y[ok])^2), sum((a[ok] - y[ok])^2)))
})

# =============================================================================
# 2. macroNowcast() stores the anchored record and the anchored nowcasts
# =============================================================================

test_that("macroNowcast() returns the anchored series over the record and the anchored nowcasts with bands", {
  skip_on_cran()
  fit <- anc_fixture()
  d   <- make_anc_data(40)
  anc <- fit$anchored
  best <- fit$best_model_name

  expect_type(anc, "list")
  expect_identical(anc$best_model, best)
  expect_s3_class(anc$oos, "data.frame")
  # the record's layout without `n_members` (the Ensemble's members, 0.0.9.1), plus the anchored columns
  expect_identical(names(anc$oos), c(setdiff(names(fit$nowcast_oos), "n_members"), "w_ar", "n_prior"))
  expect_setequal(unique(anc$oos$.model_desc), c("Anchored_Ensemble", "Anchored_Best"))

  # one row per record date for each series, in the record's layout
  oos_dates <- sort(unique(fit$nowcast_oos$date))
  for (nm in c("Anchored_Ensemble", "Anchored_Best")) {
    sub <- anc$oos[anc$oos$.model_desc == nm, ]
    expect_identical(sub$date, oos_dates)
    ref <- unique(fit$nowcast_oos[, c("date", "actual", "window_n")])
    expect_equal(sub$actual, ref$actual[match(sub$date, ref$date)])
    expect_identical(sub$window_n, ref$window_n[match(sub$date, ref$date)])
  }

  # the record is the leave-future-out combination of the stored record and
  # the AR(1) benchmark, on the record's scale (first differences here)
  expect_identical(fit$nonstat_depvar, 1)
  ar <- fit$benchmarks$oos[fit$benchmarks$oos$.model_desc == "AR1", ]
  ar <- ar$.pred_oos[match(oos_dates, ar$date)]
  for (nm in c(Anchored_Ensemble = "Ensemble", Anchored_Best = best)) {
    sub <- anc$oos[anc$oos$.model_desc == names(which(c(Anchored_Ensemble = "Ensemble", Anchored_Best = best) == nm)), ]
    s <- fit$nowcast_oos[fit$nowcast_oos$.model_desc == nm, ]
    s <- s$.pred_oos[match(oos_dates, s$date)]
    ref <- offline_lfo_combine(sub$actual, s, ar)
    expect_equal(sub$.pred_oos, ref$pred, info = nm)
    expect_equal(sub$w_ar, ref$w, info = nm)
    expect_true(sum(is.finite(sub$.pred_oos)) >= 5, info = nm)
    expect_identical(sub$n_prior[which(is.finite(sub$.pred_oos))[1]], 8L)
  }

  # the anchored nowcast: in levels, at every confidence level of the
  # per-model table, with the weight chosen on the whole record and the
  # additive conformal band of the combination errors
  nc <- anc$nowcast
  expect_s3_class(nc, "data.frame")
  expect_identical(names(nc), c("date", ".model_desc", ".pred", ".pred_lower", ".pred_upper",
                                "conf_level", "w_ar", "n_scores"))
  levels <- sort(unique(fit$nowcast_all_models$conf_level))
  expect_identical(sort(unique(nc$conf_level)), levels)
  expect_identical(unique(nc$date), d$date[40])
  expect_equal(nrow(nc), 2L * length(levels))

  ar_now <- fit$benchmarks$nowcast$.pred[fit$benchmarks$nowcast$.model_desc == "AR1"]
  for (nm in c("Anchored_Ensemble", "Anchored_Best")) {
    suite_id <- if (nm == "Anchored_Ensemble") "Ensemble" else best
    sub <- anc$oos[anc$oos$.model_desc == nm, ]
    s <- fit$nowcast_oos[fit$nowcast_oos$.model_desc == suite_id, ]
    w <- anchor_weight(sub$actual, s$.pred_oos[match(sub$date, s$date)], ar)
    err <- abs(sub$actual - sub$.pred_oos)
    rows <- nc[nc$.model_desc == nm, ]
    expect_true(all(rows$w_ar == w), info = nm)
    expect_true(all(rows$n_scores == sum(is.finite(err))), info = nm)
    for (cl in levels) {
      r <- rows[rows$conf_level == cl, ]
      suite_now <- fit$nowcast_all_models$.pred[fit$nowcast_all_models$.model_desc == suite_id &
                                                  fit$nowcast_all_models$conf_level == cl &
                                                  fit$nowcast_all_models$date == d$date[40]]
      expect_equal(r$.pred, w * ar_now + (1 - w) * suite_now, info = paste(nm, cl))
      hw <- offline_half_width(err, cl)
      expect_equal(r$.pred_lower, r$.pred - hw, info = paste(nm, cl))
      expect_equal(r$.pred_upper, r$.pred + hw, info = paste(nm, cl))
    }
  }
  # the nowcast lies between its two components (a convex combination)
  r <- nc[nc$.model_desc == "Anchored_Ensemble" & nc$conf_level == fit$conf_level, ]
  ens_now <- fit$nowcast_all_models$.pred[fit$nowcast_all_models$.model_desc == "Ensemble" &
                                            fit$nowcast_all_models$conf_level == fit$conf_level &
                                            fit$nowcast_all_models$date == d$date[40]]
  expect_true(r$.pred >= min(ar_now, ens_now) - 1e-8 && r$.pred <= max(ar_now, ens_now) + 1e-8)

  # the models' record, the benchmarks and the headline nowcast are untouched
  expect_false(any(c("Anchored_Ensemble", "Anchored_Best") %in% fit$nowcast_oos$.model_desc))
  expect_false(any(c("Anchored_Ensemble", "Anchored_Best") %in% fit$nowcast_all_models$.model_desc))
  expect_identical(names(fit$nowcast), c("date", ".pred", ".pred_lower", ".pred_upper"))
})

test_that("the anchored nowcast is NULL without an out-of-sample record", {
  skip_on_cran()
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(42)
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = make_anc_data(40), models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 42,
                 compute_intervals = FALSE, compute_shap = FALSE)
  ))
  expect_null(fit$nowcast_oos)
  expect_null(fit$anchored)
})

# =============================================================================
# 3. outputNowcast(): loss table, exports, MCS untouched
# =============================================================================

test_that("outputNowcast() reports the anchored nowcasts in the loss table and the exports", {
  skip_on_cran()
  fit <- anc_fixture()
  tmp <- withr::local_tempdir()
  out <- suppressWarnings(suppressMessages(
    outputNowcast(fit, country_iso3 = "UGA", start_date = as.Date("2010-01-01"),
                  save_path = tmp, export_csv = TRUE, display_plots = FALSE, save_plots = FALSE)))

  lt <- out$oos_loss_table
  expect_setequal(lt$model, c(fit$all_results$wflow_id, "Ensemble", "Naive", "MA4", "AR1",
                              "Anchored_Ensemble", "Anchored_Best"))
  expect_identical(unique(lt$kind[lt$model %in% c("Anchored_Ensemble", "Anchored_Best")]), "anchored")
  expect_true(all(diff(lt$rmse) >= 0))
  # on the dates where the Ensemble is finite; RMSE recomputed by hand
  ens_dates <- fit$nowcast_oos$date[fit$nowcast_oos$.model_desc == "Ensemble" & is.finite(fit$nowcast_oos$.pred_oos)]
  ae <- fit$anchored$oos[fit$anchored$oos$.model_desc == "Anchored_Ensemble" & fit$anchored$oos$date %in% ens_dates, ]
  ae <- ae[is.finite(ae$.pred_oos), ]
  expect_identical(lt$n[lt$model == "Anchored_Ensemble"], nrow(ae))
  expect_equal(lt$rmse[lt$model == "Anchored_Ensemble"], sqrt(mean((ae$.pred_oos - ae$actual)^2)))
  expect_true(lt$n[lt$model == "Anchored_Ensemble"] < lt$n[lt$model == "Ensemble"])
  # the relative RMSE of a row divides by the naive RMSE on that row's own
  # dates (the anchored rows cover fewer dates than the others)
  nv_a <- fit$benchmarks$oos[fit$benchmarks$oos$.model_desc == "Naive" & fit$benchmarks$oos$date %in% ae$date, ]
  expect_equal(lt$rmse_rel_naive[lt$model == "Anchored_Ensemble"],
               lt$rmse[lt$model == "Anchored_Ensemble"] / sqrt(mean((nv_a$.pred_oos - nv_a$actual)^2)))
  expect_equal(lt$rmse_rel_naive[lt$model == "Ensemble"], lt$rmse[lt$model == "Ensemble"] / lt$rmse[lt$model == "Naive"])

  expect_equal(out$anchored_nowcast, fit$anchored$nowcast)
  expect_true(file.exists(file.path(tmp, "nowcast_anchored.csv")))
  anc_csv <- read.csv(file.path(tmp, "nowcast_anchored.csv"))
  expect_identical(names(anc_csv), names(fit$anchored$nowcast))
  expect_equal(nrow(anc_csv), nrow(fit$anchored$nowcast))
  oos_csv <- read.csv(file.path(tmp, "nowcast_out_of_sample.csv"))
  expect_true(all(c("Anchored_Ensemble", "Anchored_Best") %in% oos_csv$.model_desc))
  expect_equal(nrow(oos_csv), nrow(fit$nowcast_oos) + nrow(fit$benchmarks$oos) + nrow(fit$anchored$oos))

  # the MCS still runs on the models and the Ensemble only
  expect_false(any(c("Anchored_Ensemble", "Anchored_Best") %in% rownames(out$MCS_results)))
  expect_identical(out$MCS_loss_basis, "out_of_sample")
})

# =============================================================================
# 4. A target kept in levels: the record and the nowcast are on one scale
# =============================================================================

test_that("with a target in levels the anchored nowcast combines level values", {
  skip_on_cran()
  d <- make_anc_data(40)
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(42)
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 42,
                 difference = "none", compute_shap = FALSE)
  ))
  expect_identical(fit$nonstat_depvar, 0)
  anc <- fit$anchored
  expect_false(is.null(anc))
  # with a single model the best model is the Ensemble: the two series coincide
  e <- anc$oos[anc$oos$.model_desc == "Anchored_Ensemble", ]
  b <- anc$oos[anc$oos$.model_desc == "Anchored_Best", ]
  expect_equal(e$.pred_oos, b$.pred_oos)
  expect_equal(e$w_ar, b$w_ar)
  # the record is in levels: the anchored values are convex combinations of
  # the level record and the level AR(1) forecast
  ar <- fit$benchmarks$oos[fit$benchmarks$oos$.model_desc == "AR1", ]
  s  <- fit$nowcast_oos[fit$nowcast_oos$.model_desc == "Ensemble", ]
  i  <- which(is.finite(e$.pred_oos))
  lo <- pmin(ar$.pred_oos[match(e$date[i], ar$date)], s$.pred_oos[match(e$date[i], s$date)])
  hi <- pmax(ar$.pred_oos[match(e$date[i], ar$date)], s$.pred_oos[match(e$date[i], s$date)])
  expect_true(all(e$.pred_oos[i] >= lo - 1e-8 & e$.pred_oos[i] <= hi + 1e-8))
  nc <- anc$nowcast[anc$nowcast$.model_desc == "Anchored_Ensemble" & anc$nowcast$conf_level == fit$conf_level, ]
  expect_equal(nc$w_ar, anchor_weight(e$actual, s$.pred_oos[match(e$date, s$date)], ar$.pred_oos[match(e$date, ar$date)]))
})
