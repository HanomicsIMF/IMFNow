# =============================================================================
# Multi-missing fallback (Stage 1 step 4): rows with two or more missing
# predictors in the nowcast row return a finite nowcast under
# na_handling = "impute_linear"; a row with one gap is unchanged (the recipe's
# step_impute_linear still imputes it); impute_predictors_linear() regresses
# each gap on the predictors observed in the row and forward fills when no
# regression is possible, with a warning naming the cells. Since 0.0.8.4
# only the nowcast rows are filled, within the predictor's
# range over the fitted sample; a historical row with a gap stays out of the
# fitted sample and of the out-of-sample record, in extract_all_results()
# as well, which takes the fitted sample from the fit.
# =============================================================================

uga_mm <- function() as.data.frame(IMFNow::data_example$UGA)

# A column-by-column imputation (every other predictor as regressor, as
# recipes::step_impute_linear() does): the reference for the one-gap rows.
old_impute <- function(data, predictor_vars, training_rows) {
  for (col in predictor_vars[vapply(data[predictor_vars], anyNA, logical(1))]) {
    other_cols <- setdiff(predictor_vars, col)
    fit_data <- data[training_rows, c(col, other_cols), drop = FALSE]
    fit_data <- fit_data[stats::complete.cases(fit_data), , drop = FALSE]
    fit <- stats::lm(stats::reformulate(other_cols, response = col), data = fit_data)
    na_idx <- which(is.na(data[[col]]))
    pred_input <- data[na_idx, other_cols, drop = FALSE]
    ok <- stats::complete.cases(pred_input)
    data[[col]][na_idx[ok]] <- stats::predict(fit, newdata = pred_input[ok, , drop = FALSE])
  }
  data
}

fit_uga <- function(d) {
  suppressWarnings(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 1,
                 compute_intervals = FALSE, compute_shap = FALSE)
  )
}

# =============================================================================
# 1. impute_predictors_linear(): one gap unchanged, several gaps regressed on
#    the observed predictors, nothing observed -> forward fill with a warning
# =============================================================================

test_that("impute_predictors_linear() keeps the one-gap result and regresses several gaps on the observed predictors", {
  set.seed(7)
  n <- 40
  x1 <- seq_len(n) + rnorm(n, sd = 0.5)
  d <- data.frame(date = seq(as.Date("2015-01-01"), by = "quarter", length.out = n),
                  x1 = x1, x2 = 2 * x1 + rnorm(n, sd = 0.2),
                  x3 = -x1 + 5 + rnorm(n, sd = 0.2), x4 = 0.5 * x1 + rnorm(n, sd = 0.2))
  preds <- c("x1", "x2", "x3", "x4")
  train <- 1:(n - 3)

  # one gap per row: identical to the previous implementation
  d1 <- d; d1$x2[n] <- NA; d1$x3[n - 1] <- NA
  new <- impute_predictors_linear(d1, preds, training_rows = train)
  old <- old_impute(d1, preds, training_rows = train)
  expect_equal(new[preds], old[preds])
  expect_null(attr(new, "imputation_fallback"))

  # two gaps in the last row: each regressed on the two observed predictors,
  # close to the generating line, far from the training mean
  d2 <- d; d2$x2[n] <- NA; d2$x3[n] <- NA
  expect_silent(out2 <- impute_predictors_linear(d2, preds, training_rows = train))
  expect_false(anyNA(out2[preds]))
  expect_equal(out2$x2[n], 2 * d$x1[n], tolerance = 0.05)
  expect_equal(out2$x3[n], -d$x1[n] + 5, tolerance = 0.05)
  expect_gt(abs(out2$x2[n] - mean(d$x2[train])), 5)
  ref <- stats::lm(x2 ~ x1 + x4, data = d[train, ])
  expect_equal(out2$x2[n], unname(predict(ref, newdata = d[n, ])))

  # every predictor missing in the last row: forward fill, named in a warning
  d3 <- d; d3[n, preds] <- NA
  expect_warning(out3 <- impute_predictors_linear(d3, preds, training_rows = train),
                 "no regression possible for 4 cell")
  expect_equal(unlist(out3[n, preds]), unlist(d[n - 1, preds]))
  fb <- attr(out3, "imputation_fallback")
  expect_identical(nrow(fb), 4L)
  expect_true(all(fb$rule == "forward_fill"))
  expect_identical(unique(fb$date), d$date[n])
  expect_silent(impute_predictors_linear(d3, preds, training_rows = train, quiet = TRUE))

  # nothing observed and nothing before: training mean
  d4 <- d; d4[1, preds] <- NA
  expect_warning(out4 <- impute_predictors_linear(d4, preds, training_rows = train), "training mean")
  expect_equal(out4$x1[1], mean(d4$x1[train], na.rm = TRUE))
  expect_identical(attr(out4, "imputation_fallback")$rule, rep("mean", 4))
})

# =============================================================================
# 2. macroNowcast(): two and three missing predictors in the nowcast row give
#    a finite nowcast; one missing predictor goes through the recipe as before
# =============================================================================

test_that("macroNowcast() returns a finite nowcast with two or three predictors missing in the nowcast row", {
  skip_on_cran()
  d <- uga_mm()
  last <- nrow(d)

  d2 <- d; d2[last, c("reer", "ciea")] <- NA
  expect_message(fit2 <- fit_uga(d2), "Filled 2 predictor gap\\(s\\) in 1 nowcast row\\(s\\)")
  expect_true(is.finite(tail(fit2$nowcast$.pred, 1)))
  expect_false(anyNA(fit2$data_nowcast[fit2$data_nowcast$date == d$date[last], c("reer", "ciea")]))

  d3 <- d; d3[last, c("reer", "ciea", "wui")] <- NA
  expect_message(fit3 <- fit_uga(d3), "Filled 3 predictor gap\\(s\\)")
  expect_true(is.finite(tail(fit3$nowcast$.pred, 1)))

  # the whole nowcast row missing: forward fill, warned
  d_all <- d; d_all[last, setdiff(names(d), c("date", "gdp"))] <- NA
  expect_warning(fit_all <- suppressMessages(
    macroNowcast(gdp ~ ., data = d_all, models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 1,
                 compute_intervals = FALSE, compute_shap = FALSE)),
    "no regression possible")
  expect_true(is.finite(tail(fit_all$nowcast$.pred, 1)))
})

test_that("macroNowcast() leaves a single missing predictor to the recipe's imputation", {
  skip_on_cran()
  d <- uga_mm()
  last <- nrow(d)
  d1 <- d; d1[last, "reer"] <- NA
  msgs <- character(0)
  fit1 <- withCallingHandlers(fit_uga(d1), message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_false(any(grepl("Filled .* predictor gap", msgs)))
  # the gap is still in the model data (the recipe imputes it at bake time)
  row <- fit1$data_nowcast[fit1$data_nowcast$date == d$date[last], , drop = FALSE]
  expect_true(is.na(row$reer))
  nc <- tail(fit1$nowcast$.pred, 1)
  expect_true(is.finite(nc))
  # and the nowcast is the recipe route's prediction on that row
  expect_equal(nc, as.numeric(predict(fit1$final_fit, new_data = row)$.pred))
})

# =============================================================================
# 3. 0.0.8.4: a historical row with gaps is never filled; one fitted sample
#    for macroNowcast() and extract_all_results(); the fill of a nowcast row
#    is bounded; a mostly missing nowcast row is warned about
# =============================================================================

test_that("a historical row with two missing predictors stays out of the fitted sample and the record", {
  skip_on_cran()
  d <- uga_mm()
  n <- nrow(d)
  gap_date <- d$date[n - 12]
  d[n - 12, c("reer", "ciea")] <- NA
  msgs <- character(0)
  fit <- withCallingHandlers(
    suppressWarnings(macroNowcast(gdp ~ ., data = d, models_list = .default_models["Elast"],
                                  grid_levels = 3, cv_param = list(reps = 3), seed = 1,
                                  compute_shap = FALSE)),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  # not filled, not fitted, not a calibration date; said once
  expect_false(any(grepl("Filled .* predictor gap", msgs)))
  expect_true(any(grepl("left out of the fitted sample and the out-of-sample record", msgs) &
                  grepl(format(gap_date), msgs) & grepl("reer", msgs) & grepl("ciea", msgs)))
  row <- fit$data_nowcast[fit$data_nowcast$date == gap_date, , drop = FALSE]
  expect_true(all(is.na(row[, c("reer", "ciea")])))
  expect_false(gap_date %in% fit$data_fit$date)
  expect_equal(nrow(fit$data_fit), nrow(tidyr::drop_na(fit$data_nowcast)))
  expect_false(gap_date %in% fit$nowcast_oos$date)
  # extract_all_results() works on the same sample: the record it returns
  # is the fit's record
  res <- suppressWarnings(extract_all_results(fit, conf_level = 0.9, conf_method = "split"))
  oos <- attr(res, "oos_predictions")
  expect_false(gap_date %in% oos$date)
  expect_true(all(oos$date %in% fit$data_fit$date))
  # the refit check is there, one row per model, nothing flagged on a sane fit
  rc <- fit$diagnostics$refit_check
  expect_identical(rc$.model_desc, "normalized_Elast")
  expect_true(is.finite(rc$ratio)); expect_false(rc$flagged); expect_false(rc$constant)
})

test_that("the fill of a nowcast row is kept within the predictor's range over the fitted sample", {
  skip_on_cran()
  d <- uga_mm()
  n <- nrow(d)
  d$gdp[n] <- NA
  # two gaps in the nowcast row, with the observed predictors pushed far out
  # so that the regression extrapolates
  d[n, c("reer", "ciea")] <- NA
  others <- setdiff(names(d), c("date", "gdp", "reer", "ciea"))
  d[n, others] <- d[n, others] + 50 * vapply(d[others], sd, numeric(1), na.rm = TRUE)
  msgs <- character(0)
  fit <- withCallingHandlers(
    suppressWarnings(macroNowcast(gdp ~ ., data = d, models_list = .default_models["Elast"],
                                  grid_levels = 3, cv_param = list(reps = 3), seed = 1,
                                  compute_intervals = FALSE, compute_shap = FALSE)),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_true(any(grepl("regressed outside that range", msgs)))
  row <- fit$data_nowcast[fit$data_nowcast$date == d$date[n], ]
  fitted <- fit$data_fit
  for (v in c("reer", "ciea")) {
    expect_gte(row[[v]], min(fitted[[v]])); expect_lte(row[[v]], max(fitted[[v]]))
  }
  expect_true(is.finite(tail(fit$nowcast$.pred, 1)))
})

test_that("a nowcast row with more than half of its predictors missing is warned about", {
  skip_on_cran()
  d <- uga_mm()
  n <- nrow(d)
  d$gdp[n] <- NA
  preds <- setdiff(names(d), c("date", "gdp"))
  d[n, preds[seq_len(ceiling(length(preds) / 2) + 1)]] <- NA
  expect_warning(
    suppressMessages(macroNowcast(gdp ~ ., data = d, models_list = .default_models["Elast"],
                                  grid_levels = 3, cv_param = list(reps = 3), seed = 1,
                                  compute_intervals = FALSE, compute_shap = FALSE)),
    "More than half of the predictors are missing")
})

# =============================================================================
# 4. 0.0.8.5: a historical row with gaps the recipe cannot impute is predicted
#    by no model; the interval step runs with the random forest in the suite;
#    the fit is the one obtained with the row deleted from the data
# =============================================================================

uga_wide <- function() {
  d <- uga_mm()
  set.seed(11)
  # five noise predictors on top of the ten of the example so that every
  # value of the forest's mtry range (1 to 15) is a valid configuration
  for (k in 1:5) d[[sprintf("z%02d", k)]] <- rnorm(nrow(d))
  d
}

fit_uga_rf <- function(d) {
  suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models[c("Elast", "RF")],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 1,
                 conf_method = "split", compute_shap = FALSE)
  ))
}

test_that("a historical row with gaps the recipe cannot impute is predicted by no model and does not abort the interval step", {
  skip_on_cran()
  d <- uga_wide()
  n <- nrow(d)
  gap_date <- d$date[n - 12]
  preds <- setdiff(names(d), c("date", "gdp"))
  d[n - 12, preds[1:8]] <- NA                 # eight of fifteen: no regression imputation possible
  fit <- fit_uga_rf(d)
  expect_false(isTRUE(fit$intervals_failed))
  expect_true(is.data.frame(fit$nowcast_all_models))
  expect_identical(nrow(fit$diagnostics$failed_fits), 0L)
  # the gap row is in no table
  expect_false(gap_date %in% fit$nowcast$date)
  expect_false(gap_date %in% fit$nowcast_all_models$date)
  expect_false(gap_date %in% fit$nowcast_oos$date)
  # the tables cover the fitted sample and the nowcast row
  expect_setequal(fit$nowcast$date, c(fit$data_fit$date, d$date[n]))
  rf <- fit$nowcast_all_models[fit$nowcast_all_models$.model_desc == "normalized_RF", ]
  expect_true(all(is.finite(rf$.pred)))
  expect_true(d$date[n] %in% rf$date)
  # the fitted sample is still the complete rows, and every model is
  # checked against its cross-validated error on it
  expect_equal(nrow(fit$data_fit), nrow(tidyr::drop_na(fit$data_nowcast)))
  rc <- fit$diagnostics$refit_check
  expect_setequal(rc$.model_desc, c("normalized_Elast", "normalized_RF"))
  expect_true(all(is.finite(rc$insample)))
})

test_that("a model whose prediction over the table fails keeps NA rows and the step goes on", {
  skip_on_cran()
  d <- uga_mm()
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models[c("Elast", "PLS")],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 1,
                 compute_intervals = FALSE, compute_shap = FALSE)))
  # the second model's table data loses a predictor: its prediction fails
  calls <- 0L
  local_mocked_bindings(
    .fill_target_lags_model = function(fit, data, depvar, lags_y) {
      calls <<- calls + 1L
      if (calls == 2L) data$reer <- NULL
      data
    },
    .package = "IMFNow")
  expect_warning(
    res <- suppressMessages(extract_all_results(fit, conf_level = 0.9, conf_method = "split")),
    "prediction over the fitted sample and the nowcast rows failed for normalized_PLS")
  ff <- attr(res, "failed_fits")
  expect_true(any(ff$stage == "table" & ff$.model_desc == "normalized_PLS"))
  pls <- res[res$.model_desc == "normalized_PLS", ]
  el  <- res[res$.model_desc == "normalized_Elast", ]
  expect_true(nrow(pls) > 0 && all(is.na(pls$.pred)))
  expect_true(all(is.finite(el$.pred)))
  expect_equal(sort(unique(pls$date)), sort(unique(el$date)))
})
