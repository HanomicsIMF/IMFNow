# =============================================================================
# Multi-missing fallback (Stage 1 step 4): rows with two or more missing
# predictors in the nowcast row return a finite nowcast under
# na_handling = "impute_linear"; a row with one gap is unchanged (the recipe's
# step_impute_linear still imputes it); impute_predictors_linear() regresses
# each gap on the predictors observed in the row and forward fills when no
# regression is possible, with a warning naming the cells.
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
  expect_message(fit2 <- fit_uga(d2), "Filled 2 predictor gap\\(s\\) in 1 row\\(s\\)")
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
