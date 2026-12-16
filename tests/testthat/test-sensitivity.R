# =============================================================================
# nowcast_sensitivity(): the shift of the best-model nowcast when one
# predictor of the nowcast row is missing, under the recipe's linear
# imputation and under forward fill, without refitting (the working paper's
# "Sensitivity to a late predictor release" exercise).
# =============================================================================

make_sens_data <- function(n = 40, n_missing = 1) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[(n - n_missing + 1):n] <- NA
  df
}

sens_fit <- function(data = make_sens_data(40), ...) {
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(42)
  suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = data, models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 42,
                 compute_intervals = FALSE, compute_shap = FALSE, ...)
  ))
}

test_that("nowcast_sensitivity() reproduces the paper's exercise on the fitted workflow", {
  skip_on_cran()
  fit <- sens_fit()
  out <- nowcast_sensitivity(fit)
  d   <- fit$data_nowcast
  nd  <- max(d$date[is.na(d$gdp)])

  expect_s3_class(out, "data.frame")
  expect_identical(names(out), c("predictor", "observed_value", "previous_value", "nowcast_observed",
                                 "nowcast_imputed", "nowcast_forward_fill", "shift_imputed", "shift_forward_fill"))
  expect_setequal(out$predictor, c("cpi", "ip"))
  expect_identical(attr(out, "date"), nd)

  # the paper's definition, step by step on the fitted workflow
  row  <- d[d$date == nd, ]
  prev <- d[d$date == max(d$date[d$date < nd]), ]
  pr   <- function(r) as.numeric(predict(fit$final_fit, new_data = r)$.pred)
  base <- pr(row)
  expect_true(all(out$nowcast_observed == base))
  expect_equal(base, fit$nowcast$.pred[fit$nowcast$date == nd] - fit$data_nowcast_orig$gdp[fit$data_nowcast_orig$date < nd][sum(fit$data_nowcast_orig$date < nd)],
               tolerance = 1e-6)   # the fitted units: the nowcast in levels minus the lagged level
  differenced <- fit$differencing$variable[fit$differencing$differenced]
  expect_true("gdp" %in% differenced)
  for (v in c("cpi", "ip")) {
    r_imp <- row; r_imp[[v]] <- NA_real_
    r_ff  <- row; r_ff[[v]]  <- if (v %in% differenced) 0 else prev[[v]]
    o <- out[out$predictor == v, ]
    expect_equal(o$observed_value, row[[v]])
    expect_equal(o$previous_value, prev[[v]])
    expect_equal(o$nowcast_imputed, pr(r_imp), info = v)
    expect_equal(o$nowcast_forward_fill, pr(r_ff), info = v)
    expect_equal(o$shift_imputed, pr(r_imp) - base, info = v)
    expect_equal(o$shift_forward_fill, pr(r_ff) - base, info = v)
  }
  # the recipe fills the gap: the imputed predictions exist (a model that
  # shrank every coefficient to zero, as the Elastic Net can on these
  # noise predictors, gives zero shifts, which is a correct answer)
  expect_true(all(is.finite(out$nowcast_imputed)))
  # sorted by the size of the imputation shift
  expect_true(all(diff(abs(out$shift_imputed)) <= 0))

  # a subset of predictors, and the checks
  one <- nowcast_sensitivity(fit, predictors = "ip")
  expect_identical(one$predictor, "ip")
  expect_equal(one$shift_imputed, out$shift_imputed[out$predictor == "ip"])
  expect_error(nowcast_sensitivity(fit, predictors = "nope"), "Not predictors of the fit")
  expect_error(nowcast_sensitivity(fit, date = "2015-01-01"), "not a nowcast date")
  expect_error(nowcast_sensitivity(list()), "must be a fit")
})

test_that("nowcast_sensitivity() handles several nowcast dates and the other missing-data rules", {
  skip_on_cran()
  fit <- sens_fit(make_sens_data(40, n_missing = 2))
  d <- fit$data_nowcast
  nds <- d$date[is.na(d$gdp)]
  expect_length(nds, 2L)
  last  <- nowcast_sensitivity(fit)
  first <- nowcast_sensitivity(fit, date = nds[1])
  expect_identical(attr(last, "date"), nds[2])
  expect_identical(attr(first, "date"), nds[1])
  # the previous row of the second nowcast date is the first nowcast row
  expect_equal(last$previous_value[last$predictor == "cpi"], d$cpi[d$date == nds[1]])
  expect_equal(first$observed_value[first$predictor == "cpi"], d$cpi[d$date == nds[1]])
  expect_equal(last$observed_value[last$predictor == "cpi"], d$cpi[d$date == nds[2]])

  # forward fill: no imputation step in the recipe, so the imputed column is NA
  fit_ff <- sens_fit(na_handling = "forward_fill")
  expect_message(out_ff <- nowcast_sensitivity(fit_ff), "carries no imputation step")
  expect_true(all(is.na(out_ff$nowcast_imputed)))
  expect_true(all(is.finite(out_ff$nowcast_forward_fill)))
})

test_that("nowcast_sensitivity() needs a nowcast row", {
  skip_on_cran()
  d <- make_sens_data(40); d$gdp[40] <- 1
  fit <- sens_fit(d)
  expect_error(nowcast_sensitivity(fit), "no nowcast row")
})
