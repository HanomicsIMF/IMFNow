# =============================================================================
# Tests for check_tuning() and the compatibility check that
# macroNowcast(tuning = FALSE) runs before a refresh, on the bundled Uganda
# panel (data_example$UGA: date, ten predictors, gdp with a trailing NA).
# =============================================================================

uga_panel <- function() as.data.frame(IMFNow::data_example$UGA)

# One small tuning run on the Uganda panel shared by the tests of this file.
.ct_cache <- new.env(parent = emptyenv())
uga_spec_fixture <- function() {
  if (is.null(.ct_cache$fit)) {
    set.seed(1)
    .ct_cache$fit <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = uga_panel(),
                   models_list = .default_models["Elast"],
                   grid_levels = 3, cv_param = list(reps = 3), seed = 1,
                   compute_intervals = FALSE, compute_shap = FALSE)
    ))
  }
  .ct_cache$fit
}

status_of <- function(checks, name) checks$status[checks$check == name]

# =============================================================================
# 1. The data the spec was tuned on passes every check
# =============================================================================

test_that("check_tuning() passes on the tuning data", {
  skip_on_cran()
  fit  <- uga_spec_fixture()
  spec <- fit$tuning_spec
  expect_identical(spec$target, "gdp")
  expect_identical(spec$predictors, setdiff(names(uga_panel()), c("date", "gdp")))

  ck <- check_tuning(spec, uga_panel(), models_list = .default_models["Elast"])
  expect_s3_class(ck, "data.frame")
  expect_identical(names(ck), c("check", "status", "detail"))
  expect_true(isTRUE(attr(ck, "compatible")))
  expect_false(any(ck$status == "fail"))
  for (nm in c("format_version", "target", "predictors", "predictor_order", "models",
               "sample_start", "sample_length", "age")) {
    expect_identical(status_of(ck, nm), "ok", info = nm)
  }
  expect_identical(status_of(check_tuning(spec, uga_panel()), "models"), "skipped")
})

# =============================================================================
# 2. Hard failures: target, predictor set, model list
# =============================================================================

test_that("check_tuning() fails on a different target, predictor set or model list", {
  skip_on_cran()
  spec <- uga_spec_fixture()$tuning_spec
  d <- uga_panel()

  # target renamed
  d_t <- d; names(d_t)[names(d_t) == "gdp"] <- "growth"
  ck <- check_tuning(spec, d_t)
  expect_identical(status_of(ck, "target"), "fail")
  expect_false(attr(ck, "compatible"))
  # a different target asked for
  expect_identical(status_of(check_tuning(spec, d, target = "reer"), "target"), "fail")

  # a predictor missing
  d_m <- d; d_m$wui <- NULL
  ck <- check_tuning(spec, d_m)
  expect_identical(status_of(ck, "predictors"), "fail")
  expect_match(ck$detail[ck$check == "predictors"], "missing from the data: wui")
  expect_false("predictor_order" %in% ck$check)

  # a predictor added
  d_e <- d; d_e$new_series <- seq_len(nrow(d))
  ck <- check_tuning(spec, d_e)
  expect_identical(status_of(ck, "predictors"), "fail")
  expect_match(ck$detail[ck$check == "predictors"], "not in the tuning: new_series")

  # both at once
  d_b <- d_e; d_b$wui <- NULL
  expect_match(check_tuning(spec, d_b)$detail[2 + 1], "missing from the data: wui; not in the tuning: new_series")

  # model list: a model not tuned, or a tuned model not requested
  ck <- check_tuning(spec, d, models_list = .default_models[c("Elast", "PLS")])
  expect_identical(status_of(ck, "models"), "fail")
  expect_match(ck$detail[ck$check == "models"], "requested but not in the tuning: PLS")
  ck <- check_tuning(spec, d, models_list = .default_models["PLS"])
  expect_identical(status_of(ck, "models"), "fail")
  expect_match(ck$detail[ck$check == "models"], "requested but not in the tuning: PLS")
})

# =============================================================================
# 3. Soft checks: column order, sample window, age, package versions
# =============================================================================

test_that("check_tuning() warns on order, sample window, age and versions", {
  skip_on_cran()
  spec <- uga_spec_fixture()$tuning_spec
  d <- uga_panel()

  # columns reordered
  d_o <- d[, c("date", "gdp", rev(setdiff(names(d), c("date", "gdp"))))]
  ck <- check_tuning(spec, d_o)
  expect_identical(status_of(ck, "predictors"), "ok")
  expect_identical(status_of(ck, "predictor_order"), "warn")
  expect_true(attr(ck, "compatible"))

  # shorter sample starting later
  d_s <- d[-(1:8), ]
  ck <- check_tuning(spec, d_s)
  expect_identical(status_of(ck, "sample_start"), "warn")
  expect_identical(status_of(ck, "sample_length"), "warn")
  expect_true(attr(ck, "compatible"))

  # ten more observed quarters: the tuning is stale
  extra <- d[rep(nrow(d) - 1, 10), ]
  extra$date <- seq(max(d$date), by = "quarter", length.out = 11)[-1]
  d_a <- rbind(d[-nrow(d), ], extra)
  ck <- check_tuning(spec, d_a)
  expect_identical(status_of(ck, "age"), "warn")
  expect_identical(status_of(check_tuning(spec, d_a, max_age_quarters = 12), "age"), "ok")

  # another tidymodels version produced the spec
  spec_v <- spec; spec_v$tidymodels_versions["tune"] <- "0.0.1"
  ck <- check_tuning(spec_v, d)
  expect_identical(status_of(ck, "package_versions"), "warn")
  expect_match(ck$detail[ck$check == "package_versions"], "tune 0.0.1 ->")
  expect_identical(status_of(check_tuning(spec, d), "package_versions"), "ok")
  expect_identical(check_tuning(spec, d)$detail[check_tuning(spec, d)$check == "package_versions"],
                   "same tidymodels and engine package versions")
  # another engine version produced the spec (dfms 0.3.0 against 1.0.0)
  spec_e <- spec; spec_e$tidymodels_versions["dfms"] <- "0.3.0"
  ck <- check_tuning(spec_e, d)
  if (as.character(utils::packageVersion("dfms")) == "0.3.0") {
    expect_identical(status_of(ck, "package_versions"), "ok")
  } else {
    expect_identical(status_of(ck, "package_versions"), "warn")
    expect_match(ck$detail[ck$check == "package_versions"], "dfms 0.3.0 ->")
  }
  # a spec of an earlier version carries the tidymodels packages only: compared on those
  spec_o <- spec; spec_o$tidymodels_versions <- spec_o$tidymodels_versions[c("tune", "workflows", "recipes")]
  expect_identical(status_of(check_tuning(spec_o, d), "package_versions"), "ok")

  # a spec from a bare workflow set has no sample window: those checks are skipped
  spec_ws <- extract_tuning(uga_spec_fixture()$all_results, metric_select = "rmse")
  ck <- check_tuning(spec_ws, d)
  expect_identical(status_of(ck, "predictors"), "ok")
  expect_true(all(ck$status[ck$check %in% c("sample_start", "sample_length", "age")] %in% c("ok", "skipped")))
})

# =============================================================================
# 4. macroNowcast(tuning = FALSE) stops on a hard failure, warns on a soft one
# =============================================================================

test_that("macroNowcast(tuning = FALSE) enforces the compatibility check", {
  skip_on_cran()
  fit  <- uga_spec_fixture()
  spec <- fit$tuning_spec
  d <- uga_panel()

  # a predictor dropped by the new vintage: classed condition with the table
  d_m <- d; d_m$wui <- NULL
  err <- tryCatch(
    suppressWarnings(macroNowcast(gdp ~ ., data = d_m, tuning = FALSE, grid_results = spec,
                                  cv_param = list(reps = 3), seed = 1,
                                  compute_intervals = FALSE, compute_shap = FALSE)),
    error = function(e) e)
  expect_s3_class(err, "imfnow_tuning_incompatible")
  expect_match(conditionMessage(err), "missing from the data: wui")
  expect_s3_class(err$checks, "data.frame")
  expect_identical(names(err$reasons), "predictors")

  # the full workflow set is checked the same way
  err2 <- tryCatch(
    suppressWarnings(macroNowcast(gdp ~ ., data = d_m, tuning = FALSE,
                                  grid_results = fit$all_results, difference = fit$differencing,
                                  cv_param = list(reps = 3), seed = 1,
                                  compute_intervals = FALSE, compute_shap = FALSE)),
    error = function(e) e)
  expect_s3_class(err2, "imfnow_tuning_incompatible")

  # a model list that differs from the tuning
  err3 <- tryCatch(
    suppressWarnings(macroNowcast(gdp ~ ., data = d, tuning = FALSE, grid_results = spec,
                                  models_list = .default_models[c("Elast", "PLS")],
                                  cv_param = list(reps = 3), seed = 1,
                                  compute_intervals = FALSE, compute_shap = FALSE)),
    error = function(e) e)
  expect_s3_class(err3, "imfnow_tuning_incompatible")
  expect_identical(names(err3$reasons), "models")

  # reordered columns: a warning, and the refresh runs
  d_o <- d[, c("date", "gdp", rev(setdiff(names(d), c("date", "gdp"))))]
  expect_warning(
    fit_o <- suppressMessages(
      macroNowcast(gdp ~ ., data = d_o, tuning = FALSE, grid_results = spec,
                   cv_param = list(reps = 3), seed = 1,
                   compute_intervals = FALSE, compute_shap = FALSE)),
    "Tuning spec check: predictor_order"
  )
  expect_true(is.finite(tail(fit_o$nowcast$.pred, 1)))
})
