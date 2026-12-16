# =============================================================================
# Tests for the compact tuning object: extract_tuning(), save_tuning(),
# load_tuning(), the `tuning_spec` element of macroNowcast() and the
# `tuning = FALSE` refresh from a spec.
# =============================================================================

make_spec_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

# One tuning run shared by the tests of this file (built on first use).
.spec_cache <- new.env(parent = emptyenv())
spec_fixture <- function() {
  if (is.null(.spec_cache$fit)) {
    set.seed(42)
    .spec_cache$fit <- suppressWarnings(suppressMessages(
      macroNowcast(
        formula     = gdp ~ .,
        data        = make_spec_data(40),
        models_list = .default_models[c("Elast", "PLS")],
        grid_levels = 5,
        cv_param    = list(reps = 5),
        seed        = 42,
        shap_B      = 10L
      )
    ))
  }
  .spec_cache$fit
}

# Fields that legitimately differ between two specs of the same tuning.
strip_volatile <- function(spec) {
  spec$created <- NULL
  spec
}

# =============================================================================
# 1. macroNowcast() returns a spec; extract_tuning() reproduces it
# =============================================================================

test_that("macroNowcast() returns a tuning spec that mirrors all_results", {
  skip_on_cran()
  fit  <- spec_fixture()
  spec <- fit$tuning_spec

  expect_s3_class(spec, "imfnow_tuning_spec")
  expect_identical(spec$format_version, 2L)
  expect_identical(spec$imfnow_version, as.character(packageVersion("IMFNow")))
  expect_identical(spec$target, "gdp")
  expect_identical(spec$predictors, c("cpi", "ip"))
  expect_identical(names(spec$models), fit$all_results$wflow_id)
  expect_identical(spec$metric_select, "rmse")
  expect_identical(spec$seed, 42)
  expect_identical(spec$grid_levels, 5L)
  expect_identical(spec$cv_param$reps, 5)
  expect_identical(spec$best_model, fit$best_model_name)
  expect_identical(spec$differencing, fit$differencing)
  expect_identical(spec$sample$n, nrow(stats::na.omit(fit$data_nowcast)))
  expect_identical(spec$sample$data_start, as.Date("2010-01-01"))
  expect_identical(spec$sample$n_obs, 39L)
  expect_true(all(c("tune", "workflows", "recipes") %in% names(spec$tidymodels_versions)))
  # the model engines are stamped too (0.0.9.5)
  expect_true(all(c("dfms", "forecast", "glmnet", "plsmod", "rangerts", "xgboost", "dbarts", "Cubist") %in% names(spec$tidymodels_versions)))
  expect_identical(unname(spec$tidymodels_versions["dfms"]), as.character(utils::packageVersion("dfms")))
  expect_identical(unname(spec$tidymodels_versions["forecast"]), as.character(utils::packageVersion("forecast")))

  for (id in names(spec$models)) {
    m <- spec$models[[id]]
    expect_s3_class(m$workflow, "workflow")
    expect_false(workflows::is_trained_workflow(m$workflow))
    expect_equal(
      m$best,
      fit$all_results %>%
        workflowsets::extract_workflow_set_result(id) %>%
        tune::select_best(metric = "rmse")
    )
    expect_equal(
      m$metrics,
      fit$all_results %>%
        workflowsets::extract_workflow_set_result(id) %>%
        tune::collect_metrics()
    )
    expect_true(length(m$top_k) >= 1 && length(m$top_k) <= 10)
    expect_identical(m$top_k[1], m$best$.config)
  }

  # The spec is small relative to the full tuning object, also once
  # serialised (no environment of the macroNowcast() call is dragged along)
  expect_lt(as.numeric(object.size(spec)), 0.25 * as.numeric(object.size(fit$all_results)))
  expect_lt(length(serialize(spec, NULL)), 5e6)
  expect_lt(length(serialize(fit$all_results$info[[1]]$workflow[[1]], NULL)), 1e6)

  # extract_tuning() on the fit gives the same spec (up to the time stamp)
  expect_identical(strip_volatile(extract_tuning(fit)), strip_volatile(spec))
  # ... and returns an existing spec unchanged
  expect_identical(extract_tuning(spec), spec)
})

# =============================================================================
# 2. Refresh from the spec == refresh from the full workflow set
# =============================================================================

test_that("tuning = FALSE from the spec reproduces the refresh from all_results", {
  skip_on_cran()
  fit  <- spec_fixture()
  df   <- make_spec_data(40)
  df$cpi[nrow(df)] <- NA   # a ragged edge, so the imputation path is exercised

  set.seed(42)
  fit_full <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = df, tuning = FALSE,
                 grid_results = fit$all_results, difference = fit$differencing,
                 cv_param = list(reps = 5), seed = 42, shap_B = 10L)
  ))
  set.seed(42)
  expect_message(
    fit_spec <- suppressWarnings(
      macroNowcast(gdp ~ ., data = df, tuning = FALSE,
                   grid_results = fit$tuning_spec,
                   cv_param = list(reps = 5), seed = 42, shap_B = 10L)
    ),
    "Replaying the differencing decisions"
  )

  expect_identical(fit_spec$differencing, fit_full$differencing)
  expect_identical(fit_spec$best_model_name, fit_full$best_model_name)
  expect_equal(fit_spec$best_model_tuning_params, fit_full$best_model_tuning_params)
  expect_equal(fit_spec$table_all_ranked$data, fit_full$table_all_ranked$data)
  expect_equal(fit_spec$nowcast, fit_full$nowcast)
  expect_equal(fit_spec$nowcast_unadj, fit_full$nowcast_unadj)
  expect_equal(fit_spec$nowcast_all_models, fit_full$nowcast_all_models,
               check.attributes = FALSE)
  expect_equal(fit_spec$nowcast_oos, fit_full$nowcast_oos)
  expect_equal(fit_spec$shap, fit_full$shap)
  expect_identical(fit_spec$all_results$wflow_id, fit_full$all_results$wflow_id)
  expect_equal(
    lapply(fit_spec$all_results$result, tune::collect_metrics),
    lapply(fit_full$all_results$result, tune::collect_metrics)
  )

  # The refresh carries the tuning forward unchanged
  expect_identical(fit_spec$tuning_spec, fit$tuning_spec)
  # ... and a refresh from the full object returns a spec of that tuning
  expect_identical(names(fit_full$tuning_spec$models), names(fit$tuning_spec$models))
  expect_equal(fit_full$tuning_spec$models$normalized_Elast$best,
               fit$tuning_spec$models$normalized_Elast$best)
  expect_identical(fit_full$tuning_spec$grid_levels, fit$tuning_spec$grid_levels)
})

# =============================================================================
# 3. save_tuning() / load_tuning() round trip
# =============================================================================

test_that("save_tuning() and load_tuning() round-trip the spec", {
  skip_on_cran()
  spec <- spec_fixture()$tuning_spec
  f <- withr::local_tempfile(fileext = ".rds")

  expect_invisible(save_tuning(spec, f))
  expect_true(file.exists(f))
  expect_equal(load_tuning(f), spec)   # equal, not identical: serialisation drops environments
  expect_output(print(load_tuning(f)), "IMFNow tuning spec")
})

# =============================================================================
# 4. Format checks: old, newer and foreign objects are refused with a reason
# =============================================================================

test_that("load_tuning() refuses objects it cannot read", {
  skip_on_cran()
  spec <- spec_fixture()$tuning_spec

  # a format no IMFNow version wrote (cannot be converted)
  old <- spec; old$format_version <- 0L
  f_old <- withr::local_tempfile(fileext = ".rds"); saveRDS(old, f_old)
  expect_error(load_tuning(f_old), "format version 0")

  # a format-1 spec (no input-data window) is upgraded on load
  v1 <- spec; v1$format_version <- 1L
  v1$sample <- v1$sample[c("start", "end", "n")]
  f_v1 <- withr::local_tempfile(fileext = ".rds"); saveRDS(v1, f_v1)
  up <- load_tuning(f_v1)
  expect_identical(up$format_version, 2L)
  expect_identical(names(up$sample), c("start", "end", "n", "data_start", "data_end", "n_obs"))
  expect_true(is.na(up$sample$data_start))
  expect_equal(up$models, spec$models)

  # a spec written by a newer package
  new <- spec; new$format_version <- 99L
  f_new <- withr::local_tempfile(fileext = ".rds"); saveRDS(new, f_new)
  expect_error(load_tuning(f_new), "format 99")
  expect_error(save_tuning(new, f_new), "format version 99")

  # no format version at all
  nov <- spec; nov$format_version <- NULL
  f_nov <- withr::local_tempfile(fileext = ".rds"); saveRDS(nov, f_nov)
  expect_error(load_tuning(f_nov), "format_version")

  # a required field removed
  bad <- spec; bad$models <- NULL
  f_bad <- withr::local_tempfile(fileext = ".rds"); saveRDS(bad, f_bad)
  expect_error(load_tuning(f_bad), "missing required field")

  # not a spec
  f_other <- withr::local_tempfile(fileext = ".rds"); saveRDS(list(a = 1), f_other)
  expect_error(load_tuning(f_other), "does not hold a tuning spec")
  expect_error(save_tuning(list(a = 1), f_other), "Not a tuning spec")

  # macroNowcast() rejects anything that is neither a spec nor a workflow set
  expect_error(
    macroNowcast(gdp ~ ., data = make_spec_data(), tuning = FALSE, grid_results = list(a = 1)),
    "tuning spec"
  )
})

# =============================================================================
# 5. extract_tuning() on a bare workflow set (fits saved by older versions)
# =============================================================================

test_that("extract_tuning() reads a bare all_results workflow set", {
  skip_on_cran()
  fit <- spec_fixture()

  expect_error(extract_tuning(fit$all_results), "metric_select")
  spec_ws <- extract_tuning(fit$all_results, metric_select = "rmse")

  expect_s3_class(spec_ws, "imfnow_tuning_spec")
  expect_identical(spec_ws$target, "gdp")
  expect_identical(sort(spec_ws$predictors), c("cpi", "ip"))
  expect_identical(names(spec_ws$models), fit$all_results$wflow_id)
  expect_identical(spec_ws$grid_levels, fit$tuning_spec$grid_levels)
  expect_null(spec_ws$differencing)
  expect_true(is.na(spec_ws$seed))
  for (id in names(spec_ws$models)) {
    expect_equal(spec_ws$models[[id]]$best, fit$tuning_spec$models[[id]]$best)
  }

  expect_error(extract_tuning(list(a = 1)), "macroNowcast\\(\\) return value")
})

# =============================================================================
# 6. A different selection metric re-selects from the stored metrics tables
# =============================================================================

test_that("a refresh on another metric selects from the spec's metrics tables", {
  skip_on_cran()
  fit <- spec_fixture()
  spec <- fit$tuning_spec

  for (id in names(spec$models)) {
    expect_equal(
      .best_from_metrics(spec$models[[id]]$metrics, "mae"),
      fit$all_results %>%
        workflowsets::extract_workflow_set_result(id) %>%
        tune::select_best(metric = "mae")
    )
    expect_equal(.best_from_metrics(spec$models[[id]]$metrics, "rmse"), spec$models[[id]]$best)
  }

  set.seed(42)
  expect_message(
    fit_mae <- suppressWarnings(
      macroNowcast(gdp ~ ., data = make_spec_data(40), tuning = FALSE,
                   grid_results = spec, metric_select = "mae",
                   cv_param = list(reps = 5), seed = 42,
                   compute_intervals = FALSE, compute_shap = FALSE)
    ),
    "Selecting configurations on `mae`"
  )
  expect_true(is.finite(tail(fit_mae$nowcast$.pred, 1)))
})

# =============================================================================
# 7. A refresh may use a subset of the tuned models
# =============================================================================

test_that("a refresh with a subset of the tuned models uses those models only", {
  skip_on_cran()
  fit  <- spec_fixture()             # tuned with Elast and PLS
  spec <- fit$tuning_spec
  d    <- make_spec_data(40)

  ck <- check_tuning(spec, d, models_list = .default_models["PLS"])
  expect_identical(ck$status[ck$check == "models"], "ok")
  expect_match(ck$detail[ck$check == "models"], "1 of the 2 tuned models requested; not used: Elast")

  set.seed(42)
  expect_message(
    fit_sub <- suppressWarnings(
      macroNowcast(gdp ~ ., data = d, tuning = FALSE, grid_results = spec,
                   models_list = .default_models["PLS"],
                   cv_param = list(reps = 5), seed = 42,
                   compute_intervals = FALSE, compute_shap = FALSE)
    ),
    "Refreshing 1 of the 2 tuned models"
  )
  expect_identical(fit_sub$all_results$wflow_id, "normalized_PLS")
  expect_identical(fit_sub$best_model_name, "normalized_PLS")
  expect_true(is.finite(tail(fit_sub$nowcast$.pred, 1)))
  # the tuning record carried forward is the full one
  expect_identical(names(fit_sub$tuning_spec$models), names(spec$models))

  # a model that was never tuned is still refused
  expect_error(
    macroNowcast(gdp ~ ., data = d, tuning = FALSE, grid_results = spec,
                 models_list = .default_models[c("PLS", "RF")]),
    class = "imfnow_tuning_incompatible"
  )
})
