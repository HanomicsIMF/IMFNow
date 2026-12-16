# =============================================================================
# Failed tuning, failed refits and the diagnostics element (0.0.8.1).
# =============================================================================

bad_engine_spec <- function() {
  # an engine that cannot run here: workflow_map() skips the workflow and
  # stores an empty result
  parsnip::linear_reg() %>% parsnip::set_engine("spark")
}

# -----------------------------------------------------------------------------
# 1. A model whose tuning fails is dropped with a warning; the call goes on
# -----------------------------------------------------------------------------

test_that("a failed tuning drops the model with a warning instead of stopping the call", {
  skip_on_cran()
  d <- IMFNow::data_example[["UGA"]]
  for (order in c("middle", "first")) {
    ml <- if (order == "middle") {
      c(.default_models["Elast"], list(Bad = bad_engine_spec()), .extended_models["AR"])
    } else {
      c(list(Bad = bad_engine_spec()), .extended_models[c("Elast", "AR")])
    }
    expect_warning(
      fit <- suppressMessages(suppressWarnings(
        macroNowcast(gdp ~ ., data = d, models_list = ml, grid_levels = 3,
                     cv_param = list(reps = 5), seed = 42, compute_shap = FALSE,
                     compute_intervals = FALSE),
        classes = "deprecatedWarning")),
      "Tuning failed for 1 model\\(s\\), dropped from the suite: normalized_Bad")
    expect_false("normalized_Bad" %in% fit$all_results$wflow_id)
    expect_setequal(fit$all_results$wflow_id, c("normalized_Elast", "normalized_AR"))
    dm <- fit$diagnostics$dropped_models
    expect_equal(dm$model, "normalized_Bad")
    expect_equal(dm$stage, "tuning")
    expect_match(dm$message, "no result")
    expect_true(fit$best_model_name %in% c("normalized_Elast", "normalized_AR"))
  }
})

test_that("a model whose every fit fails inside the resamples is dropped too", {
  skip_on_cran()
  # 35 PLS components on 40 rows: mixOmics refuses the component count on
  # every resample, so the tuning result has notes and no metric, and
  # collect_metrics() stops on it ("All models failed"); until 0.0.8.1 the
  # call stopped there.
  set.seed(7)
  n <- 40
  d <- data.frame(date = seq(as.Date("2010-01-01"), by = "quarter", length.out = n),
                  gdp = rnorm(n, 2, 1), as.data.frame(matrix(rnorm(n * 40), n, 40)))
  names(d)[-(1:2)] <- sprintf("x%02d", 1:40)
  d$gdp[n] <- NA
  bad_pls <- parsnip::pls(num_comp = 35, predictor_prop = tune::tune()) %>%
    parsnip::set_mode("regression") %>% parsnip::set_engine("mixOmics")
  expect_warning(
    fit <- suppressMessages(suppressWarnings(
      macroNowcast(gdp ~ ., data = d, models_list = c(.default_models["Elast"], list(BadPLS = bad_pls)),
                   grid_levels = 3, cv_param = list(reps = 5), seed = 42, compute_shap = FALSE,
                   compute_intervals = FALSE),
      classes = "deprecatedWarning")),
    "Tuning failed for 1 model\\(s\\), dropped from the suite: normalized_BadPLS")
  dm <- fit$diagnostics$dropped_models
  expect_equal(dm$model, "normalized_BadPLS")
  expect_equal(dm$stage, "tuning")
  expect_match(dm$message, "every fit failed in the resamples")
  expect_equal(fit$best_model_name, "normalized_Elast")
})

test_that(".tuning_result_failed() recognises the three shapes of a failed tuning", {
  expect_true(IMFNow:::.tuning_result_failed(list()))
  expect_true(IMFNow:::.tuning_result_failed(structure("boom", class = "try-error",
                                                       condition = simpleError("boom"))))
  expect_match(IMFNow:::.result_error_message(structure("boom", class = "try-error",
                                                         condition = simpleError("boom"))), "boom")
  expect_match(IMFNow:::.result_error_message(list()), "no result")
})

test_that("the call stops with a clear message when every model's tuning fails", {
  skip_on_cran()
  d <- IMFNow::data_example[["UGA"]]
  expect_error(
    suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = d, models_list = list(Bad = bad_engine_spec(), Worse = bad_engine_spec()),
                   grid_levels = 3, cv_param = list(reps = 5), seed = 42, compute_shap = FALSE))),
    "Tuning failed for every model")
})

# -----------------------------------------------------------------------------
# 2. One model's failing refit costs that model only, and is recorded
# -----------------------------------------------------------------------------

test_that(".jk_window_predictions() isolates a failing model and records the error", {
  df <- data.frame(date = seq(as.Date("2015-01-01"), by = "quarter", length.out = 30),
                   gdp = rnorm(30), x = rnorm(30))
  local_mocked_bindings(
    .topk_predictions_impl = function(ll, train_data, test_data, model_names, ...) {
      if (model_names[ll] == "B") stop("B cannot be refitted")
      list(raw = c(1.1, 0.9), weighted = 1, best = 1, config_preds = NULL)
    },
    .best_config_fit_impl = function(ll, train_data, test_data, model_names, ...) {
      if (model_names[ll] == "B") stop("B cannot be refitted either")
      1
    },
    .package = "IMFNow")
  w <- IMFNow:::.jk_window_predictions(20L, df, "gdp", c("A", "B"), NULL, NULL, seed = 1)
  expect_equal(w$tt, 20L)
  expect_equal(w$within, c(1, NA_real_))
  expect_equal(w$best, c(1, NA_real_))
  expect_equal(w$by_model[[1]], c(1.1, 0.9))
  expect_null(w$by_model[[2]])
  expect_s3_class(w$errors, "data.frame")
  expect_equal(w$errors$.model_desc, c("B", "B"))
  expect_equal(w$errors$stage, c("top-k refit", "best-configuration refit"))
  expect_equal(w$errors$message, c("B cannot be refitted", "B cannot be refitted either"))
})

test_that("a window with no failure records none", {
  df <- data.frame(date = seq(as.Date("2015-01-01"), by = "quarter", length.out = 30),
                   gdp = rnorm(30), x = rnorm(30))
  local_mocked_bindings(
    .topk_predictions_impl = function(ll, ...) list(raw = 2, weighted = 2, best = 2, config_preds = NULL),
    .package = "IMFNow")
  w <- IMFNow:::.jk_window_predictions(20L, df, "gdp", c("A", "B"), NULL, NULL, seed = 1)
  expect_null(w$errors)
  expect_equal(w$best, c(2, 2))
})

# -----------------------------------------------------------------------------
# 3. An empty record is reported, with the failures behind it
# -----------------------------------------------------------------------------

test_that("macroNowcast() warns when a model's record is empty and lists the failed refits", {
  skip_on_cran()
  d <- IMFNow::data_example[["UGA"]]
  local_mocked_bindings(
    .ar_predict_impl = function(train_data, test_data, target_variable) stop("ARIMAX refit failed on purpose"),
    .package = "IMFNow")
  warns <- character(0)
  fit <- withCallingHandlers(
    suppressMessages(
      macroNowcast(gdp ~ ., data = d, models_list = .extended_models[c("Elast", "AR")],
                   grid_levels = 3, cv_param = list(reps = 5), seed = 42, compute_shap = FALSE)),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("Refits failed in the calibration windows for normalized_AR", warns)))
  expect_true(any(grepl("out-of-sample record is empty for normalized_AR", warns)))
  expect_equal(fit$diagnostics$empty_records, "normalized_AR")
  ff <- fit$diagnostics$failed_fits
  expect_gt(nrow(ff), 0)
  expect_setequal(unique(ff$.model_desc), "normalized_AR")
  expect_setequal(unique(ff$stage), c("top-k refit", "best-configuration refit"))
  expect_true(all(ff$message == "ARIMAX refit failed on purpose"))
  expect_s3_class(ff$date, "Date")
  # the record keeps the AR rows, all NA; the Elastic Net's record is complete
  oos <- fit$nowcast_oos
  expect_true(all(is.na(oos$.pred_oos[oos$.model_desc == "normalized_AR"])))
  expect_false(anyNA(oos$.pred_oos[oos$.model_desc == "normalized_Elast"]))
  expect_identical(attr(fit$nowcast_all_models, "failed_fits"), ff)
})

test_that("diagnostics are empty when nothing failed", {
  skip_on_cran()
  d <- IMFNow::data_example[["UGA"]]
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .extended_models[c("Elast", "AR")],
                 grid_levels = 3, cv_param = list(reps = 5), seed = 42, compute_shap = FALSE)))
  expect_equal(nrow(fit$diagnostics$dropped_models), 0)
  expect_equal(nrow(fit$diagnostics$failed_fits), 0)
  expect_length(fit$diagnostics$empty_records, 0)
})
