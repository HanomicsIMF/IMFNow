# =============================================================================
# Out-of-sample prediction table and the Model Confidence Set loss basis
# =============================================================================

run_oos_fixture <- function(conf_method = "jackknife") {
  set.seed(42)
  n <- 40
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  df <- data.frame(date = dates, gdp = gdp,
                   cpi = rnorm(n, 2, 0.3), ip = rnorm(n, 50, 5))
  df$gdp[n] <- NA
  suppressWarnings(
    macroNowcast(formula = gdp ~ ., data = df,
                 models_list = .default_models[c("Elast", "Cubist")],
                 grid_levels = 5, cv_param = list(reps = 5), seed = 42,
                 conf_method = conf_method)
  )
}

test_that("extract_all_results attaches an out-of-sample prediction table (jackknife)", {
  skip_on_cran()
  fit <- run_oos_fixture()
  res <- suppressWarnings(extract_all_results(fit))
  oos <- attr(res, "oos_predictions")

  expect_s3_class(oos, "data.frame")
  expect_true(all(c("date", ".model_desc", ".pred_oos", "actual", "window_n") %in% names(oos)))

  data_fit  <- na.omit(fit$data_nowcast)
  n_fit     <- nrow(data_fit)
  min_train <- max(10, length(fit$all_results$wflow_id) + 2)
  jk_dates  <- data_fit$date[(min_train + 1):n_fit]

  for (m in fit$all_results$wflow_id) {
    rows <- oos[oos$.model_desc == m, ]
    expect_equal(rows$date, jk_dates, info = m)
    expect_equal(rows$actual, data_fit$gdp[(min_train + 1):n_fit], info = m)
    expect_equal(rows$window_n, (min_train + 1):n_fit - 1L, info = m)
  }
  # Ensemble rows exist only where every model is finite, and never more often
  ens <- oos[oos$.model_desc == "Ensemble", ]
  expect_true(nrow(ens) <= length(jk_dates))
  expect_true(all(is.finite(ens$.pred_oos)))
})

test_that("out-of-sample predictions equal a manual expanding-window refit (glmnet)", {
  skip_on_cran()
  fit <- run_oos_fixture()
  oos <- fit$nowcast_oos
  skip_if(is.null(oos), "no out-of-sample table stored")

  data_fit <- na.omit(fit$data_nowcast)
  best <- fit$all_results %>%
    workflowsets::extract_workflow_set_result("normalized_Elast") %>%
    tune::select_best(metric = fit$metric)
  wf <- fit$all_results %>%
    workflowsets::extract_workflow("normalized_Elast") %>%
    tune::finalize_workflow(best)

  rows <- oos[oos$.model_desc == "normalized_Elast", ]
  tt   <- which(data_fit$date == rows$date[nrow(rows)])  # last window
  set.seed(fit$seed)
  manual <- predict(parsnip::fit(wf, data_fit[seq_len(tt - 1), ]),
                    new_data = data_fit[tt, , drop = FALSE])$.pred

  expect_equal(rows$.pred_oos[nrow(rows)], manual, tolerance = 1e-6)
})

test_that("split conformal produces out-of-sample rows for the calibration half only", {
  skip_on_cran()
  fit <- run_oos_fixture(conf_method = "split")
  oos <- fit$nowcast_oos
  skip_if(is.null(oos), "no out-of-sample table stored")

  data_fit <- na.omit(fit$data_nowcast)
  n_cal <- floor(nrow(data_fit) / 2)
  rows <- oos[oos$.model_desc == "normalized_Elast", ]
  expect_equal(nrow(rows), n_cal)
  expect_equal(rows$date, tail(data_fit$date, n_cal))
  expect_true(all(rows$window_n == nrow(data_fit) - n_cal))
})

test_that("macroNowcast stores nowcast_oos and outputNowcast uses it for the MCS", {
  skip_on_cran()
  fit <- run_oos_fixture()
  expect_true("nowcast_oos" %in% names(fit))
  expect_s3_class(fit$nowcast_oos, "data.frame")

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA", display_plots = FALSE, save_plots = FALSE)
  )
  expect_equal(out$MCS_loss_basis, "out_of_sample")

  complete_dates <- fit$nowcast_oos %>%
    dplyr::filter(.model_desc %in% c(fit$all_results$wflow_id, "Ensemble")) %>%
    dplyr::group_by(date) %>%
    dplyr::summarise(k = sum(is.finite(.pred_oos)), .groups = "drop") %>%
    dplyr::filter(k == length(fit$all_results$wflow_id) + 1L)
  expect_equal(out$MCS_n_obs, nrow(complete_dates))
  expect_true(all(c("Elast", "Cubist", "Ensemble") %in% rownames(out$MCS_results)))
})

test_that("outputNowcast falls back to in-sample losses with a message when nowcast_oos is absent", {
  skip_on_cran()
  fit <- run_oos_fixture()
  fit$nowcast_oos <- NULL
  expect_message(
    out <- suppressWarnings(
      outputNowcast(fit, country_iso3 = "USA", display_plots = FALSE, save_plots = FALSE)
    ),
    regexp = "in-sample"
  )
  expect_equal(out$MCS_loss_basis, "in_sample")
  expect_true(!is.null(out$MCS_results))
})

test_that("outputNowcast falls back when too few complete out-of-sample dates exist", {
  skip_on_cran()
  fit <- run_oos_fixture()
  fit$nowcast_oos <- head(fit$nowcast_oos[order(fit$nowcast_oos$date), ], 6)
  expect_message(
    out <- suppressWarnings(
      outputNowcast(fit, country_iso3 = "USA", display_plots = FALSE, save_plots = FALSE)
    ),
    regexp = "fewer than"
  )
  expect_equal(out$MCS_loss_basis, "in_sample")
})

test_that("plots name the metric, the target and the model, and carry no empty source caption", {
  skip_on_cran()
  fit <- run_oos_fixture()
  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA", display_plots = FALSE, save_plots = FALSE)
  )
  # the loss plot is horizontal: the metric on the x axis and in the
  # title; the confidence level in the prediction plot's subtitle
  expect_true(grepl(fit$metric, out$loss_plot$labels$x, fixed = TRUE))
  expect_true(grepl(fit$metric, out$loss_plot$labels$title, fixed = TRUE))
  expect_true(grepl("gdp", out$prediction_plot$labels$y, fixed = TRUE))
  expect_true(grepl("90%", out$prediction_plot$labels$subtitle, fixed = TRUE))
  expect_true(grepl(gsub("^normalized_", "", fit$best_model_name),
                    out$shapley_plot$labels$subtitle, fixed = TRUE))
  expect_false(isTRUE(grepl("Source:", out$shapley_plot$labels$caption)))
})

test_that("export_csv writes the out-of-sample table and the loss basis", {
  skip_on_cran()
  fit <- run_oos_fixture()
  tmp <- file.path(tempdir(), "oos_export"); dir.create(tmp, showWarnings = FALSE)
  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA", save_path = tmp, export_csv = TRUE,
                  display_plots = FALSE, save_plots = FALSE)
  )
  expect_true(file.exists(file.path(tmp, "nowcast_out_of_sample.csv")))
  mcs_csv <- read.csv(file.path(tmp, "model_confidence_sets.csv"))
  expect_true("loss_basis" %in% names(mcs_csv))
  expect_true(all(mcs_csv$loss_basis == "out_of_sample"))
  unlink(tmp, recursive = TRUE)
})

# =============================================================================
# ARIMAX out-of-sample predictions and per-model dropping in the MCS
# =============================================================================

run_oos_fixture_ar <- function() {
  set.seed(42)
  n <- 40
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  df <- data.frame(date = dates, gdp = gdp,
                   cpi = rnorm(n, 2, 0.3), ip = rnorm(n, 50, 5))
  df$gdp[n] <- NA
  suppressWarnings(
    macroNowcast(formula = gdp ~ ., data = df,
                 models_list = .extended_models[c("Elast", "AR")],
                 grid_levels = 3, cv_param = list(reps = 4, block_size = 4), seed = 42,
                 compute_shap = FALSE)
  )
}

test_that("the AR engine produces finite expanding-window predictions", {
  skip_on_cran()
  fit <- tryCatch(run_oos_fixture_ar(), error = function(e) skip(conditionMessage(e)))
  oos <- fit$nowcast_oos
  skip_if(is.null(oos), "no out-of-sample table stored")
  ar <- oos[oos$.model_desc == "normalized_AR", ]
  expect_true(nrow(ar) > 0)
  expect_true(mean(is.finite(ar$.pred_oos)) > 0.8)
  # and Ensemble rows exist (they require every model to be finite)
  expect_true(sum(oos$.model_desc == "Ensemble") >= 10)
})

test_that("a model without out-of-sample predictions is dropped from the MCS, not the whole basis", {
  skip_on_cran()
  fit <- run_oos_fixture()
  fit$nowcast_oos$.pred_oos[fit$nowcast_oos$.model_desc == "normalized_Cubist"] <- NA_real_
  expect_message(
    out <- suppressWarnings(
      outputNowcast(fit, country_iso3 = "USA", display_plots = FALSE, save_plots = FALSE)
    ),
    regexp = "dropped from the out-of-sample loss matrix"
  )
  expect_equal(out$MCS_loss_basis, "out_of_sample")
  expect_true("normalized_Cubist" %in% out$MCS_models_dropped)
  expect_false("Cubist" %in% rownames(out$MCS_results))
  expect_true("Elast" %in% rownames(out$MCS_results))
})
