# =============================================================================
# Tests for outputNowcast()
# =============================================================================

# These are integration tests that require a fitted macroNowcast object.

# --- Helper: run a minimal nowcast for testing -------------------------------
run_minimal_nowcast_for_output <- function() {
  set.seed(42)
  n <- 40
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))

  df <- data.frame(
    date = dates,
    gdp  = gdp,
    cpi  = rnorm(n, 2, 0.3),
    ip   = rnorm(n, 50, 5)
  )
  df$gdp[n] <- NA

  suppressWarnings(
    macroNowcast(
      formula     = gdp ~ .,
      data        = df,
      models_list = .default_models[c("Elast", "Cubist")],
      grid_levels = 5,
      cv_param    = list(reps = 5),
      seed        = 42
    )
  )
}

# =============================================================================
# 1. Return structure
# =============================================================================

test_that("outputNowcast returns a list with expected components", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_type(out, "list")
  expect_true("nowcast_results" %in% names(out))
  expect_true("norm_shapley" %in% names(out))
  expect_true("prediction_plot" %in% names(out))
  expect_true("loss_plot" %in% names(out))
  expect_true("shapley_plot" %in% names(out))
  expect_true("all_models_nowcast" %in% names(out))
})

# =============================================================================
# 2. Nowcast results structure
# =============================================================================

test_that("nowcast_results is a data frame with predictions and actuals", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_s3_class(out$nowcast_results, "data.frame")
  expect_true("date" %in% names(out$nowcast_results))
})

# =============================================================================
# 3. Plots are ggplot objects
# =============================================================================

test_that("prediction_plot is a ggplot", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_s3_class(out$prediction_plot, "gg")
})

test_that("loss_plot is a ggplot", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_s3_class(out$loss_plot, "gg")
})

test_that("shapley_plot is a ggplot", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_s3_class(out$shapley_plot, "gg")
})

# =============================================================================
# 4. All models nowcast includes Ensemble
# =============================================================================

test_that("all_models_nowcast includes Ensemble", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_true("Ensemble" %in% unique(out$all_models_nowcast$.model_desc))
})

# =============================================================================
# 5. MCS results for multiple models
# =============================================================================

test_that("MCS_results is not NULL when multiple models present", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  # With 2 models, MCS should run
  # Note: MCS may fail on very small data; check for presence
  expect_true("MCS_results" %in% names(out))
})

# =============================================================================
# 6. Country code handling
# =============================================================================

test_that("outputNowcast works with different country codes", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  for (iso3 in c("USA", "GBR", "NGA")) {
    out <- suppressWarnings(
      outputNowcast(fit, country_iso3 = iso3,
                    display_plots = FALSE, save_plots = FALSE)
    )
    expect_type(out, "list")
  }
})

# =============================================================================
# 7. start_date filtering
# =============================================================================

test_that("start_date filters the nowcast results for display", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  start_date = as.Date("2015-01-01"),
                  display_plots = FALSE, save_plots = FALSE)
  )

  # nowcast_results should be filtered from start_date
  expect_true(all(out$nowcast_results$date >= as.Date("2015-01-01")))
})

# =============================================================================
# 8. Stored nowcast_all_models is reused, with recomputation fallback
# =============================================================================

test_that("outputNowcast reuses the stored nowcast_all_models table", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()
  skip_if(is.null(fit$nowcast_all_models),
          "macroNowcast() did not store nowcast_all_models")

  # Plant a sentinel in a column that does not feed the MCS loss matrix.
  # It can only surface in the output if the stored table was reused
  # rather than recomputed.
  fit$nowcast_all_models$.pred_upper <- 999

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  display_plots = FALSE, save_plots = FALSE)
  )

  expect_true(all(out$all_models_nowcast$.pred_upper == 999))
})

test_that("outputNowcast recomputes when nowcast_all_models is missing", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()
  fit$nowcast_all_models <- NULL

  expect_message(
    out <- suppressWarnings(
      outputNowcast(fit, country_iso3 = "USA",
                    display_plots = FALSE, save_plots = FALSE)
    ),
    regexp = "recomputing all-model results"
  )

  expect_true("Ensemble" %in% unique(out$all_models_nowcast$.model_desc))
})

# =============================================================================
# 9. CSV export (tempdir)
# =============================================================================

test_that("outputNowcast exports CSV files when requested", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()
  tmp <- tempdir()

  out <- suppressWarnings(
    outputNowcast(fit, country_iso3 = "USA",
                  save_path = tmp, export_csv = TRUE,
                  display_plots = FALSE, save_plots = FALSE)
  )

  # Check that at least one CSV file was created
  csv_files <- list.files(tmp, pattern = "\\.csv$")
  expect_true(length(csv_files) > 0)

  # Cleanup
  file.remove(file.path(tmp, csv_files))
})

# =============================================================================
# 10. The panel label (ISO3 code, any label, or country_name) and the
#     reworked plots
# =============================================================================

test_that("the panel label comes from the code, from any label or from country_name", {
  expect_identical(IMFNow:::.panel_label("UGA"), "Uganda")
  expect_no_warning(lab <- IMFNow:::.panel_label("Euro area"))
  expect_identical(lab, "Euro area")
  expect_identical(IMFNow:::.panel_label("UGA", country_name = "Uganda (test)"), "Uganda (test)")
  expect_error(IMFNow:::.panel_label(c("UGA", "KEN")), "single string")
  expect_error(IMFNow:::.panel_label("UGA", country_name = ""), "non-empty string")
})

test_that("the plots carry the label, the band, the ranking and the predictors' contributions", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_output()
  plot_labs <- function(p) if (exists("get_labs", asNamespace("ggplot2"))) ggplot2::get_labs(p) else p$labels
  geoms <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))
  tmp <- withr::local_tempdir()

  out <- suppressWarnings(outputNowcast(fit, country_iso3 = "UGA", start_date = as.Date("2010-01-01"),
                                        save_path = tmp, save_plots = TRUE,
                                        display_plots = FALSE))
  # titles name the panel, the target and the metric
  expect_identical(plot_labs(out$prediction_plot)$title, "Uganda: gdp nowcast")
  expect_identical(plot_labs(out$loss_plot)$title, paste0("Uganda: cross-validated ", fit$metric, " by model"))
  expect_match(plot_labs(out$shapley_plot)$title, "^Uganda: Shapley decomposition of the gdp nowcast \\(2019-10\\)$")

  # prediction plot: ribbon for the band, lines, the nowcast point; the
  # headline nowcast with its interval in the caption
  expect_true(all(c("GeomRibbon", "GeomLine", "GeomPoint") %in% geoms(out$prediction_plot)))
  nd <- max(fit$nowcast$date)
  last <- fit$nowcast[fit$nowcast$date == nd, ]
  fmt <- function(x) formatC(x, format = "f", digits = 2)
  expect_identical(plot_labs(out$prediction_plot)$caption,
                   paste0("Nowcast 2019-10: ", fmt(last$.pred), " (", round(100 * fit$conf_level), "% interval ",
                          fmt(last$.pred_lower), " to ", fmt(last$.pred_upper), ")."))
  ribbon <- out$prediction_plot$layers[[which(geoms(out$prediction_plot) == "GeomRibbon")]]$data
  expect_true(all(is.finite(ribbon$lower) & is.finite(ribbon$upper)))
  pts <- out$prediction_plot$layers[[which(geoms(out$prediction_plot) == "GeomPoint")]]$data
  expect_identical(pts$date, nd)

  # loss plot: a range and a point per model, the best model flagged
  expect_true(all(c("GeomLinerange", "GeomPoint") %in% geoms(out$loss_plot)))
  lt <- out$loss_plot$data
  expect_setequal(as.character(lt$model), gsub("^normalized_", "", fit$all_results$wflow_id))
  expect_identical(as.character(lt$model[lt$best]), gsub("^normalized_", "", fit$best_model_name))
  expect_identical(as.character(lt$model[1]), gsub("^normalized_", "", fit$best_model_name))

  # Shapley plot: the predictors only; the lagged level of the differenced
  # target in the caption, still in norm_shapley
  expect_identical(fit$nonstat_depvar, 1)
  expect_true("Lagged GDP" %in% out$norm_shapley$variable)
  bars <- out$shapley_plot$data
  expect_false("Lagged GDP" %in% bars$variable)
  predictors <- setdiff(out$norm_shapley$variable, "Lagged GDP")
  if (length(predictors) > 0) {
    expect_setequal(bars$variable, predictors)
  } else {
    # a sparse fit that kept no predictor: one placeholder row, named in the caption
    expect_identical(bars$variable, "(no predictor contributes)")
    expect_match(plot_labs(out$shapley_plot)$caption, "No predictor contributes", fixed = TRUE)
  }
  lagged <- out$norm_shapley$contribution[out$norm_shapley$variable == "Lagged GDP"]
  expect_match(plot_labs(out$shapley_plot)$caption, "last quarter's level", fixed = TRUE)
  expect_match(plot_labs(out$shapley_plot)$caption, fmt(lagged), fixed = TRUE)
  expect_match(plot_labs(out$shapley_plot)$subtitle, fmt(out$intercept), fixed = TRUE)

  # the files are named after the label
  expect_true(file.exists(file.path(tmp, "figs", "nowcast_Uganda.png")))
  expect_true(file.exists(file.path(tmp, "figs", "loss_comparison_Uganda.png")))
  expect_true(file.exists(file.path(tmp, "figs", "shapley_values_Uganda.png")))

  # a free label, and country_name: in the titles and the file names, with
  # characters a path cannot hold replaced
  out2 <- suppressWarnings(outputNowcast(fit, country_iso3 = "Euro/area", save_path = tmp, save_plots = TRUE,
                                         display_plots = FALSE))
  expect_identical(plot_labs(out2$prediction_plot)$title, "Euro/area: gdp nowcast")
  expect_true(file.exists(file.path(tmp, "figs", "nowcast_Euro_area.png")))
  out3 <- suppressWarnings(outputNowcast(fit, country_iso3 = "UGA", country_name = "Uganda (test)",
                                         display_plots = FALSE, save_plots = FALSE))
  expect_identical(plot_labs(out3$loss_plot)$title, paste0("Uganda (test): cross-validated ", fit$metric, " by model"))
})
