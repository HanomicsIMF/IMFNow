# =============================================================================
# Robustness of the interval step:
#   * a failure of extract_all_results() inside macroNowcast() is a warning
#     with the condition message, sets `intervals_failed`, and outputNowcast()
#     reports it;
#   * the export to parallel jackknife workers is the per-model tuning
#     metadata only: a workflow whose recipe selectors captured a large
#     environment (as a recipe written inside macroNowcast() would) no longer
#     breaks future.globals.maxSize, and two workers give the sequential
#     result.
# =============================================================================

make_robust_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

.ir_cache <- new.env(parent = emptyenv())
robust_fixture <- function() {
  if (is.null(.ir_cache$fit)) {
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    set.seed(42)
    .ir_cache$fit <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = make_robust_data(40),
                   models_list = .default_models[c("Elast", "PLS")],
                   grid_levels = 5, cv_param = list(reps = 5), seed = 42,
                   compute_shap = FALSE)
    ))
  }
  .ir_cache$fit
}

# The list extract_all_results() receives from macroNowcast()
as_temp_fit <- function(fit) {
  list(metric = fit$metric, data_nowcast = fit$data_nowcast, all_results = fit$all_results,
       formula_nowcast = fit$formula_nowcast, best_model_name = fit$best_model_name,
       final_fit = fit$final_fit, seed = fit$seed, lags_y = fit$lags_y,
       table_all_ranked = fit$table_all_ranked, nonstat_depvar = fit$nonstat_depvar,
       data_nowcast_orig = fit$data_nowcast_orig)
}

# Give every stored workflow a recipe whose step selectors capture an
# environment holding ~64 MB, as the macroNowcast() frame would.
with_heavy_env <- function(fit, mb = 64) {
  heavy <- new.env(parent = globalenv())
  heavy$ballast <- numeric(mb * 2^20 / 8)
  ws <- fit$all_results
  for (i in seq_len(nrow(ws))) {
    wf  <- ws$info[[i]]$workflow[[1]]
    rec <- workflows::extract_preprocessor(wf)
    rec$steps <- lapply(rec$steps, function(st) {
      st$terms <- lapply(st$terms, rlang::quo_set_env, env = heavy)
      st
    })
    ws$info[[i]]$workflow[[1]] <- workflows::update_recipe(wf, rec)
  }
  fit$all_results <- ws
  fit
}

# =============================================================================
# 1. A failing interval step is a warning with the message and a flag
# =============================================================================

test_that("a failing interval step warns, sets intervals_failed and is reported by outputNowcast()", {
  skip_on_cran()
  fit <- robust_fixture()
  expect_false(fit$intervals_failed)
  expect_null(fit$intervals_error)

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)

  fit_bad <- NULL
  testthat::local_mocked_bindings(
    extract_all_results = function(...) stop("calibration exploded"),
    .package = "IMFNow"
  )
  set.seed(42)
  expect_warning(
    fit_bad <- suppressMessages(
      macroNowcast(gdp ~ ., data = make_robust_data(40), tuning = FALSE,
                   grid_results = fit$tuning_spec, cv_param = list(reps = 5),
                   seed = 42, shap_B = 5L)),
    "interval step \\(extract_all_results\\) failed: calibration exploded"
  )
  expect_true(fit_bad$intervals_failed)
  expect_identical(fit_bad$intervals_error, "calibration exploded")
  expect_null(fit_bad$nowcast_all_models)
  expect_null(fit_bad$nowcast_oos)
  expect_true(is.finite(tail(fit_bad$nowcast$.pred, 1)))
  expect_true(all(fit_bad$nowcast$.pred_lower <= fit_bad$nowcast$.pred_upper))

  # outputNowcast() names the stored failure; the recompute attempt fails
  # under the mock and is reported as such rather than as a bare error
  err <- tryCatch(
    suppressWarnings(outputNowcast(fit_bad, country_iso3 = "UGA", display_plots = FALSE,
                                   save_plots = FALSE, export_csv = FALSE,
                                   save_path = withr::local_tempdir())),
    error = function(e) e)
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "interval step had already failed")
  expect_warning(
    tryCatch(outputNowcast(fit_bad, country_iso3 = "UGA", display_plots = FALSE,
                           save_plots = FALSE, export_csv = FALSE,
                           save_path = withr::local_tempdir()),
             error = function(e) NULL),
    "interval step of this fit failed"
  )
})

# =============================================================================
# 2. Worker export: heavy selector environments no longer travel
# =============================================================================

test_that("the export to parallel jackknife workers excludes the workflows' captured environments", {
  skip_on_cran()
  skip_if_not_installed("future")
  skip_if(.Platform$OS.type == "windows")
  fit   <- robust_fixture()
  heavy <- with_heavy_env(fit, mb = 64)

  old_plan <- future::plan()
  old_opt  <- options(future.globals.maxSize = 32 * 2^20)   # 32 MB
  on.exit({ future::plan(old_plan); options(old_opt) }, add = TRUE)

  # The heavy environment really is attached to the stored workflows
  expect_gt(length(serialize(heavy$all_results$info[[1]]$workflow[[1]], NULL)), 60 * 2^20)

  future::plan(future::sequential)
  set.seed(42)
  ref <- suppressWarnings(extract_all_results(as_temp_fit(fit), conf_method = "jackknife"))

  future::plan(future::multisession, workers = 2)
  set.seed(42)
  par_heavy <- suppressWarnings(extract_all_results(as_temp_fit(heavy), conf_method = "jackknife"))
  expect_equal(par_heavy, ref, check.attributes = FALSE)
  expect_equal(attr(par_heavy, "oos_predictions"), attr(ref, "oos_predictions"))

  # The limit is still read: since 0.0.8.3 a budget the export exceeds does
  # not fail at dispatch (future's "exceeds the maximum allowed size"
  # error, which macroNowcast() turned into its warning) but runs the
  # windows sequentially with a warning giving both sizes, same result.
  options(future.globals.maxSize = 1000)
  set.seed(42)
  warns <- character(0)
  par_small <- withCallingHandlers(
    extract_all_results(as_temp_fit(fit), conf_method = "jackknife"),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("exceeds future.globals.maxSize", warns)))
  expect_equal(par_small, ref, check.attributes = FALSE)
  future::plan(future::sequential)
})
