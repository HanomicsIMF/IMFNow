# =============================================================================
# Tests for zzz.R — package loading, globals, model registration
# =============================================================================

# =============================================================================
# 1. Startup message
# =============================================================================

test_that("IMFNowStartupMessage returns a character vector", {
  msg <- IMFNowStartupMessage()
  expect_type(msg, "character")
  expect_true(nchar(msg[1]) > 0)
})

test_that("startup message contains package version", {
  msg <- IMFNowStartupMessage()
  version_str <- as.character(packageVersion("IMFNow"))
  expect_true(grepl(version_str, msg[1]))
})

# =============================================================================
# 2. Global variables created by .onLoad
# =============================================================================

test_that(".corp_cols is defined and non-empty", {
  expect_true(exists(".corp_cols"))
  expect_type(.corp_cols, "character")
  expect_true(length(.corp_cols) > 30)
})

test_that(".corp_cols entries are valid hex color codes", {
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", .corp_cols)))
})

test_that(".corp_cols has named entries", {
  expect_true(all(nchar(names(.corp_cols)) > 0))
})

test_that("key colors exist in .corp_cols", {
  expected <- c("primary_blue", "bright_blue", "red", "green",
                "maingray", "subgray")
  for (col_name in expected) {
    expect_true(col_name %in% names(.corp_cols),
                info = paste("Missing color:", col_name))
  }
})

test_that(".corp_palettes is defined with expected palette names", {
  expect_true(exists(".corp_palettes"))
  expect_type(.corp_palettes, "list")

  expected_pals <- c("primary", "accents", "plot", "reo",
                     "ssa_peach", "ssa_grey", "full")
  for (pal in expected_pals) {
    expect_true(pal %in% names(.corp_palettes),
                info = paste("Missing palette:", pal))
  }
})

test_that("each palette contains only colors from .corp_cols", {
  for (pal_name in names(.corp_palettes)) {
    pal <- .corp_palettes[[pal_name]]
    expect_true(all(pal %in% .corp_cols),
                info = paste("Palette", pal_name, "has colors not in .corp_cols"))
  }
})

# =============================================================================
# 3. Model registration
# =============================================================================

test_that("rand_forest_ts model is registered after package load", {
  expect_no_error(parsnip::show_model_info("rand_forest_ts"))
})

test_that("dfm_reg model is registered after package load", {
  expect_no_error(parsnip::show_model_info("dfm_reg"))
})

# =============================================================================
# 4. .default_models global
# =============================================================================

test_that(".default_models is defined after package load", {
  expect_true(exists(".default_models"))
  expect_true(is.list(.default_models))
  expect_true(length(.default_models) >= 8)
})

test_that(".default_models has no duplicate names", {
  expect_equal(length(names(.default_models)), length(unique(names(.default_models))))
})

test_that("each entry in .default_models has an engine set", {
  for (nm in names(.default_models)) {
    expect_true(nchar(.default_models[[nm]]$engine) > 0,
                info = paste("Model", nm, "has no engine"))
  }
})

# =============================================================================
# 5. Specific model configurations in .default_models
# =============================================================================

test_that("Elastic Net uses glmnet with penalty and mixture tunable", {
  spec <- .default_models$Elast
  expect_equal(spec$engine, "glmnet")
  args <- spec$args
  expect_true(is.call(rlang::eval_tidy(args$penalty)))
  expect_true(is.call(rlang::eval_tidy(args$mixture)))
})

test_that("XGBoost has fixed trees = 1000", {
  spec <- .default_models$XGboost
  expect_equal(spec$engine, "xgboost")
  expect_equal(rlang::eval_tidy(spec$args$trees), 1000)
})

test_that("RF uses rangerts with block_size tunable", {
  spec <- .default_models$RF
  expect_equal(spec$engine, "rangerts")
  expect_true(is.call(rlang::eval_tidy(spec$args$block_size)))
})

test_that("AR uses auto_arima engine (in the extended suite since 0.0.9.7)", {
  expect_null(.default_models$AR)
  spec <- .extended_models$AR
  expect_equal(spec$engine, "auto_arima")
})

test_that("DFM uses dfms engine with factors and lags tunable", {
  spec <- .default_models$DFM
  expect_equal(spec$engine, "dfms")
  expect_true(is.call(rlang::eval_tidy(spec$args$factors)))
  expect_true(is.call(rlang::eval_tidy(spec$args$lags)))
})

test_that("BART has sigest=1 in engine args", {
  spec <- .default_models$BART
  expect_equal(spec$engine, "dbarts")
  # Engine args should include sigest
  eng_args <- spec$eng_args
  expect_true("sigest" %in% names(eng_args))
})

# =============================================================================
# 6. The BART search grid keeps the terminal-node prior coefficient in [0.5, 0.95]
# =============================================================================

test_that("BART is tuned over prior_terminal_node_coef in [0.5, 0.95]", {
  skip_on_cran()
  set.seed(7)
  dates <- seq(as.Date("2012-01-01"), by = "quarter", length.out = 36)
  d <- data.frame(date = dates, gdp = rnorm(36, 3, 1.5), x1 = rnorm(36), x2 = rnorm(36))
  d$gdp[36] <- NA
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  fit <- suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models["BART"],
                 grid_levels = 6, cv_param = list(reps = 2), seed = 7,
                 difference = "none", compute_intervals = FALSE, compute_shap = FALSE)
  ))
  m <- fit$all_results %>% workflowsets::extract_workflow_set_result("normalized_BART") %>% tune::collect_metrics()
  expect_true(all(m$prior_terminal_node_coef >= 0.5 & m$prior_terminal_node_coef <= 0.95))
  expect_gt(length(unique(m$prior_terminal_node_coef)), 1)
})
