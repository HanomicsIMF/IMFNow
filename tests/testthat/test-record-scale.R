# =============================================================================
# The out-of-sample record in levels, the record-start and sample-start notes,
# the random forest's block cap and the differencing export (0.0.8.1).
# =============================================================================

# -----------------------------------------------------------------------------
# 1. .record_levels(): the record in levels of the target
# -----------------------------------------------------------------------------

test_that(".record_levels() adds the lagged level when the target was differenced, and repeats the record otherwise", {
  dates <- seq(as.Date("2015-01-01"), by = "quarter", length.out = 8)
  lv <- data.frame(date = dates, gdp = c(100, 102, 103, 107, 110, 108, 111, NA))
  rec <- data.frame(date = dates[c(3, 4, 5, 3, 4, 5)],
                    .model_desc = rep(c("A", "B"), each = 3),
                    .pred_oos = c(1.5, 3.5, 2.0, NA, 4.5, 3.5),
                    actual = c(1, 4, 3, 1, 4, 3), window_n = 2:4)
  out <- IMFNow:::.record_levels(rec, lv, "gdp", nonstat_depvar = 1)
  expect_equal(out$actual_level, c(103, 107, 110, 103, 107, 110))
  expect_equal(out$.pred_level, c(102 + 1.5, 103 + 3.5, 107 + 2.0, NA, 103 + 4.5, 107 + 3.5))
  out0 <- IMFNow:::.record_levels(rec, lv, "gdp", nonstat_depvar = 0)
  expect_equal(out0$.pred_level, rec$.pred_oos)
  expect_equal(out0$actual_level, rec$actual)
  # a table without `actual` (the anchored and benchmark rows) gets .pred_level only
  out_na <- IMFNow:::.record_levels(rec[, c("date", ".model_desc", ".pred_oos")], lv, "gdp", 1)
  expect_true(".pred_level" %in% names(out_na)); expect_false("actual_level" %in% names(out_na))
  expect_identical(IMFNow:::.record_levels(NULL, lv, "gdp", 1), NULL)
})

# -----------------------------------------------------------------------------
# 2. .record_start_note() and .sample_start_note()
# -----------------------------------------------------------------------------

test_that(".record_start_note() names the models whose record starts late, and is silent otherwise", {
  dates <- seq(as.Date("2015-01-01"), by = "quarter", length.out = 6)
  rec <- rbind(data.frame(date = dates, .model_desc = "A", .pred_oos = 1),
               data.frame(date = dates, .model_desc = "B", .pred_oos = c(NA, NA, NA, 1, 1, 1)),
               data.frame(date = dates, .model_desc = "Ensemble", .pred_oos = c(NA, NA, NA, 1, 1, 1)))
  note <- IMFNow:::.record_start_note(rec)
  expect_match(note, "starts on 2015-01-01 for A and later for B \\(2015-10-01\\)")
  expect_match(note, "the Ensemble, which needs every model, from 2015-10-01")
  rec$.pred_oos <- 1
  expect_null(IMFNow:::.record_start_note(rec))
  expect_null(IMFNow:::.record_start_note(rec[0, ]))
  expect_null(IMFNow:::.record_start_note(NULL))
})

test_that(".sample_start_note() names the predictors that shorten the sample from the start", {
  dates <- seq(as.Date("2015-01-01"), by = "quarter", length.out = 10)
  d <- data.frame(date = dates, gdp = c(1:9, NA), x1 = c(NA, NA, NA, 4:10), x2 = 1:10, x3 = c(NA, 2:10))
  fit <- tidyr::drop_na(d)
  note <- IMFNow:::.sample_start_note(d, fit, "gdp")
  expect_match(note, "starts on 2015-10-01: 3 earlier row\\(s\\)")
  expect_match(note, "x1, x3 are missing there")
  d$x1 <- 1:10; d$x3 <- 1:10
  expect_null(IMFNow:::.sample_start_note(d, tidyr::drop_na(d), "gdp"))
})

# -----------------------------------------------------------------------------
# 3. The random forest's block capped at the training rows
# -----------------------------------------------------------------------------

test_that("fit_rangerts_ts() caps the block at the training rows and predicts finite values", {
  set.seed(1)
  x <- data.frame(a = rnorm(15), b = rnorm(15)); y <- rnorm(15)
  f <- fit_rangerts_ts(x, y, block.size = 30, num.trees = 50, mtry = 1, bootstrap.ts = "moving",
                       num.threads = 1, seed = 1)
  expect_equal(f$block.size.used, 14L)
  expect_true(all(is.finite(predict(f, data = x[1:3, ], seed = 1)$predictions)))
  # the same forest as rangerts with the capped block
  g <- rangerts::rangerts(x = x, y = y, block.size = 14, num.trees = 50, mtry = 1, bootstrap.ts = "moving",
                          num.threads = 1, seed = 1)
  expect_equal(predict(f, data = x, seed = 1)$predictions, predict(g, data = x, seed = 1)$predictions)
  # no cap where the sample is longer than the block
  f2 <- fit_rangerts_ts(x, y, block.size = 10, num.trees = 50, mtry = 1, bootstrap.ts = "moving",
                        num.threads = 1, seed = 1)
  expect_equal(f2$block.size.used, 10L)
})

test_that("the rangerts engine of rand_forest_ts() fits through the cap", {
  set.seed(1)
  df <- data.frame(y = rnorm(15), a = rnorm(15), b = rnorm(15))
  spec <- rand_forest_ts(mtry = 1, trees = 50, block_size = 30) %>% parsnip::set_engine("rangerts")
  f <- parsnip::fit(spec, y ~ ., data = df)
  expect_equal(f$fit$block.size.used, 14L)
  expect_true(all(is.finite(predict(f, df[1:2, ])$.pred)))
})

# -----------------------------------------------------------------------------
# 4. Fit-based: the record in levels, the RF's record from the first window,
#    and the differencing export
# -----------------------------------------------------------------------------

test_that("a fit with the target differenced carries the record in levels, an RF record from the first window and exports the differencing table", {
  skip_on_cran()
  d <- IMFNow::data_example[["UGA"]]
  msgs <- character(0)
  fit <- withCallingHandlers(suppressWarnings(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models[c("Elast", "RF")], difference = "gdp",
                 grid_levels = 3, cv_param = list(reps = 5), seed = 42, compute_shap = FALSE)),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  oos <- fit$nowcast_oos
  expect_true(all(c(".pred_level", "actual_level") %in% names(oos)))
  idx <- match(oos$date, d$date)
  expect_equal(oos$actual_level, d$gdp[idx])
  expect_equal(oos$.pred_level - d$gdp[idx - 1], oos$.pred_oos)
  # the forest's record starts with the Elastic Net's (block capped), so no start note
  first <- tapply(oos$date[is.finite(oos$.pred_oos)], oos$.model_desc[is.finite(oos$.pred_oos)], min)
  expect_equal(length(unique(first)), 1L)
  expect_false(any(grepl("out-of-sample record starts on", msgs)))
  expect_false(anyNA(oos$.pred_oos[oos$.model_desc == "normalized_RF"]))
  expect_equal(sum(oos$.model_desc == "Ensemble"), sum(oos$.model_desc == "normalized_Elast"))

  tmp <- withr::local_tempdir()
  out_msgs <- character(0)
  out <- withCallingHandlers(suppressWarnings(
    outputNowcast(fit, country_iso3 = "UGA", save_path = tmp, export_csv = TRUE)),
    message = function(m) { out_msgs <<- c(out_msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_true(any(grepl("Stationarity treatment \\(user\\): gdp in first differences", out_msgs)))
  expect_identical(out$differencing, fit$differencing)
  expect_true(file.exists(file.path(tmp, "differencing.csv")))
  diff_csv <- read.csv(file.path(tmp, "differencing.csv"))
  expect_equal(diff_csv$variable, fit$differencing$variable)
  expect_equal(diff_csv$differenced, fit$differencing$differenced)
  ex <- read.csv(file.path(tmp, "nowcast_out_of_sample.csv"))
  expect_true(all(c(".pred_level", "actual_level") %in% names(ex)))
  # the benchmark and anchored rows take the same level columns
  for (m in c("Naive", "AR1", "Anchored_Best")) {
    sub <- ex[ex$.model_desc == m & is.finite(ex$.pred_oos), ]
    expect_gt(nrow(sub), 0)
    expect_true(all(is.finite(sub$.pred_level)), info = m)
    expect_equal(sub$.pred_level - sub$.pred_oos, sub$actual_level - sub$actual, info = m)
  }
  # the naive forecast in levels is the previous quarter's level
  nv <- ex[ex$.model_desc == "Naive" & is.finite(ex$.pred_oos), ]
  expect_equal(nv$.pred_level, d$gdp[match(as.Date(nv$date), d$date) - 1])
})

test_that("macroNowcast() says which predictors shorten the sample from the start", {
  skip_on_cran()
  d <- IMFNow::data_example[["UGA"]]
  pred <- setdiff(names(d), c("date", "gdp"))[1]
  d[[pred]][1:4] <- NA
  msgs <- character(0)
  fit <- withCallingHandlers(suppressWarnings(
    macroNowcast(gdp ~ ., data = d, models_list = .default_models["Elast"],
                 grid_levels = 3, cv_param = list(reps = 5), seed = 42, compute_shap = FALSE,
                 compute_intervals = FALSE)),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  note <- msgs[grepl("The fitted sample starts on", msgs)]
  expect_length(note, 1L)
  expect_match(note, paste0(pred, " is missing there"))
})
