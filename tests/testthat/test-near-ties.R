# =============================================================================
# The cross-validation near-ties of the selected model (`.near_ties()`,
# `$diagnostics$near_ties`, 0.0.9.4): the models within one
# standard error of the selected model's mean cross-validated loss are
# reported, and the selection is unchanged.
# =============================================================================

nt_tab <- function() data.frame(wflow_id = c("normalized_PLS", "normalized_DFM", "normalized_RF", "normalized_BART"),
                                mean = c(1.10, 1.00, 1.05, 1.80), std_err = c(0.18, 0.20, 0.19, 0.15),
                                rank = c(3L, 1L, 2L, 4L), .metric = "rmse")

test_that(".near_ties() ranks the suite on the metric and flags the models within one SE of the best", {
  nt <- .near_ties(nt_tab(), "rmse")
  expect_identical(names(nt), c("wflow_id", "mean", "std_err", "gap", "gap_se", "tied", "rank"))
  expect_identical(nt$wflow_id, c("normalized_DFM", "normalized_RF", "normalized_PLS", "normalized_BART"))
  expect_identical(nt$rank, 1:4)
  expect_equal(nt$gap, c(0, 0.05, 0.10, 0.80))
  expect_equal(nt$gap_se, c(0, 0.05, 0.10, 0.80) / 0.20)            # in units of the best model's SE
  expect_identical(nt$tied, c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(attr(nt, "se"), 1)
  # a stricter or looser tolerance
  expect_identical(.near_ties(nt_tab(), "rmse", se = 0.4)$tied, c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(.near_ties(nt_tab(), "rmse", se = 5)$tied, rep(TRUE, 4))
})

test_that(".near_ties() reads a concordance metric the other way round", {
  tab <- nt_tab(); tab$.metric <- "ccc"
  nt <- .near_ties(tab, "ccc")
  expect_identical(nt$wflow_id[1], "normalized_BART")                 # the highest concordance is best
  expect_equal(nt$gap, c(0, 1.80 - 1.10, 1.80 - 1.05, 1.80 - 1.00))
  expect_equal(nt$gap_se[2], 0.70 / 0.15)
  expect_identical(nt$tied, c(TRUE, FALSE, FALSE, FALSE))
  nt2 <- .near_ties(tab, "rsq", se = 6)                               # gaps of 4.7 to 5.3 SE
  expect_identical(nt2$tied, c(TRUE, TRUE, TRUE, TRUE))
})

test_that(".near_ties() copes with a missing or zero standard error and an empty table", {
  tab <- nt_tab(); tab$std_err[tab$wflow_id == "normalized_DFM"] <- 0
  nt <- .near_ties(tab, "rmse")
  expect_true(all(is.na(nt$gap_se)))
  expect_identical(nt$tied, c(TRUE, FALSE, FALSE, FALSE))           # the best is tied with itself only
  tab$std_err <- NULL
  nt <- .near_ties(tab, "rmse")
  expect_true(all(is.na(nt$std_err))); expect_identical(nt$tied, c(TRUE, FALSE, FALSE, FALSE))
  # an exact tie in the mean is a tie whatever the standard error
  tab <- nt_tab(); tab$std_err[2] <- 0; tab$mean[3] <- 1.00
  expect_identical(.near_ties(tab, "rmse")$tied, c(TRUE, TRUE, FALSE, FALSE))
  e <- .near_ties(data.frame(), "rmse")
  expect_identical(nrow(e), 0L); expect_identical(names(e), c("wflow_id", "mean", "std_err", "gap", "gap_se", "tied", "rank"))
})

test_that(".near_ties_note() names the tied models and is silent without a tie", {
  nt <- .near_ties(nt_tab(), "rmse")
  note <- .near_ties_note(nt, "rmse")
  expect_match(note, "^Selected model: DFM \\(cross-validated rmse 1\\); RF \\(0.25 SE\\), PLS \\(0.50 SE\\) are within one standard error of it")
  expect_match(note, "anchored Ensemble"); expect_match(note, "near-tie")
  expect_false(grepl("BART", note))
  one <- .near_ties(nt_tab(), "rmse", se = 0.4)
  expect_match(.near_ties_note(one, "rmse"), "RF \\(0.25 SE\\) is within 0.4 standard errors of it")
  expect_null(.near_ties_note(.near_ties(nt_tab(), "rmse", se = 0.01), "rmse"))
  expect_null(.near_ties_note(.near_ties(data.frame(), "rmse"), "rmse"))
  expect_null(.near_ties_note(NULL, "rmse"))
})

# =============================================================================
# On a fit
# =============================================================================

nt_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  df <- data.frame(date = dates, gdp = cumsum(rnorm(n, 0.5, 1)), cpi = rnorm(n, 2, 0.3), ip = rnorm(n, 50, 5))
  df$gdp[n] <- NA
  df
}

test_that("a fit reports the near-ties of its selection in $diagnostics and leaves the selection as it was", {
  skip_on_cran()
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(42)
  msgs <- character(0)
  fit <- withCallingHandlers(
    suppressWarnings(macroNowcast(gdp ~ ., data = nt_data(40), models_list = .default_models[c("Elast", "PLS", "XGboost")],
                                  grid_levels = 3, cv_param = list(reps = 3), seed = 42, compute_intervals = FALSE)),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  nt <- fit$diagnostics$near_ties
  expect_s3_class(nt, "data.frame")
  expect_identical(nrow(nt), 3L)
  expect_identical(nt$wflow_id[1], fit$best_model_name)              # the selection is the rank-1 model, as before
  expect_true(nt$tied[1]); expect_equal(nt$gap[1], 0); expect_identical(nt$rank, 1:3)
  tab <- as.data.frame(fit$table_all_ranked$data)
  expect_equal(nt$mean, tab$mean[match(nt$wflow_id, tab$wflow_id)])
  expect_equal(nt$std_err, tab$std_err[match(nt$wflow_id, tab$wflow_id)])
  expect_true(all(diff(nt$mean) >= 0))                                # rmse: ascending
  expect_identical(.near_ties(tab, fit$metric), nt)
  # the message is printed exactly when a second model is tied
  has_note <- any(grepl("^Selected model:", msgs))
  expect_identical(has_note, sum(nt$tied) >= 2L)
  if (has_note) expect_identical(sum(grepl("^Selected model:", msgs)), 1L)
})
