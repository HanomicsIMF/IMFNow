# =============================================================================
# The Ensemble of the members that predicted (`ensemble_min_share`, 0.0.9.1):
# a date's Ensemble is the combination of the models whose prediction is
# finite and not set aside, when at least half the suite and at least two
# models are members; the record carries `n_members`.
# =============================================================================

em_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

EM_MODELS <- c("Elast", "PLS", "XGboost")

.em_cache <- new.env(parent = emptyenv())
em_fit <- function(key = "base", ...) {
  if (is.null(.em_cache[[key]])) {
    old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    set.seed(42)
    .em_cache[[key]] <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = em_data(40), models_list = .default_models[EM_MODELS],
                   grid_levels = 3, cv_param = list(reps = 3), seed = 42, ...)
    ))
  }
  .em_cache[[key]]
}

em_plain <- function(d) {
  for (a in c("oos_predictions", "calibration_pool", "guarded", "refit_check", "failed_fits", "cv_guard", "ensemble_members")) attr(d, a) <- NULL
  d
}

# =============================================================================
# 1. The helpers
# =============================================================================

test_that(".ensemble_rows() combines the members that predicted, above the floor", {
  mat <- rbind(c(1, 2, 6), c(1, NA, 6), c(2, 2, 2), c(NA, NA, 5), c(NA, 3, 9))
  w <- c(0.5, 0.3, 0.2)
  # the rule until 0.0.9.0 (min_members NULL): a missing member voids the row
  old <- IMFNow:::.ensemble_rows(mat, w, "inverse_loss")
  expect_equal(as.numeric(old), c(sum(w * mat[1, ]), NA, 2, NA, NA))
  expect_identical(attr(old, "n_members"), c(3L, 2L, 3L, 1L, 2L))
  # the floor at two: the survivors' weights renormalised; a single member is no Ensemble
  new <- IMFNow:::.ensemble_rows(mat, w, "inverse_loss", min_members = 2L)
  expect_equal(as.numeric(new), c(sum(w * mat[1, ]), (0.5 * 1 + 0.2 * 6) / 0.7, 2, NA, (0.3 * 3 + 0.2 * 9) / 0.5))
  expect_identical(attr(new, "n_members"), attr(old, "n_members"))
  # on the complete rows the two rules agree bit for bit
  expect_identical(as.numeric(new)[c(1, 3)], as.numeric(old)[c(1, 3)])
  # the floor at three: only the complete rows
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(mat, w, "inverse_loss", min_members = 3L)), as.numeric(old))
  # a guarded member counts as missing
  g <- matrix(FALSE, 5, 3); g[1, 3] <- TRUE
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(mat, w, "inverse_loss", g, min_members = 2L))[1], (0.5 * 1 + 0.3 * 2) / 0.8)
  expect_identical(attr(IMFNow:::.ensemble_rows(mat, w, "inverse_loss", g, min_members = 2L), "n_members")[1], 2L)
  # the median combiner over the members
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(mat, w, "median", min_members = 2L)), c(2, 3.5, 2, NA, 6))
  # the floor: at least two, at least half, never more than the suite
  expect_identical(sapply(c(1, 2, 3, 4, 7, 8, 9), IMFNow:::.ensemble_min_members), c(1L, 2L, 2L, 2L, 4L, 4L, 5L))
  expect_identical(IMFNow:::.ensemble_min_members(8, 1), 8L)
  expect_identical(IMFNow:::.ensemble_min_members(8, 0.25), 2L)
  expect_null(IMFNow:::.ensemble_min_members(8, NULL))
  # the validation
  expect_error(IMFNow:::.ensemble_min_share_spec(0), "`ensemble_min_share` must be NULL")
  expect_error(IMFNow:::.ensemble_min_share_spec(1.5), "single number in \\(0, 1\\]")
  expect_identical(IMFNow:::.ensemble_min_share_spec(1), 1)
  expect_error(macroNowcast(gdp ~ ., data = em_data(40), ensemble_min_share = 2), "`ensemble_min_share` must be NULL")
})

test_that(".oos_prediction_table() forms the Ensemble from the members and records them", {
  dates <- seq(as.Date("2020-01-01"), by = "quarter", length.out = 4)
  mat <- rbind(c(1, 2, 6), c(1, NA, 6), c(NA, NA, 5), c(2, 2, 2))
  w <- c(0.5, 0.3, 0.2); models <- c("a", "b", "c")
  tab <- IMFNow:::.oos_prediction_table(dates, mat, actual = c(2, 3, 4, 5), models, w, window_n = 10:13,
                                        min_members = 2L)
  expect_identical(names(tab), c("date", ".model_desc", ".pred_oos", "actual", "window_n", "n_members"))
  expect_true(all(is.na(tab$n_members[tab$.model_desc != "Ensemble"])))
  ens <- tab[tab$.model_desc == "Ensemble", ]
  expect_identical(ens$date, dates[c(1, 2, 4)])
  expect_identical(ens$n_members, c(3L, 2L, 3L))
  expect_equal(ens$.pred_oos, c(sum(w * mat[1, ]), (0.5 * 1 + 0.2 * 6) / 0.7, 2))
  miss <- attr(tab, "members_missing")
  expect_identical(names(miss), c("date", "n_members", "missing"))
  expect_identical(miss$date, dates[2:3]); expect_identical(miss$n_members, c(2L, 1L))
  expect_identical(miss$missing, c("b", "a; b"))
  # the every-member rule: the incomplete dates have no Ensemble, the listing is the same
  old <- IMFNow:::.oos_prediction_table(dates, mat, actual = c(2, 3, 4, 5), models, w, window_n = 10:13)
  expect_identical(old$date[old$.model_desc == "Ensemble"], dates[c(1, 4)])
  expect_identical(attr(old, "members_missing"), miss)
  # a model outside the suite (dropped by the cross-validation guard) is never "missing"
  g <- IMFNow:::.cv_guard_matrix(c(FALSE, TRUE, FALSE), 4)
  cv <- IMFNow:::.oos_prediction_table(dates, mat, actual = c(2, 3, 4, 5), models, w, window_n = 10:13,
                                       guarded = g, min_members = 2L, suite = c(TRUE, FALSE, TRUE))
  ecv <- cv[cv$.model_desc == "Ensemble", ]
  expect_identical(ecv$date, dates[c(1, 2, 4)]); expect_identical(ecv$n_members, c(2L, 2L, 2L))
  expect_equal(ecv$.pred_oos[1], (0.5 * 1 + 0.2 * 6) / 0.7)
  mcv <- attr(cv, "members_missing")
  expect_identical(mcv$date, dates[3]); expect_identical(mcv$missing, "a")
  # nothing calibrated
  e <- IMFNow:::.oos_prediction_table(as.Date(character(0)), matrix(numeric(0), 0, 3), numeric(0), models, w, integer(0))
  expect_identical(nrow(e), 0L); expect_identical(nrow(attr(e, "members_missing")), 0L)
})

# =============================================================================
# 2. A fit: the default, the record's column, the diagnostics, and equality
#    with the every-member rule where nothing is missing
# =============================================================================

test_that("a fit carries n_members on the Ensemble's record rows and lists the dates with a missing member", {
  skip_on_cran()
  fit <- em_fit()
  expect_identical(fit$ensemble_min_share, 0.5)
  expect_identical(formals(macroNowcast)$ensemble_min_share, 0.5)
  expect_identical(formals(extract_all_results)$ensemble_min_share, 0.5)
  oos <- fit$nowcast_oos
  expect_true("n_members" %in% names(oos))
  expect_true(all(is.na(oos$n_members[oos$.model_desc != "Ensemble"])))
  ens <- oos[oos$.model_desc == "Ensemble", ]
  expect_true(all(ens$n_members >= 2L & ens$n_members <= 3L))
  em <- fit$diagnostics$ensemble_members
  expect_s3_class(em, "data.frame"); expect_identical(names(em), c("date", "n_members", "missing"))
  expect_identical(em, attr(fit$nowcast_all_models, "ensemble_members"))
  # the dates where every model predicted have three members and the same
  # Ensemble as the every-member rule; the dates with a missing member are
  # exactly the listed ones
  models <- fit$all_results$wflow_id
  wide <- sapply(models, function(m) { s <- oos[oos$.model_desc == m, ]; s$.pred_oos[match(ens$date, s$date)] })
  n_fin <- rowSums(is.finite(matrix(wide, nrow = nrow(ens))))
  expect_identical(ens$n_members, as.integer(n_fin))
  expect_setequal(em$date, oos$date[oos$.model_desc != "Ensemble" & !is.finite(oos$.pred_oos)])
  old <- suppressWarnings(suppressMessages(extract_all_results(fit, conf_method = "jackknife", ensemble_min_share = NULL)))
  oo <- attr(old, "oos_predictions"); eo <- oo[oo$.model_desc == "Ensemble", ]
  full <- ens[ens$n_members == 3L, ]
  expect_identical(eo$date, full$date)
  expect_equal(eo$.pred_oos, full$.pred_oos)
  expect_identical(attr(old, "ensemble_members"), em)
})

# =============================================================================
# 3. A model whose prediction over the table fails: the table's Ensemble is
#    formed from the others (until 0.0.9.0 it was NA on those rows)
# =============================================================================

test_that("the prediction table's Ensemble exists where a model's prediction is NA, from the members", {
  skip_on_cran()
  fit <- em_fit()
  models <- fit$all_results$wflow_id
  # the second model's table data loses a predictor: its prediction fails
  calls <- 0L
  local_mocked_bindings(
    .fill_target_lags_model = function(fit, data, depvar, lags_y) {
      calls <<- calls + 1L
      if (calls == 2L) data$ip <- NULL
      data
    },
    .package = "IMFNow")
  expect_warning(
    res <- suppressMessages(extract_all_results(fit, conf_level = 0.9, conf_method = "split")),
    "prediction over the fitted sample and the nowcast rows failed for")
  failed <- unique(attr(res, "failed_fits")$.model_desc[attr(res, "failed_fits")$stage == "table"])
  expect_length(failed, 1L)
  cl <- 0.9
  bad <- res[res$.model_desc == failed & res$conf_level == cl, ]
  expect_true(all(is.na(bad$.pred)))
  ens <- res[res$.model_desc == "Ensemble" & res$conf_level == cl, ]
  expect_true(all(is.finite(ens$.pred)))
  keep <- setdiff(models, failed)
  tab <- fit$table_all_ranked$data
  w <- (1 / tab$mean) / sum(1 / tab$mean); names(w) <- tab$wflow_id
  pm <- sapply(keep, function(m) res$.pred[res$.model_desc == m & res$conf_level == cl])
  expect_equal(ens$.pred, as.numeric(pm %*% w[keep]) / sum(w[keep]))
  # with the every-member rule those rows have no Ensemble
  calls <- 0L
  expect_warning(
    old <- suppressMessages(extract_all_results(fit, conf_level = 0.9, conf_method = "split", ensemble_min_share = NULL)),
    "prediction over the fitted sample and the nowcast rows failed for")
  expect_true(all(is.na(old$.pred[old$.model_desc == "Ensemble"])))
})
