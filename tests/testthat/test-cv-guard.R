# =============================================================================
# The cross-validation guard (`cv_guard_k`, 0.0.9.0): a model whose
# cross-validated loss exceeds k times the median of the suite leaves the
# Ensemble for the run, keeping its own rows, record and band; and the new
# defaults of both guards (3).
# =============================================================================

cvg_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

CVG_MODELS <- c("Elast", "PLS", "XGboost")

.cvg_cache <- new.env(parent = emptyenv())
cvg_fit <- function(key = "base", ...) {
  if (is.null(.cvg_cache[[key]])) {
    old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    set.seed(42)
    .cvg_cache[[key]] <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = cvg_data(40), models_list = .default_models[CVG_MODELS],
                   grid_levels = 3, cv_param = list(reps = 3), seed = 42, ...)
    ))
  }
  .cvg_cache[[key]]
}

# the fit with the cross-validated loss of `model` multiplied by `by` in the
# ranked table (the quantity the weights and the guard are built on)
cvg_inflate <- function(fit, model, by = 10) {
  tab <- fit$table_all_ranked$data
  i <- which(tab$wflow_id == model)
  tab$mean[i] <- by * tab$mean[i]
  fit$table_all_ranked$data <- tab
  fit
}

# the record of a fit as a dates x models matrix
cvg_record <- function(tab, model_names) {
  dates <- sort(unique(tab$date))
  mat <- sapply(model_names, function(m) { sub <- tab[tab$.model_desc == m, ]; sub$.pred_oos[match(dates, sub$date)] })
  list(dates = dates, mat = matrix(mat, nrow = length(dates), dimnames = list(NULL, model_names)))
}

cvg_plain <- function(d) {
  for (a in c("oos_predictions", "calibration_pool", "guarded", "refit_check", "failed_fits", "cv_guard")) attr(d, a) <- NULL
  d
}

# =============================================================================
# 1. The helpers
# =============================================================================

test_that(".cv_guard_table() drops the models beyond k times the median loss, never the selected one", {
  tab <- data.frame(wflow_id = c("a", "b", "c", "d"), mean = c(1, 1.2, 1.1, 4))
  g <- IMFNow:::.cv_guard_table(tab, "rmse", 3, best = "a")
  expect_identical(names(g), c("wflow_id", "mean", "ratio", "dropped"))
  expect_equal(g$ratio, tab$mean / median(tab$mean))
  expect_identical(g$dropped, c(FALSE, FALSE, FALSE, TRUE))
  expect_identical(attr(g, "k"), 3)
  # the selected model is never dropped, whatever its ratio
  expect_false(any(IMFNow:::.cv_guard_table(tab, "rmse", 3, best = "d")$dropped))
  # a lower k reaches more; NULL switches the guard off, the ratios stay
  expect_identical(IMFNow:::.cv_guard_table(tab, "rmse", 1)$dropped, c(FALSE, TRUE, FALSE, TRUE))   # ratios 0.87, 1.04, 0.96, 3.48
  off <- IMFNow:::.cv_guard_table(tab, "rmse", NULL)
  expect_false(any(off$dropped)); expect_equal(off$ratio, g$ratio); expect_null(attr(off, "k"))
  # a concordance metric: no ratio, nothing dropped
  rsq <- IMFNow:::.cv_guard_table(tab, "rsq", 3)
  expect_true(all(is.na(rsq$ratio))); expect_false(any(rsq$dropped))
  # fewer than three models: never touched
  expect_false(any(IMFNow:::.cv_guard_table(tab[c(1, 4), ], "rmse", 1.5)$dropped))
  # the matrix handed to .ensemble_rows(): the dropped columns TRUE on every row
  m <- IMFNow:::.cv_guard_matrix(c(FALSE, TRUE, FALSE), 4)
  expect_identical(dim(m), c(4L, 3L)); expect_identical(m[, 2], rep(TRUE, 4)); expect_false(any(m[, c(1, 3)]))
  # a dropped member leaves the row; the surviving weights are renormalised
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(rbind(c(1, 2, 100)), c(0.5, 0.3, 0.2), "inverse_loss",
                                                  IMFNow:::.cv_guard_matrix(c(FALSE, FALSE, TRUE), 1))), (0.5 * 1 + 0.3 * 2) / 0.8)
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(rbind(c(1, 2, 100)), c(0.5, 0.3, 0.2), "median",
                                                  IMFNow:::.cv_guard_matrix(c(FALSE, FALSE, TRUE), 1))), 1.5)
  # the validation
  expect_error(IMFNow:::.guard_k_spec(0, "cv_guard_k"), "`cv_guard_k` must be NULL")
  expect_error(IMFNow:::.guard_k_spec(c(1, 2), "cv_guard_k"), "median cross-validated loss")
  expect_null(IMFNow:::.guard_k_spec(NULL, "cv_guard_k"))
  expect_error(macroNowcast(gdp ~ ., data = cvg_data(40), cv_guard_k = -1), "`cv_guard_k` must be NULL")
})

# =============================================================================
# 2. The defaults and the diagnostics of a fit
# =============================================================================

test_that("both guards are on by default at 3 and the fit reports the cross-validation guard's table", {
  skip_on_cran()
  fit <- cvg_fit()
  expect_identical(fit$guard$k, 3); expect_identical(fit$guard$cv_k, 3)
  expect_identical(formals(macroNowcast)$guard_k, 3); expect_identical(formals(macroNowcast)$cv_guard_k, 3)
  expect_identical(formals(extract_all_results)$guard_k, 3); expect_identical(formals(extract_all_results)$cv_guard_k, 3)
  g <- fit$diagnostics$cv_guard
  expect_s3_class(g, "data.frame")
  expect_identical(names(g), c("wflow_id", "mean", "ratio", "dropped"))
  expect_setequal(g$wflow_id, fit$all_results$wflow_id)
  tab <- fit$table_all_ranked$data
  expect_equal(g$ratio, tab$mean[match(g$wflow_id, tab$wflow_id)] / median(tab$mean))
  expect_identical(g$dropped, g$ratio > 3)
  expect_identical(g, attr(fit$nowcast_all_models, "cv_guard"))
  # the same table with the guard off: ratios kept, nothing dropped
  off <- cvg_fit("off", cv_guard_k = NULL)
  expect_null(off$guard$cv_k)
  expect_equal(off$diagnostics$cv_guard$ratio, g$ratio); expect_false(any(off$diagnostics$cv_guard$dropped))
})

# =============================================================================
# 3. A model with an inflated cross-validated loss leaves the Ensemble and
#    keeps its own rows
# =============================================================================

test_that("the guard drops the model from the Ensemble everywhere and leaves the models' own output alone", {
  skip_on_cran()
  fit <- cvg_fit()
  models <- fit$all_results$wflow_id
  victim <- setdiff(models, fit$best_model_name)[1]
  bad <- cvg_inflate(fit, victim, by = 10)
  run <- function(f, ...) suppressWarnings(extract_all_results(f, conf_method = "split", ...))
  expect_message(a <- run(bad), "Cross-validation guard: .*left the Ensemble")
  expect_silent(suppressWarnings(b <- run(bad, cv_guard_k = NULL)))

  g <- attr(a, "cv_guard")
  expect_true(g$dropped[g$wflow_id == victim]); expect_false(any(g$dropped[g$wflow_id != victim]))
  expect_true(g$ratio[g$wflow_id == victim] > 3)
  expect_false(any(attr(b, "cv_guard")$dropped))

  # the models' own rows of the prediction table are identical
  expect_equal(cvg_plain(a[a$.model_desc != "Ensemble", ]), cvg_plain(b[b$.model_desc != "Ensemble", ]))
  # and their records
  oa <- attr(a, "oos_predictions"); ob <- attr(b, "oos_predictions")
  expect_equal(oa[oa$.model_desc != "Ensemble", ], ob[ob$.model_desc != "Ensemble", ])

  # the Ensemble of the guarded run is the inverse-loss mean of the survivors
  # (weights from the inflated table, renormalised); of the unguarded run,
  # of all three
  tab <- bad$table_all_ranked$data
  w <- (1 / tab$mean) / sum(1 / tab$mean); names(w) <- tab$wflow_id; w <- w[models]
  keep <- models != victim
  cl <- 0.9
  pm <- sapply(models, function(m) a$.pred[a$.model_desc == m & a$conf_level == cl])
  expect_equal(a$.pred[a$.model_desc == "Ensemble" & a$conf_level == cl], as.numeric(pm[, keep] %*% w[keep]) / sum(w[keep]))
  expect_equal(b$.pred[b$.model_desc == "Ensemble" & b$conf_level == cl], as.numeric(pm %*% w))
  ra <- cvg_record(oa, models)
  ea <- oa[oa$.model_desc == "Ensemble", ]; eb <- ob[ob$.model_desc == "Ensemble", ]
  complete <- complete.cases(ra$mat)
  expect_identical(ea$date, ra$dates[complete]); expect_identical(eb$date, ra$dates[complete])
  expect_equal(ea$.pred_oos, as.numeric(ra$mat[complete, keep] %*% w[keep]) / sum(w[keep]))
  expect_equal(eb$.pred_oos, as.numeric(ra$mat[complete, ] %*% w))
  expect_false(isTRUE(all.equal(ea$.pred_oos, eb$.pred_oos)))

  # the Ensemble's band is its own: finite at the nowcast date, and not the
  # unguarded band (a different score pool)
  nd <- max(a$date)
  ha <- a[a$.model_desc == "Ensemble" & a$conf_level == cl & a$date == nd, ]
  hb <- b[b$.model_desc == "Ensemble" & b$conf_level == cl & b$date == nd, ]
  expect_true(is.finite(ha$.pred_lower) && is.finite(ha$.pred_upper))
  expect_false(isTRUE(all.equal(c(ha$.pred_lower, ha$.pred_upper), c(hb$.pred_lower, hb$.pred_upper))))

  # under the median combiner the Ensemble is the median of the survivors
  expect_message(m <- run(bad, ensemble = "median"), "Cross-validation guard")
  expect_equal(m$.pred[m$.model_desc == "Ensemble" & m$conf_level == cl], apply(pm[, keep], 1, median))

  # the selected model is never dropped, however bad its ratio
  best_bad <- cvg_inflate(fit, fit$best_model_name, by = 10)
  expect_silent(suppressWarnings(s <- run(best_bad)))
  gs <- attr(s, "cv_guard")
  expect_true(gs$ratio[gs$wflow_id == fit$best_model_name] > 3)
  expect_false(any(gs$dropped))

  # the jackknife path: the record's Ensemble is formed from the survivors too
  expect_message(j <- suppressWarnings(extract_all_results(bad, conf_method = "jackknife")), "Cross-validation guard")
  oj <- attr(j, "oos_predictions"); rj <- cvg_record(oj, models); ej <- oj[oj$.model_desc == "Ensemble", ]
  cj <- complete.cases(rj$mat)
  expect_equal(ej$.pred_oos, as.numeric(rj$mat[cj, keep] %*% w[keep]) / sum(w[keep]))
  expect_equal(oj[oj$.model_desc == victim, c("date", ".pred_oos")],
               fit$nowcast_oos[fit$nowcast_oos$.model_desc == victim, c("date", ".pred_oos")])
})

# =============================================================================
# 4. The output step exports the table when a model was dropped
# =============================================================================

test_that("outputNowcast() exports ensemble_cv_guard.csv when the guard dropped a model, not otherwise", {
  skip_on_cran()
  fit <- cvg_fit()
  td <- file.path(tempdir(), "cvg_out_a"); dir.create(td, showWarnings = FALSE); on.exit(unlink(td, recursive = TRUE), add = TRUE)
  suppressWarnings(suppressMessages(outputNowcast(fit, country_iso3 = "UGA", start_date = as.Date("2010-01-01"),
                                                  save_path = td, export_csv = TRUE)))
  expect_true(file.exists(file.path(td, "nowcast_best_model.csv")))
  expect_false(file.exists(file.path(td, "ensemble_cv_guard.csv")))
  dropped <- fit
  dropped$diagnostics$cv_guard$dropped[2] <- TRUE
  td2 <- file.path(tempdir(), "cvg_out_b"); dir.create(td2, showWarnings = FALSE); on.exit(unlink(td2, recursive = TRUE), add = TRUE)
  suppressWarnings(suppressMessages(outputNowcast(dropped, country_iso3 = "UGA", start_date = as.Date("2010-01-01"),
                                                  save_path = td2, export_csv = TRUE)))
  expect_true(file.exists(file.path(td2, "ensemble_cv_guard.csv")))
  csv <- read.csv(file.path(td2, "ensemble_cv_guard.csv"))
  expect_identical(names(csv), c("wflow_id", "mean", "ratio", "dropped"))
  expect_true(csv$dropped[2])
})
