# =============================================================================
# Robust combiner (`ensemble = "median"`) and plausibility guard (`guard_k`):
# the Ensemble as the median of the models, and predictions too far from the
# others set aside from the record, the Ensemble and the score pools.
# =============================================================================

make_eg_data <- function(n = 40) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

eg_half_width <- function(e, level) {
  s <- sort(e[is.finite(e)]); n <- length(s)
  if (n < 5) return(NA_real_)
  k <- ceiling(level * (n + 1)); if (k > n) Inf else s[k]
}

EG_MODELS <- c("Elast", "PLS", "XGboost")

.eg_cache <- new.env(parent = emptyenv())
eg_fit <- function(key, compute_shap = FALSE, ...) {
  if (is.null(.eg_cache[[key]])) {
    old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    set.seed(42)
    .eg_cache[[key]] <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = make_eg_data(40), models_list = .default_models[EG_MODELS],
                   grid_levels = 3, cv_param = list(reps = 3), seed = 42,
                   compute_shap = compute_shap, shap_B = 10L, ...)
    ))
  }
  .eg_cache[[key]]
}

# the record of a fit as a dates x models matrix, models in `model_names` order
eg_record_matrix <- function(fit, model_names = fit$all_results$wflow_id) {
  oos <- fit$nowcast_oos
  dates <- sort(unique(oos$date))
  mat <- sapply(model_names, function(m) {
    sub <- oos[oos$.model_desc == m, ]
    sub$.pred_oos[match(dates, sub$date)]
  })
  list(dates = dates, mat = matrix(mat, nrow = length(dates), dimnames = list(NULL, model_names)),
       actual = oos$actual[match(dates, oos$date)])
}

# =============================================================================
# 1. The helpers
# =============================================================================

test_that(".ensemble_rows() forms the weighted mean or the median of the members", {
  mat <- rbind(c(1, 2, 6), c(1, NA, 6), c(2, 2, 2), c(0, 1, 100))
  w <- c(0.5, 0.3, 0.2)
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(mat, w, "inverse_loss")), c(sum(w * mat[1, ]), NA, 2, sum(w * mat[4, ])))
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(mat, w, "median")), c(2, NA, 2, 1))
  # a guarded member leaves the row; the surviving weights are renormalised
  g <- matrix(FALSE, 4, 3); g[4, 3] <- TRUE; g[2, 2] <- TRUE
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(mat, w, "inverse_loss", g)),
               c(sum(w * mat[1, ]), (0.5 * 1 + 0.2 * 6) / 0.7, 2, (0.5 * 0 + 0.3 * 1) / 0.8))
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(mat, w, "median", g)), c(2, 3.5, 2, 0.5))
  # fewer than two members: no Ensemble (a single-model suite keeps its one member)
  g1 <- matrix(FALSE, 4, 3); g1[1, 2:3] <- TRUE
  expect_true(is.na(IMFNow:::.ensemble_rows(mat, w, "inverse_loss", g1)[1]))
  expect_equal(as.numeric(IMFNow:::.ensemble_rows(matrix(c(3, NA), ncol = 1), 1, "inverse_loss")), c(3, NA))
  expect_error(IMFNow:::.ensemble_rows(mat, w, "trimmed"))
})

test_that(".guard_flags() flags predictions beyond k times the range from the median", {
  mat <- rbind(c(1, 2, 3, 50), c(1, 2, NA, 50), c(1, 2, 3, 4), c(NA, NA, 1, 100))
  f <- IMFNow:::.guard_flags(mat, k = 5, target_range = 4)     # threshold 20
  expect_identical(dim(f), c(4L, 4L))
  expect_identical(which(f), which(matrix(c(FALSE, FALSE, FALSE, FALSE,
                                             FALSE, FALSE, FALSE, FALSE,
                                             FALSE, FALSE, FALSE, FALSE,
                                             TRUE,  TRUE,  FALSE, FALSE), 4, 4)))
  d <- attr(f, "detail")
  expect_identical(d$row, c(1L, 2L)); expect_identical(d$col, c(4L, 4L))
  expect_equal(d$.pred, c(50, 50)); expect_equal(d$center, c(2.5, 2)); expect_equal(d$threshold, c(20, 20))
  expect_true(all(d$set_aside))
  # row 4 has two finite values only: never guarded; k NULL: nothing
  expect_false(any(f[4, ]))
  expect_false(any(IMFNow:::.guard_flags(mat, NULL, 4)))
  expect_null(attr(IMFNow:::.guard_flags(mat, NULL, 4), "detail"))
  # the majority rule: a row where the rule would flag half or more of the
  # finite predictions is left alone and listed with set_aside = FALSE; a
  # minority is set aside, the odd one out of three included (the rule
  # needs a sane majority)
  f2 <- IMFNow:::.guard_flags(rbind(c(1, 100, 110, NA, NA, NA), c(1, 2, 3, 100, 120, 130), c(1, 2, 100, 110, 3, 4)),
                              k = 5, target_range = 4)
  expect_identical(which(f2[1, ]), 1L)           # 1 of 3 finite: a minority; set aside
  expect_false(any(f2[2, ]))                     # median between two groups: all 6 out; left alone
  expect_identical(which(f2[3, ]), c(3L, 4L))    # 2 of 6: a minority; set aside
  d2 <- attr(f2, "detail")
  expect_identical(d2$row, c(1L, rep(2L, 6), 3L, 3L))
  expect_identical(d2$set_aside, c(TRUE, rep(FALSE, 6), TRUE, TRUE))
  # a degenerate threshold switches the guard off
  expect_false(any(IMFNow:::.guard_flags(mat, k = 5, target_range = 0)))
  expect_false(any(IMFNow:::.guard_flags(mat, k = 5, target_range = NA_real_)))
  expect_null(attr(IMFNow:::.guard_flags(mat, k = 5, target_range = 0), "detail"))
  expect_error(IMFNow:::.guard_k_spec(-1), "single positive number")
  expect_error(IMFNow:::.guard_k_spec(c(1, 2)), "single positive number")
  expect_null(IMFNow:::.guard_k_spec(NULL))
  expect_equal(IMFNow:::.target_range(c(1, NA, 4, 2)), 3)
  expect_equal(IMFNow:::.target_range(c(1, NA)), 0)
  expect_error(macroNowcast(gdp ~ ., data = make_eg_data(40), guard_k = 0), "single positive number")
})

# =============================================================================
# 2. The inverse-loss Ensemble is the weighted mean; the median Ensemble the
#    median; the models are the same under both
# =============================================================================

test_that("the Ensemble is the weighted mean under inverse_loss and the median under median", {
  skip_on_cran()
  base <- eg_fit("base")
  med  <- eg_fit("median", ensemble = "median")
  expect_identical(base$ensemble, "inverse_loss"); expect_identical(med$ensemble, "median")
  expect_identical(base$guard$k, 3); expect_identical(base$guard$cv_k, 3); expect_identical(nrow(base$guard$removed), 0L)   # on by default since 0.0.9.0; nothing reached here
  expect_identical(names(base$guard$removed), c("date", ".model_desc", ".pred", "center", "threshold", "stage", "set_aside"))
  models <- base$all_results$wflow_id
  expect_length(models, 3L)

  # the weights: inverse CV loss, normalised
  tab <- base$table_all_ranked$data
  w <- (1 / tab$mean) / sum(1 / tab$mean); names(w) <- tab$wflow_id
  w <- w[models]

  # the out-of-sample record
  rb <- eg_record_matrix(base, models); rm <- eg_record_matrix(med, models)
  expect_equal(rb$mat, rm$mat)                          # the models' records are the same
  ens_b <- base$nowcast_oos[base$nowcast_oos$.model_desc == "Ensemble", ]
  ens_m <- med$nowcast_oos[med$nowcast_oos$.model_desc == "Ensemble", ]
  complete <- complete.cases(rb$mat)
  expect_identical(ens_b$date, rb$dates[complete]); expect_identical(ens_m$date, rb$dates[complete])
  expect_equal(ens_b$.pred_oos, as.numeric(rb$mat[complete, ] %*% w))
  expect_equal(ens_m$.pred_oos, apply(rb$mat[complete, ], 1, median))
  expect_false(isTRUE(all.equal(ens_b$.pred_oos, ens_m$.pred_oos)))

  # the prediction table: the models' rows and bands are identical, the
  # Ensemble rows differ, each the combination of the models' predictions
  nb <- base$nowcast_all_models; nm <- med$nowcast_all_models
  plain <- function(d) { for (a in c("oos_predictions", "calibration_pool", "guarded")) attr(d, a) <- NULL; d }
  expect_equal(plain(nb[nb$.model_desc != "Ensemble", ]), plain(nm[nm$.model_desc != "Ensemble", ]))
  cl <- base$conf_level
  pb <- sapply(models, function(m) nb$.pred[nb$.model_desc == m & nb$conf_level == cl])
  dates <- nb$date[nb$.model_desc == models[1] & nb$conf_level == cl]
  eb <- nb$.pred[nb$.model_desc == "Ensemble" & nb$conf_level == cl]
  em <- nm$.pred[nm$.model_desc == "Ensemble" & nm$conf_level == cl]
  expect_equal(eb, as.numeric(pb %*% w))
  expect_equal(em, apply(pb, 1, median))

  # the median Ensemble's additive band, when the studentised pool is not
  # used, is the order statistic of its own record errors; here the
  # studentised pool is used (three models, several configurations), so the
  # band is finite at 90 percent and the two Ensembles' bands differ
  nd <- max(dates)
  hb <- nb[nb$.model_desc == "Ensemble" & nb$conf_level == 0.9 & nb$date == nd, ]
  hm <- nm[nm$.model_desc == "Ensemble" & nm$conf_level == 0.9 & nm$date == nd, ]
  expect_true(is.finite(hb$.pred_lower) && is.finite(hm$.pred_lower))

  # the anchored nowcast follows the record: Anchored_Best identical,
  # Anchored_Ensemble built from each fit's own Ensemble record
  expect_equal(base$anchored$oos[base$anchored$oos$.model_desc == "Anchored_Best", ],
               med$anchored$oos[med$anchored$oos$.model_desc == "Anchored_Best", ])
  ae <- med$anchored$oos[med$anchored$oos$.model_desc == "Anchored_Ensemble", ]
  ar <- med$benchmarks$oos[med$benchmarks$oos$.model_desc == "AR1", ]
  i <- which(is.finite(ae$.pred_oos))[1]
  expect_equal(ae$.pred_oos[i], ae$w_ar[i] * ar$.pred_oos[ar$date == ae$date[i]] +
                 (1 - ae$w_ar[i]) * ens_m$.pred_oos[ens_m$date == ae$date[i]])
})

# =============================================================================
# 3. The guard: a constant chosen from the unguarded record so that some
#    predictions are set aside; the record, the Ensemble and the bands follow
# =============================================================================

test_that("guard_k sets aside the predictions beyond the threshold and the Ensemble is formed from the rest", {
  skip_on_cran()
  base <- eg_fit("base")
  models <- base$all_results$wflow_id
  rb <- eg_record_matrix(base, models)
  # the training window of calibration date t is the fitted rows before it
  data_fit <- na.omit(base$data_nowcast)
  y <- data_fit$gdp
  ranges <- sapply(rb$dates, function(t) diff(range(y[data_fit$date < t])))
  # deviation of each prediction from its date's median, in units of the range
  dev <- t(sapply(seq_along(rb$dates), function(i) {
    x <- rb$mat[i, ]; if (sum(is.finite(x)) < 3) return(rep(NA_real_, 3))
    abs(x - median(x, na.rm = TRUE)) / ranges[i]
  }))
  k <- as.numeric(quantile(dev, 0.9, na.rm = TRUE))   # reaches about a tenth of the cells
  reached <- dev > k; reached[is.na(reached)] <- FALSE
  # the majority rule: a date where the rule reaches half or more of the
  # finite predictions (two of three here) is left alone
  majority <- rowSums(reached) * 2 >= rowSums(is.finite(rb$mat))
  expected <- reached; expected[majority, ] <- FALSE
  expect_true(any(expected) && !all(expected))

  g <- eg_fit("guard", guard_k = k, compute_shap = TRUE)   # SHAP for the output step below
  expect_identical(g$guard$k, k)
  removed <- g$guard$removed
  cal <- removed[removed$stage == "calibration", ]
  expect_identical(nrow(cal), sum(reached))                 # every cell the rule reached is listed
  expect_identical(sum(cal$set_aside), sum(expected))       # the minority ones set aside
  for (j in seq_len(nrow(cal))) {
    i <- match(cal$date[j], rb$dates); m <- match(cal$.model_desc[j], models)
    expect_true(reached[i, m], info = paste(cal$date[j], cal$.model_desc[j]))
    expect_identical(cal$set_aside[j], !majority[i], info = paste(cal$date[j], cal$.model_desc[j]))
    expect_equal(cal$.pred[j], unname(rb$mat[i, m]))
    expect_equal(cal$center[j], median(rb$mat[i, ]))
    expect_equal(cal$threshold[j], k * ranges[i])
  }

  # the record: NA where guarded, the base value elsewhere; the Ensemble on
  # the dates with at least two finite members, from those members with
  # renormalised weights
  rg <- eg_record_matrix(g, models)
  expect_identical(rg$dates, rb$dates)
  expect_true(all(is.na(rg$mat[expected])))
  expect_equal(rg$mat[!expected], rb$mat[!expected])
  tab <- base$table_all_ranked$data
  w <- (1 / tab$mean) / sum(1 / tab$mean); names(w) <- tab$wflow_id; w <- w[models]
  ens_g <- g$nowcast_oos[g$nowcast_oos$.model_desc == "Ensemble", ]
  ens_hand <- sapply(seq_along(rb$dates), function(i) {
    member <- !expected[i, ]; x <- rb$mat[i, member]
    if (sum(member) < 2 || anyNA(x)) return(NA_real_)
    sum(w[member] * x) / sum(w[member])
  })
  expect_identical(ens_g$date, rb$dates[!is.na(ens_hand)])
  expect_equal(ens_g$.pred_oos, ens_hand[!is.na(ens_hand)])
  # at least one Ensemble value comes from two members only
  expect_true(any(rowSums(expected) == 1 & !is.na(ens_hand)))

  # the guarded model's own band: the order statistic of its errors on the
  # dates it was not guarded (and the base band on all of them)
  nd <- max(g$nowcast_all_models$date)
  for (m in models) {
    e_all <- abs(rb$actual - rb$mat[, m])
    e_g   <- e_all; e_g[expected[, m]] <- NA
    for (cl in c(0.8, 0.9)) {
      r <- g$nowcast_all_models[g$nowcast_all_models$.model_desc == m & g$nowcast_all_models$conf_level == cl & g$nowcast_all_models$date == nd, ]
      b <- base$nowcast_all_models[base$nowcast_all_models$.model_desc == m & base$nowcast_all_models$conf_level == cl & base$nowcast_all_models$date == nd, ]
      expect_equal(r$.pred_upper - r$.pred, eg_half_width(e_g, cl), info = paste(m, cl))
      expect_equal(b$.pred_upper - b$.pred, eg_half_width(e_all, cl), info = paste(m, cl))
      expect_equal(r$.pred, b$.pred, info = m)          # the point predictions do not change
    }
  }

  # the prediction table: the Ensemble of a date is the combination of the
  # models not set aside at that date (stage "table" rows of `removed`)
  cl <- g$conf_level
  ng <- g$nowcast_all_models
  dates <- ng$date[ng$.model_desc == models[1] & ng$conf_level == cl]
  pm <- sapply(models, function(m) ng$.pred[ng$.model_desc == m & ng$conf_level == cl])
  now_rm <- removed[removed$stage == "table" & removed$set_aside, ]
  gn <- matrix(FALSE, length(dates), length(models))
  for (j in seq_len(nrow(now_rm))) gn[match(now_rm$date[j], dates), match(now_rm$.model_desc[j], models)] <- TRUE
  eg <- ng$.pred[ng$.model_desc == "Ensemble" & ng$conf_level == cl]
  expect_equal(eg, as.numeric(IMFNow:::.ensemble_rows(pm, w, "inverse_loss", gn)))
  # the guarded rows carry the prediction in the fitted units (first
  # differences here: the table is in levels, the lagged level added) and
  # the threshold of the full fitted range
  if (nrow(now_rm) > 0) {
    expect_equal(now_rm$threshold, rep(k * diff(range(y)), nrow(now_rm)))
    orig <- g$data_nowcast_orig
    for (j in seq_len(nrow(now_rm))) {
      l1 <- orig$gdp[match(now_rm$date[j], orig$date) - 1L]
      expect_equal(now_rm$.pred[j] + l1, unname(pm[match(now_rm$date[j], dates), now_rm$.model_desc[j]]))
    }
  }

  # the anchored record follows the guarded Ensemble record
  ae <- g$anchored$oos[g$anchored$oos$.model_desc == "Anchored_Ensemble", ]
  expect_true(all(is.na(ae$.pred_oos[is.na(ens_hand)])))

  # the output step exports the guarded predictions
  tmp <- withr::local_tempdir()
  out <- suppressWarnings(suppressMessages(
    outputNowcast(g, country_iso3 = "UGA", start_date = as.Date("2010-01-01"),
                  save_path = tmp, export_csv = TRUE, display_plots = FALSE, save_plots = FALSE)))
  expect_true(file.exists(file.path(tmp, "nowcast_guarded.csv")))
  expect_equal(nrow(read.csv(file.path(tmp, "nowcast_guarded.csv"))), nrow(removed))
  expect_true(all(c(models, "Ensemble") %in% out$oos_loss_table$model))
})

# =============================================================================
# 4. The guard and the median together, on the split path too
# =============================================================================

test_that("the guard works with the median combiner and on the split path", {
  skip_on_cran()
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  d <- make_eg_data(40)
  fits <- lapply(list(NULL, 0.05), function(k) {
    set.seed(42)
    suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = d, models_list = .default_models[EG_MODELS],
                   grid_levels = 3, cv_param = list(reps = 3), seed = 42, compute_shap = FALSE,
                   conf_method = "split", ensemble = "median", guard_k = k)))
  })
  base <- fits[[1]]; g <- fits[[2]]
  models <- base$all_results$wflow_id
  rb <- eg_record_matrix(base, models); rg <- eg_record_matrix(g, models)
  data_fit <- na.omit(base$data_nowcast)
  n_trn <- nrow(data_fit) - floor(nrow(data_fit) / 2)
  rng <- diff(range(data_fit$gdp[seq_len(n_trn)]))
  reached <- t(apply(rb$mat, 1, function(x) if (sum(is.finite(x)) < 3) rep(FALSE, 3) else abs(x - median(x)) > 0.05 * rng))
  expected <- reached; expected[rowSums(reached) * 2 >= rowSums(is.finite(rb$mat)), ] <- FALSE
  removed <- g$guard$removed[g$guard$removed$stage == "calibration", ]
  expect_identical(nrow(removed), sum(reached))
  expect_identical(sum(removed$set_aside), sum(expected))
  expect_true(all(is.na(rg$mat[expected])))
  expect_equal(rg$mat[!expected], rb$mat[!expected])
  ens_hand <- sapply(seq_len(nrow(rb$mat)), function(i) {
    member <- !expected[i, ]; x <- rb$mat[i, member]
    if (sum(member) < 2 || anyNA(x)) NA_real_ else median(x)
  })
  ens_g <- g$nowcast_oos[g$nowcast_oos$.model_desc == "Ensemble", ]
  expect_identical(ens_g$date, rb$dates[!is.na(ens_hand)])
  expect_equal(ens_g$.pred_oos, ens_hand[!is.na(ens_hand)])
  expect_identical(g$ensemble, "median")
})
