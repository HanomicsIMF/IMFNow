# =============================================================================
# Tests for individual-model interval predictor consistency
# =============================================================================
# The interval step calibrates each individual model's prediction interval on the
# expanding-window errors of the same tune::select_best() configuration whose
# full-sample fit provides .pred, with per-model failure isolation and
# per-model score retention. These tests pin:
#   * per-model isolation inside a jackknife window (one model failing must
#     not NA the whole best-config vector);
#   * the score-center substitution (widths reproduce exactly from the
#     best-config score pools, not the top-K pools);
#   * per-model score counts (models may have different n_scores; a stable
#     model retains its score in windows where another model fails);
#   * Ensemble invariance (the ensemble pools still exclude exactly the
#     windows where any model's best-config prediction is missing, so the
#     Ensemble interval reproduces from the same all-finite windows);
#   * the <5-score policy (NA bounds at every level plus one warning naming
#     the model and its finite score count, no top-K fallback);
#   * the nonstationary-target invariant (widths equal twice the
#     transformed-scale conformity quantile after the level back-transform);
#   * confidence-level nesting and the finite-sample Inf rule;
#   * .pred invariance across conf_level rows;
#   * serial == multisession on a fixture that contains failure windows.
#
# Model choice for the fixtures (validated 2026-08-22): the stable control
# models are glmnet specs (Elast: penalty+mixture tuned; Ridge: mixture = 0,
# penalty tuned). glmnet is deterministic, has no optimizer failure modes on
# p > n, and was verified to return finite predictions on every expanding
# window of this exact fixture data. normalized_AR is deliberately NOT used:
# .ar_predict_impl() is not reliably finite on wide-xreg synthetic fixtures
# (auto.arima/CSS/forecast xreg interactions raise uncaught errors in most
# windows, which also NULL the shared top-K pass for the whole window), so AR
# is not a valid always-finite control. The per-model retention invariant is
# general and is exercised here with the Ridge control instead.
#
# The failing model is an RF spec with a FIXED block_size, so the rangerts
# moving-block bootstrap is deterministically infeasible whenever
# n_train < block_size: this reproduces the production failure mode
# (block.size > n_train) without randomness. All fixtures are fully seeded.

.pc_cache <- new.env(parent = emptyenv())

.pc_make_data <- function(n = 40, seed = 7, unit_root = FALSE) {
  set.seed(seed)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  noise <- as.data.frame(matrix(rnorm(n * 15), nrow = n))
  names(noise) <- sprintf("x%02d", seq_len(15))
  gdp <- if (unit_root) cumsum(rnorm(n, 0.5, 1)) else rnorm(n, 2, 1)
  df <- data.frame(
    date = dates,
    gdp  = gdp,
    cpi  = rnorm(n, 2, 0.3),
    ip   = rnorm(n, 50, 5),
    noise
  )
  df$gdp[n] <- NA
  df
}

.pc_rf_fixed_block <- function(block_size, trees = 200) {
  spec <- rand_forest_ts(mtry = tune::tune(), trees = trees,
                         block_size = block_size)
  parsnip::set_engine(parsnip::set_mode(spec, "regression"), "rangerts")
}

.pc_ridge <- function() {
  spec <- parsnip::linear_reg(penalty = tune::tune(), mixture = 0)
  parsnip::set_engine(parsnip::set_mode(spec, "regression"), "glmnet")
}

.pc_run_nowcast <- function(df, models) {
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  # Tuning/KPSS/resampling chatter is expected and voluminous here; the
  # interval-construction warnings under test are asserted separately on the
  # extract_all_results() calls below, which are NOT blanket-suppressed.
  suppressMessages(suppressWarnings(
    macroNowcast(
      formula           = gdp ~ .,
      data              = df,
      models_list       = models,
      grid_levels       = 5,
      cv_param          = list(reps = 5),
      compute_intervals = FALSE,
      compute_shap      = FALSE,
      seed              = 42
    )
  ))
}

# Fixture 1: Elast + Ridge (stable glmnet controls) + RF whose fixed
# block_size (15) makes every RF configuration infeasible on the first
# jackknife windows (n_train < 15) while Elast and Ridge stay finite there.
get_iso_fit <- function() {
  if (is.null(.pc_cache$iso_fit)) {
    .pc_cache$iso_df <- .pc_make_data(n = 40, seed = 7, unit_root = FALSE)
    models <- list(
      Elast = .default_models[["Elast"]],
      Ridge = .pc_ridge(),
      RF    = .pc_rf_fixed_block(15)
    )
    .pc_cache$iso_fit <- .pc_run_nowcast(.pc_cache$iso_df, models)
  }
  .pc_cache$iso_fit
}

get_iso_result <- function() {
  if (is.null(.pc_cache$iso_res)) {
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    # Capture (rather than blanket-suppress) warnings so unexpected ones
    # stay inspectable in .pc_cache$iso_warns; the healthy fixture must not
    # trigger the <5-score policy warning (asserted in the tests below).
    .pc_cache$iso_warns <- testthat::capture_warnings(
      .pc_cache$iso_res <- suppressMessages(
        extract_all_results(get_iso_fit())))
  }
  .pc_cache$iso_res
}

# --- Manual re-derivation helpers --------------------------------------------
# Rebuild the top-K / select_best metadata exactly as extract_all_results()
# does (same ranking, weights, and parameter rows), then rerun the jackknife
# windows through the same internal helper with the same seed. Every model
# fit re-seeds itself, so the reproduction is exact.

.pc_meta <- function(fit, top_k = 10L) {
  metric_select <- fit$metric
  model_names <- fit$all_results$wflow_id
  concordance_metrics <- c("ccc", "rsq")
  model_configs <- lapply(seq_along(model_names), function(ll) {
    mn <- model_names[ll]
    if (grepl("_AR$", mn)) return(NULL)
    res <- tryCatch(
      dplyr::filter(
        tune::collect_metrics(
          workflowsets::extract_workflow_set_result(fit$all_results, id = mn)),
        .metric == metric_select),
      error = function(e) NULL)
    if (is.null(res) || nrow(res) == 0) return(NULL)
    if (metric_select %in% concordance_metrics) {
      res <- dplyr::arrange(res, dplyr::desc(mean))
    } else {
      res <- dplyr::arrange(res, mean)
    }
    res <- utils::head(res, as.integer(top_k))
    if (metric_select %in% concordance_metrics) {
      w <- pmax(res$mean, 0)
    } else {
      w <- 1 / res$mean
    }
    if (sum(w, na.rm = TRUE) == 0 || any(!is.finite(w))) {
      w <- rep(1 / nrow(res), nrow(res))
    } else {
      w <- w / sum(w)
    }
    wflow <- tryCatch(workflowsets::extract_workflow(fit$all_results, mn),
                      error = function(e) NULL)
    params <- lapply(res$.config, function(cid) {
      tryCatch(
        dplyr::distinct(dplyr::select(
          dplyr::filter(res, .config == cid),
          -mean, -n, -std_err, -.metric, -.estimator, -.config)),
        error = function(e) NULL)
    })
    names(params) <- res$.config
    list(configs = res$.config, weights = w, workflow = wflow, params = params)
  })
  best_config_info <- lapply(seq_along(model_names), function(ll) {
    mn <- model_names[ll]
    if (grepl("_AR$", mn)) return(NULL)
    params <- tryCatch(
      tune::select_best(
        workflowsets::extract_workflow_set_result(fit$all_results, id = mn),
        metric = metric_select),
      error = function(e) NULL)
    wf <- if (!is.null(model_configs[[ll]]) &&
              !is.null(model_configs[[ll]]$workflow)) {
      NULL
    } else {
      tryCatch(workflowsets::extract_workflow(fit$all_results, mn),
               error = function(e) NULL)
    }
    list(config   = if (is.null(params)) NULL else params$.config,
         params   = params,
         workflow = wf)
  })
  list(model_names = model_names, model_configs = model_configs,
       best_config_info = best_config_info,
       target = as.character(fit$formula_nowcast)[[2]])
}

.pc_windows <- function(fit, meta) {
  data_fit <- stats::na.omit(fit$data_nowcast)
  min_train <- max(10, length(meta$model_names) + 2)
  idx <- (min_train + 1):nrow(data_fit)
  lapply(idx, function(tt)
    IMFNow:::.jk_window_predictions(
      tt, data_fit, meta$target, meta$model_names, meta$model_configs,
      meta$best_config_info, fit$seed, rng_kind = RNGkind()))
}

.pc_best_pools <- function(fit, meta, wins) {
  data_fit <- stats::na.omit(fit$data_nowcast)
  pools <- lapply(seq_along(meta$model_names), function(ll) {
    unlist(lapply(wins, function(w) {
      y <- data_fit[[meta$target]][w$tt]
      if (!is.na(w$best[ll])) abs(y - w$best[ll]) else NULL
    }))
  })
  names(pools) <- meta$model_names
  pools
}

.pc_conformal_q <- function(pool, cl) {
  n <- length(pool)
  k <- ceiling(cl * (n + 1))
  if (k > n) Inf else sort(pool)[k]
}

get_iso_manual <- function() {
  if (is.null(.pc_cache$iso_manual)) {
    fit <- get_iso_fit()
    meta <- .pc_meta(fit)
    wins <- .pc_windows(fit, meta)
    .pc_cache$iso_manual <- list(meta = meta, wins = wins,
                                 pools = .pc_best_pools(fit, meta, wins))
  }
  .pc_cache$iso_manual
}

conf_levels_all <- c(0.80, 0.90, 0.95, 0.99)

# =============================================================================
# Per-model failure isolation inside a jackknife window
# =============================================================================

test_that("one model's best-config failure yields NA for that model only", {
  skip_on_cran()
  m <- get_iso_manual()
  rf <- grep("_RF$", m$meta$model_names)
  rg <- grep("_Ridge$", m$meta$model_names)
  el <- grep("_Elast$", m$meta$model_names)

  # First window: n_train = 10 < block_size = 15, so every RF configuration
  # (and the best-config refit) fails; Elast and Ridge must survive.
  w1 <- m$wins[[1]]
  expect_true(is.na(w1$best[rf]))
  expect_false(is.na(w1$best[el]))
  expect_false(is.na(w1$best[rg]))

  # In that same window the stable controls' top-K (within) predictions are
  # finite too: the shared pass is intact, only RF's columns are NA.
  expect_false(is.na(w1$within[el]))
  expect_false(is.na(w1$within[rg]))
  expect_true(is.na(w1$within[rf]))

  # A later window (n_train >= 15) has all models finite.
  wL <- m$wins[[length(m$wins)]]
  expect_true(all(!is.na(wL$best)))
})

# =============================================================================
# Per-model score counts + stable-control retention in failure windows
# =============================================================================

test_that("score pools are model-specific; stable models retain failure-window scores", {
  skip_on_cran()
  m <- get_iso_manual()
  rf <- grep("_RF$", m$meta$model_names)
  rg <- grep("_Ridge$", m$meta$model_names)
  el <- grep("_Elast$", m$meta$model_names)
  n_win <- length(m$wins)

  # RF is infeasible while n_train < block_size = 15: the earliest windows
  # (n_train 10..14, plus possibly the n_train = 15 boundary depending on
  # the rangerts feasibility rule). The failures must be exactly the first
  # windows and nothing later.
  rf_failed <- vapply(m$wins, function(w) is.na(w$best[rf]), logical(1))
  n_fail <- sum(rf_failed)
  expect_gte(n_fail, 5)
  expect_lte(n_fail, 6)
  expect_equal(which(rf_failed), seq_len(n_fail))

  # The glmnet controls are finite in every window, including the RF-failure
  # ones: under the per-model pools they retain those scores (the old
  # cross-model gate discarded the window for all models whenever any
  # model's prediction was NA).
  expect_true(all(vapply(m$wins, function(w) !is.na(w$best[rg]), logical(1))))
  expect_true(all(vapply(m$wins, function(w) !is.na(w$best[el]), logical(1))))
  expect_equal(length(m$pools[[rg]]), n_win)
  expect_equal(length(m$pools[[el]]), n_win)
  expect_equal(length(m$pools[[rf]]), n_win - n_fail)
  expect_gt(length(m$pools[[rg]]), length(m$pools[[rf]]))
})

# =============================================================================
# Score-center consistency: intervals reproduce from best-config pools
# =============================================================================

test_that("individual intervals use best-config expanding-window errors", {
  skip_on_cran()
  res <- get_iso_result()
  m <- get_iso_manual()

  # The fixture genuinely discriminates the two predictors: the Elast top-K
  # weighted prediction differs from its best-config prediction.
  el <- grep("_Elast$", m$meta$model_names)
  dev <- vapply(m$wins, function(w) abs(w$within[el] - w$best[el]), numeric(1))
  expect_gt(max(dev, na.rm = TRUE), 1e-8)

  # The healthy fixture must not trigger the <5-score policy warning.
  expect_false(any(grepl("Fewer than 5 finite", .pc_cache$iso_warns)))

  for (ll in seq_along(m$meta$model_names)) {
    mn <- m$meta$model_names[ll]
    pool <- m$pools[[ll]]
    for (cl in conf_levels_all) {
      q <- .pc_conformal_q(pool, cl)
      rows <- res[res$.model_desc == mn & res$conf_level == cl, ]
      expect_gt(nrow(rows), 0)
      if (is.finite(q)) {
        expect_equal(rows$.pred_upper - rows$.pred_lower,
                     rep(2 * q, nrow(rows)), tolerance = 1e-6,
                     label = paste0(mn, " width at ", cl))
        # Centers are untouched full-sample best-config predictions, so the
        # bounds themselves must be .pred -/+ q.
        expect_equal(rows$.pred_lower, rows$.pred - q, tolerance = 1e-6,
                     label = paste0(mn, " lower at ", cl))
        expect_equal(rows$.pred_upper, rows$.pred + q, tolerance = 1e-6,
                     label = paste0(mn, " upper at ", cl))
      } else {
        expect_true(all(is.infinite(rows$.pred_upper - rows$.pred_lower)),
                    label = paste0(mn, " Inf width at ", cl))
      }
    }
  }
})

# =============================================================================
# Ensemble invariance under per-model isolation
# =============================================================================

test_that("Ensemble intervals reproduce from the all-finite-window pools", {
  skip_on_cran()
  res <- get_iso_result()
  fit <- get_iso_fit()
  m <- get_iso_manual()
  data_fit <- stats::na.omit(fit$data_nowcast)
  target <- m$meta$target
  conf_level_primary <- 0.9
  alpha0 <- 1 - conf_level_primary
  floor_ <- sd(data_fit[[target]], na.rm = TRUE) * 0.01

  # The ensemble multiplicative pool: only windows where EVERY model's
  # best-config prediction is finite contribute. Under the old shared
  # tryCatch a failure made the whole vector NA, excluding the window; the
  # per-model isolation leaves partial NA vectors, and all(!is.na(...))
  # excludes exactly the same windows -- which is what this reproduction
  # asserts end-to-end against the package output.
  mult_lo <- numeric(0); mult_up <- numeric(0)
  for (w in m$wins) {
    y <- data_fit[[target]][w$tt]
    cloud <- unlist(w$by_model)
    cloud <- cloud[!is.na(cloud)]
    if (length(cloud) >= 3 && all(!is.na(w$best))) {
      ctr  <- stats::median(cloud)
      h_lo <- max(ctr - stats::quantile(cloud, alpha0 / 2), floor_)
      h_up <- max(stats::quantile(cloud, 1 - alpha0 / 2) - ctr, floor_)
      if (y <= ctr) {
        mult_lo <- c(mult_lo, (ctr - y) / h_lo); mult_up <- c(mult_up, 0)
      } else {
        mult_lo <- c(mult_lo, 0); mult_up <- c(mult_up, (y - ctr) / h_up)
      }
    }
  }
  n_mult <- length(mult_lo)
  n_all_finite <- sum(vapply(m$wins, function(w) all(!is.na(w$best)),
                             logical(1)))
  expect_gte(n_mult, 5)                    # multiplicative path is active
  expect_equal(n_mult, n_all_finite)       # exactly the failure windows drop

  new_raw <- lapply(seq_along(m$meta$model_names), function(ll)
    IMFNow:::.topk_predictions_impl(ll, data_fit, fit$data_nowcast,
                                    m$meta$model_names, m$meta$model_configs,
                                    m$meta$best_config_info, target,
                                    fit$seed)$raw)
  new_all <- unlist(new_raw)
  new_all <- new_all[!is.na(new_all)]
  expect_gte(length(new_all), 3)

  g_sorted <- sort(pmax(mult_lo, mult_up))
  for (cl in conf_levels_all) {
    k <- ceiling(cl * (n_mult + 1))
    gam <- if (k > n_mult) Inf else g_sorted[k]
    a <- 1 - cl
    ctr_n  <- stats::median(new_all)
    h_lo_n <- max(ctr_n - stats::quantile(new_all, a / 2), floor_)
    h_up_n <- max(stats::quantile(new_all, 1 - a / 2) - ctr_n, floor_)
    ens <- res[res$.model_desc == "Ensemble" & res$conf_level == cl, ]
    expect_gt(nrow(ens), 0)
    if (is.finite(gam)) {
      expect_equal(ens$.pred_upper - ens$.pred_lower,
                   rep(gam * (h_lo_n + h_up_n), nrow(ens)),
                   tolerance = 1e-6, label = paste0("Ensemble width at ", cl))
    } else {
      expect_true(all(is.infinite(ens$.pred_upper - ens$.pred_lower)))
    }
  }
})

# =============================================================================
# Confidence-level nesting, Inf rule, and .pred invariance across levels
# =============================================================================

test_that("widths are monotone in conf_level with Inf at 0.99, .pred stable", {
  skip_on_cran()
  res <- get_iso_result()
  for (mn in unique(res$.model_desc)) {
    widths <- vapply(conf_levels_all, function(cl) {
      rows <- res[res$.model_desc == mn & res$conf_level == cl, ]
      mean(rows$.pred_upper - rows$.pred_lower)
    }, numeric(1))
    expect_true(all(diff(widths) >= 0 | is.infinite(widths[-1])),
                label = paste0(mn, " monotone widths"))
    # Far fewer than 99 scores in this fixture: 99% bounds must be infinite.
    expect_true(is.infinite(widths[length(widths)]),
                label = paste0(mn, " Inf at 0.99"))

    preds <- lapply(conf_levels_all, function(cl)
      res$.pred[res$.model_desc == mn & res$conf_level == cl])
    for (jj in 2:length(preds)) {
      expect_equal(preds[[jj]], preds[[1]],
                   label = paste0(mn, " .pred stable across conf_level"))
    }
  }
})

# =============================================================================
# Serial == multisession on a fixture that contains failure windows
# =============================================================================

test_that("multisession equals sequential with per-model failure isolation", {
  skip_on_cran()
  skip_if(future::availableCores() < 2,
          "needs at least 2 cores for multisession")
  fit <- get_iso_fit()
  res_seq <- get_iso_result()

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = 2)
  res_ms <- suppressMessages(suppressWarnings(extract_all_results(fit)))
  future::plan(future::sequential)

  expect_equal(res_ms, res_seq, tolerance = 1e-12)
})

# =============================================================================
# <5-score policy: NA bounds at every level + one warning with the count
# =============================================================================

test_that("a model with <5 best-config scores gets NA bounds and one warning", {
  skip_on_cran()
  df <- .pc_make_data(n = 40, seed = 7, unit_root = FALSE)
  models <- list(
    Elast = .default_models[["Elast"]],
    RF    = .pc_rf_fixed_block(35)   # feasible only on the last few windows
  )
  fit <- .pc_run_nowcast(df, models)

  meta <- .pc_meta(fit)
  wins <- .pc_windows(fit, meta)
  pools <- .pc_best_pools(fit, meta, wins)
  rf <- grep("_RF$", meta$model_names)
  el <- grep("_Elast$", meta$model_names)
  n_rf <- length(pools[[rf]])
  expect_lt(n_rf, 5)
  expect_gte(length(pools[[el]]), 5)

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  warns <- testthat::capture_warnings(
    res <- suppressMessages(extract_all_results(fit)))

  # Warn once per call, naming the model and its finite score count.
  policy_warns <- grep("Fewer than 5 finite best-configuration", warns,
                       value = TRUE)
  expect_length(policy_warns, 1)
  expect_match(policy_warns,
               paste0("normalized_RF \\(", n_rf, "\\)"))

  rf_rows <- res[res$.model_desc == meta$model_names[rf], ]
  expect_true(all(is.na(rf_rows$.pred_lower)))
  expect_true(all(is.na(rf_rows$.pred_upper)))
  expect_true(all(is.finite(rf_rows$.pred)))

  el_rows <- res[res$.model_desc == meta$model_names[el], ]
  expect_true(all(!is.na(el_rows$.pred_lower)))
  expect_true(all(!is.na(el_rows$.pred_upper)))
})

# =============================================================================
# Nonstationary target: same invariant on the transformed scale,
# width preserved through the level back-transform
# =============================================================================

test_that("nonstat targets keep the invariant and preserve width", {
  skip_on_cran()
  df <- .pc_make_data(n = 40, seed = 11, unit_root = TRUE)
  models <- list(
    Elast = .default_models[["Elast"]],
    Ridge = .pc_ridge()
  )
  fit <- .pc_run_nowcast(df, models)

  # Only the target required differencing in this fixture: the predictors
  # are stationary by construction and must be passed through unchanged
  # (the first row is dropped by the differencing of the target).
  expect_equal(fit$nonstat_depvar, 1)
  expect_equal(fit$data_nowcast$cpi, df$cpi[-1])
  expect_equal(fit$data_nowcast$ip,  df$ip[-1])

  meta <- .pc_meta(fit)
  wins <- .pc_windows(fit, meta)
  pools <- .pc_best_pools(fit, meta, wins)

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  res <- suppressMessages(suppressWarnings(extract_all_results(fit)))

  for (ll in seq_along(meta$model_names)) {
    mn <- meta$model_names[ll]
    for (cl in conf_levels_all) {
      q <- .pc_conformal_q(pools[[ll]], cl)
      rows <- res[res$.model_desc == mn & res$conf_level == cl, ]
      expect_gt(nrow(rows), 0)
      if (is.finite(q)) {
        # Width is set on the transformed (differenced) scale and preserved
        # exactly by the lagged-level back-transform; the interval stays
        # symmetric around the back-transformed center.
        expect_equal(rows$.pred_upper - rows$.pred_lower,
                     rep(2 * q, nrow(rows)), tolerance = 1e-6,
                     label = paste0(mn, " nonstat width at ", cl))
        expect_equal(rows$.pred_upper - rows$.pred,
                     rows$.pred - rows$.pred_lower, tolerance = 1e-6,
                     label = paste0(mn, " nonstat symmetry at ", cl))
      } else {
        expect_true(all(is.infinite(rows$.pred_upper - rows$.pred_lower)))
      }
    }
  }
})
