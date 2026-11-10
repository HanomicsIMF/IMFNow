# =============================================================================
# Tests for the shared top-K prediction pass in extract_all_results()
# =============================================================================
# The refactor fits each model's top-K hyperparameter configurations once per
# calibration window and derives the raw pseudo-population, the weighted
# within-model prediction, and (when the select_best() configuration is
# unambiguously identified) the best-config prediction from that single pass.
# These tests prove numerical equivalence with the former
# .within_model_predict() / .within_model_predict_all() arithmetic and count
# the actual model fits.
#
# Cubist is deliberately not used in the equality tests here (known,
# separately-tracked recomputation-reproducibility quirk); the deterministic
# engines glmnet (Elast) and kknn (KNN) are used instead.

# --- Legacy reference implementations ----------------------------------------
# Verbatim arithmetic of the pre-refactor helpers, kept here as ground truth.

legacy_within <- function(preds_mat, weights, n_test) {
  if (is.matrix(preds_mat)) {
    ok_cols <- !apply(is.na(preds_mat), 2, all)
    if (sum(ok_cols) == 0) return(rep(NA_real_, n_test))
    w <- weights[ok_cols]; w <- w / sum(w)
    as.numeric(preds_mat[, ok_cols, drop = FALSE] %*% w)
  } else {
    ok <- !is.na(preds_mat)
    if (sum(ok) == 0) return(NA_real_)
    w <- weights[ok]; w <- w / sum(w)
    sum(preds_mat[ok] * w)
  }
}

legacy_all <- function(preds_mat) {
  if (is.matrix(preds_mat)) {
    ok_cols <- !apply(is.na(preds_mat), 2, all)
    if (sum(ok_cols) == 0) return(NA_real_)
    as.numeric(preds_mat[, ok_cols, drop = FALSE])
  } else {
    ok <- !is.na(preds_mat)
    if (sum(ok) == 0) return(NA_real_)
    preds_mat[ok]
  }
}

# --- Helper: one shared minimal fit for the integration tests ----------------

.dedup_cache <- new.env(parent = emptyenv())

get_dedup_fit <- function() {
  if (is.null(.dedup_cache$fit)) {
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

    .dedup_cache$fit <- suppressWarnings(
      macroNowcast(
        formula      = gdp ~ .,
        data         = df,
        models_list  = .extended_models[c("Elast", "KNN")],
        grid_levels  = 5,
        cv_param     = list(reps = 5),
        compute_shap = FALSE,
        seed         = 42
      )
    )
  }
  .dedup_cache$fit
}

get_jk_result <- function() {
  if (is.null(.dedup_cache$jk)) {
    .dedup_cache$jk <- suppressWarnings(extract_all_results(get_dedup_fit()))
  }
  .dedup_cache$jk
}

# Per-model number of retained top-K configurations, matching the top-K rule
# in extract_all_results (top_k default 10).
dedup_k_per_model <- function(fit) {
  vapply(fit$table_all_ranked$data$wflow_id, function(mn) {
    res <- fit$all_results %>%
      workflowsets::extract_workflow_set_result(id = mn) %>%
      tune::collect_metrics() %>%
      dplyr::filter(.metric == fit$metric)
    min(10L, nrow(res))
  }, numeric(1))
}

# =============================================================================
# Test B: weighted within-model prediction equivalence (deterministic inputs)
# =============================================================================

test_that("shared combine matches legacy weighted calculation (matrix cases)", {
  w3 <- c(0.5, 0.3, 0.2)
  set.seed(7)
  m_ok      <- matrix(rnorm(12), nrow = 4,
                      dimnames = list(NULL, paste0("cfg", 1:3)))
  m_one_bad <- m_ok; m_one_bad[, 2] <- NA_real_
  m_two_bad <- m_ok; m_two_bad[, c(1, 3)] <- NA_real_  # single usable config
  m_part_na <- m_ok; m_part_na[2, 1] <- NA_real_       # partially failed rows
  m_all_bad <- matrix(NA_real_, nrow = 4, ncol = 3)

  for (m in list(m_ok, m_one_bad, m_two_bad, m_part_na, m_all_bad)) {
    got <- IMFNow:::.topk_combine(m, w3, nrow(m))
    expect_identical(got$weighted, legacy_within(m, w3, nrow(m)))
  }
})

test_that("shared combine matches legacy weighted calculation (vector cases)", {
  w3 <- c(0.5, 0.3, 0.2)
  v_ok      <- c(cfg1 = 1.5, cfg2 = -0.2, cfg3 = 0.7)
  v_one_bad <- c(cfg1 = 1.5, cfg2 = NA_real_, cfg3 = 0.7)
  v_two_bad <- c(cfg1 = NA_real_, cfg2 = NA_real_, cfg3 = 0.7)
  v_all_bad <- c(cfg1 = NA_real_, cfg2 = NA_real_, cfg3 = NA_real_)

  for (v in list(v_ok, v_one_bad, v_two_bad, v_all_bad)) {
    got <- IMFNow:::.topk_combine(v, w3, 1L)
    expect_identical(got$weighted, legacy_within(v, w3, 1L))
  }
})

# =============================================================================
# Test C: raw pseudo-population equivalence, including matrix orientation
# =============================================================================

test_that("shared combine matches legacy raw pseudo-population", {
  w3 <- c(0.5, 0.3, 0.2)
  set.seed(8)
  m_multi  <- matrix(rnorm(12), nrow = 4,
                     dimnames = list(NULL, paste0("cfg", 1:3)))
  m_failed <- m_multi; m_failed[, 2] <- NA_real_
  m_none   <- matrix(NA_real_, nrow = 4, ncol = 3)
  v_single <- c(cfg1 = 0.3, cfg2 = NA_real_, cfg3 = -1.1)  # one test row

  for (m in list(m_multi, m_failed, m_none)) {
    expect_identical(IMFNow:::.topk_combine(m, w3, nrow(m))$raw, legacy_all(m))
  }
  expect_identical(IMFNow:::.topk_combine(v_single, w3, 1L)$raw,
                   legacy_all(v_single))
})

test_that("split-path row extraction matches per-row legacy semantics", {
  set.seed(9)
  m <- matrix(rnorm(12), nrow = 4, dimnames = list(NULL, paste0("cfg", 1:3)))
  m[2, 1] <- NA_real_          # config fails for one row only
  m[, 3]  <- NA_real_          # config fails entirely
  m[4, ]  <- NA_real_          # all configs fail for one row

  for (rr in 1:4) {
    # Legacy behaviour: a fresh single-row fit yields the same values as row
    # rr of the block prediction for row-independent engines, then drops the
    # per-row NAs (NA_real_ when nothing survived).
    expect_identical(IMFNow:::.topk_row_preds(m, 4L, rr), legacy_all(m[rr, ]))
  }

  # Vector orientation: one configuration, several test rows
  v <- c(0.5, NA_real_, 1.25, -2)
  for (rr in 1:4) {
    got <- IMFNow:::.topk_row_preds(v, 4L, rr)
    expect_equal(unname(got), unname(legacy_all(v[rr])))
  }

  # Vector orientation: several configurations, one test row
  v1 <- c(cfg1 = 0.5, cfg2 = NA_real_, cfg3 = 1.25)
  expect_equal(unname(IMFNow:::.topk_row_preds(v1, 1L, 1L)),
               unname(legacy_all(v1)))
})

# =============================================================================
# Test A: top-K configurations are fitted only once per jackknife window
# =============================================================================

test_that("jackknife path fits each top-K configuration only once per window", {
  skip_on_cran()
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat")),
              "testthat::local_mocked_bindings unavailable (< 3.1.7)")
  fit <- get_dedup_fit()

  model_ids <- fit$table_all_ranked$data$wflow_id
  k_total   <- sum(dedup_k_per_model(fit))
  n_models  <- length(model_ids)
  n_obs_fit <- nrow(stats::na.omit(fit$data_nowcast))
  n_windows <- n_obs_fit - max(10, n_models + 2)

  counter  <- new.env(parent = emptyenv()); counter$n <- 0L
  real_fit <- parsnip::fit
  testthat::local_mocked_bindings(
    fit = function(object, ...) {
      counter$n <- counter$n + 1L
      real_fit(object, ...)
    },
    .package = "parsnip"
  )

  res <- suppressWarnings(
    extract_all_results(fit, model_names = model_ids,
                        conf_level = fit$conf_level, weights = TRUE)
  )

  skip_if(counter$n == 0L, "parsnip::fit could not be instrumented")

  # One initial refit per non-best model, K fits per model per window (the
  # best-config prediction is reused from the shared pass), and one final
  # full-sample top-K pass for the nowcast pseudo-population.
  expected_shared <- (n_models - 1) + n_windows * k_total + k_total
  # Allowance: a best-config fallback refit per model and window, in case
  # select_best()'s configuration cannot be matched among the shared columns.
  expect_lte(counter$n, expected_shared + n_windows * n_models)
  # The pre-refactor implementation ran two full top-K passes per window
  # (within-model weighted + raw pseudo-population) plus best-config refits;
  # any reintroduction of the duplicated pass breaks this bound.
  legacy_floor <- (n_models - 1) + n_windows * 2 * k_total + k_total
  expect_lt(counter$n, legacy_floor)

  expect_s3_class(res, "data.frame")
})

# =============================================================================
# Test E: split-conformal path fits each configuration once, not once per row
# =============================================================================

test_that("split path fits each top-K configuration once, not per calibration row", {
  skip_on_cran()
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat")),
              "testthat::local_mocked_bindings unavailable (< 3.1.7)")
  fit <- get_dedup_fit()

  model_ids <- fit$table_all_ranked$data$wflow_id
  k_total   <- sum(dedup_k_per_model(fit))
  n_models  <- length(model_ids)
  n_obs_fit <- nrow(stats::na.omit(fit$data_nowcast))
  n_cal     <- floor(n_obs_fit / 2)

  counter  <- new.env(parent = emptyenv()); counter$n <- 0L
  real_fit <- parsnip::fit
  testthat::local_mocked_bindings(
    fit = function(object, ...) {
      counter$n <- counter$n + 1L
      real_fit(object, ...)
    },
    .package = "parsnip"
  )

  # Default model_names keep row order aligned with get_jk_result() so the
  # conf_method invariance test below can compare columns directly.
  res_split <- suppressWarnings(
    extract_all_results(fit, conf_level = fit$conf_level, weights = TRUE,
                        conf_method = "split")
  )
  .dedup_cache$split <- res_split

  skip_if(counter$n == 0L, "parsnip::fit could not be instrumented")

  # One initial refit per non-best model, one shared calibration-block pass,
  # one full-sample pass, plus a best-config fallback allowance. Both engines
  # here (glmnet, kknn) are row-independent, so no per-row refits remain.
  expected_shared <- (n_models - 1) + k_total + k_total
  expect_lte(counter$n, expected_shared + n_models)
  # Legacy refitted the whole top-K set for every calibration row:
  expect_lt(counter$n, n_cal * k_total)

  expect_s3_class(res_split, "data.frame")
})

# =============================================================================
# Test D: jackknife output equivalence under deterministic engines
# =============================================================================

test_that("jackknife output is deterministic and matches the stored table", {
  skip_on_cran()
  fit  <- get_dedup_fit()
  res1 <- get_jk_result()
  res2 <- suppressWarnings(extract_all_results(fit))

  # Deterministic engines (glmnet, kknn): repeated calls must agree exactly
  expect_equal(res1, res2)

  # And they must reproduce the table macroNowcast() stored at fit time
  # (identical effective arguments)
  skip_if(is.null(fit$nowcast_all_models),
          "macroNowcast() did not store nowcast_all_models")
  expect_equal(as.data.frame(res1), as.data.frame(fit$nowcast_all_models),
               tolerance = 1e-8)
})

# =============================================================================
# Test F: both individual interval modes consume the shared predictions
# =============================================================================

test_that("individual_multiplicative modes share identical point predictions", {
  skip_on_cran()
  fit      <- get_dedup_fit()
  res_add  <- get_jk_result()
  res_mult <- suppressWarnings(
    extract_all_results(fit, individual_multiplicative = TRUE)
  )

  # Point forecasts and keys are invariant to the interval mode
  expect_equal(res_mult$.pred, res_add$.pred)
  expect_equal(res_mult$.model_desc, res_add$.model_desc)
  expect_equal(res_mult$date, res_add$date)
  expect_equal(res_mult$conf_level, res_add$conf_level)

  # Intervals stay ordered in both modes
  expect_true(all(res_add$.pred_lower <= res_add$.pred_upper, na.rm = TRUE))
  expect_true(all(res_mult$.pred_lower <= res_mult$.pred_upper, na.rm = TRUE))
})

test_that("point predictions are invariant to conf_method", {
  skip_on_cran()
  res_add   <- get_jk_result()
  res_split <- .dedup_cache$split
  skip_if(is.null(res_split), "split result not computed in this run")

  expect_equal(res_split$.pred, res_add$.pred)
  expect_equal(res_split$.model_desc, res_add$.model_desc)
  expect_equal(res_split$date, res_add$date)
})

# =============================================================================
# Test G: public output structure is unchanged
# =============================================================================

test_that("extract_all_results keeps the six-column public structure", {
  skip_on_cran()
  fit  <- get_dedup_fit()
  res1 <- get_jk_result()

  expect_identical(names(res1),
                   c(".model_desc", "date", ".pred",
                     ".pred_lower", ".pred_upper", "conf_level"))
  expect_setequal(unique(res1$conf_level), c(0.80, 0.90, 0.95, 0.99))

  # Every model and the Ensemble present at every confidence level
  for (cl in unique(res1$conf_level)) {
    descs <- unique(res1$.model_desc[res1$conf_level == cl])
    expect_true(all(fit$table_all_ranked$data$wflow_id %in% descs))
    expect_true("Ensemble" %in% descs)
  }
})
