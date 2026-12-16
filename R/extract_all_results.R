#' Combine top-K configuration predictions into raw and weighted forms
#'
#' Given the fit results of one model's top-K hyperparameter configurations on
#' a single train/test window (the object returned by `sapply()` over the
#' configs: an n_test x K matrix, or a vector when either dimension is 1),
#' derive both quantities the conformal calibration needs, preserving exactly
#' the semantics of the former `.within_model_predict()` /
#' `.within_model_predict_all()` pair in [extract_all_results()]:
#'
#' * `raw` -- the config-level predictions (pseudo-population): failed
#'   (all-NA) configurations dropped, remaining columns flattened
#'   column-major; `NA_real_` when no configuration succeeded.
#' * `weighted` -- the within-model ensemble: the same surviving
#'   configurations averaged with their renormalized weights;
#'   `rep(NA_real_, n_test)` (matrix case) or `NA_real_` (vector case) when
#'   no configuration succeeded.
#'
#' @param preds_mat Matrix or vector of configuration predictions as returned
#'   by `sapply()` over the top-K configs.
#' @param weights Numeric vector of within-model configuration weights,
#'   aligned with the columns of `preds_mat`.
#' @param n_test Number of rows in the test data.
#' @return List with elements `raw` and `weighted`.
#' @keywords internal
#' @noRd
.topk_combine <- function(preds_mat, weights, n_test) {
  if (is.matrix(preds_mat)) {
    ok_cols <- !apply(is.na(preds_mat), 2, all)
    if (sum(ok_cols) == 0) {
      return(list(raw = NA_real_, weighted = rep(NA_real_, n_test)))
    }
    w <- weights[ok_cols]; w <- w / sum(w)
    list(raw      = as.numeric(preds_mat[, ok_cols, drop = FALSE]),
         weighted = as.numeric(preds_mat[, ok_cols, drop = FALSE] %*% w))
  } else {
    ok <- !is.na(preds_mat)
    if (sum(ok) == 0) {
      return(list(raw = NA_real_, weighted = NA_real_))
    }
    w <- weights[ok]; w <- w / sum(w)
    list(raw = preds_mat[ok], weighted = sum(preds_mat[ok] * w))
  }
}

#' Extract one calibration row from a block of top-K configuration predictions
#'
#' Returns the configuration-level predictions for test row `rr` with exactly
#' the semantics the former per-row `.within_model_predict_all()` call had on
#' a single-row test set: per-row NA predictions dropped, `NA_real_` when no
#' configuration produced a value for that row. Valid only for engines whose
#' predictions are computed independently for each new-data row.
#'
#' @param preds_mat Matrix or vector of configuration predictions for the full
#'   test block as returned by `sapply()` over the top-K configs.
#' @param n_test Number of rows in the test block.
#' @param rr Row index to extract.
#' @return Numeric vector of the surviving configuration predictions for row
#'   `rr`, or `NA_real_` when none survived.
#' @keywords internal
#' @noRd
.topk_row_preds <- function(preds_mat, n_test, rr) {
  pm <- if (is.matrix(preds_mat)) preds_mat else matrix(preds_mat, nrow = n_test)
  p  <- pm[rr, ]
  ok <- !is.na(p)
  if (sum(ok) == 0) return(NA_real_)
  p[ok]
}

#' Extract the exogenous-regressor matrix from a data frame (internal)
#'
#' All columns except `date` and the target variable, as a matrix; `NULL`
#' when there are no exogenous columns.
#' @keywords internal
#' @noRd
.extract_xreg_impl <- function(df, target_variable) {
  xreg_cols <- setdiff(names(df), c("date", target_variable))
  if (length(xreg_cols) > 0) as.matrix(df[, xreg_cols, drop = FALSE]) else NULL
}

#' Fit ARIMAX with fallback to univariate ARIMA (internal)
#'
#' Verbatim port of the former `.ar_predict()` closure in
#' [extract_all_results()], with the target variable passed explicitly so the
#' function can run on parallel workers without capturing the calling frame.
#' @keywords internal
#' @noRd
.ar_predict_impl <- function(train_data, test_data, target_variable) {
  # Regressors: the columns that vary and are not collinear over the training
  # rows (see .xreg_cols_keep()); the same columns for the test rows.
  xreg_train <- .extract_xreg_impl(train_data, target_variable)
  keep       <- .xreg_cols_keep(xreg_train)
  xreg_train <- if (length(keep)) xreg_train[, keep, drop = FALSE] else NULL
  xreg_test  <- if (length(keep)) .extract_xreg_impl(test_data, target_variable)[, keep, drop = FALSE] else NULL
  y <- train_data[[target_variable]]
  h <- nrow(test_data)
  # ARIMAX order; univariate order when the ARIMAX search fails
  fit_auto <- NULL
  if (!is.null(xreg_train)) {
    fit_auto <- tryCatch(
      forecast::auto.arima(y, xreg = xreg_train, seasonal = FALSE, D = 0, ic = "bic"),
      error = function(e) NULL)
  }
  has_xreg <- !is.null(fit_auto) && !is.null(fit_auto$xreg)
  if (is.null(fit_auto)) fit_auto <- forecast::auto.arima(y, seasonal = FALSE, D = 0, ic = "bic")
  ar_ord <- forecast::arimaorder(fit_auto)
  # forecast::Arima() (not stats::arima()) so that the regressor matrix is
  # stored in the fitted object. The univariate fallback is a call without
  # the `xreg` argument: `xreg = <variable holding NULL>` stores no matrix,
  # and forecast() then evaluates the call's `xreg` expression in its own
  # frame, which fails ("object 'xr_train' not found"). That is how the
  # fallback silently returned NA for every window whose ARIMAX search
  # failed, up to 0.0.8.0.
  fit <- NULL
  if (has_xreg) {
    fit <- tryCatch(forecast::Arima(y, order = ar_ord, xreg = xreg_train, method = "CSS"),
                    error = function(e) NULL)
  }
  if (is.null(fit)) {
    fit <- forecast::Arima(y, order = ar_ord, method = "CSS")
    xreg_test <- NULL
  }
  as.numeric(forecast::forecast(fit, h = h, xreg = xreg_test)$mean)
}

#' Fit one model configuration and predict (internal)
#'
#' Verbatim port of the former `.fit_predict_config()` closure: the model's
#' cached metadata entry (workflow object and per-config parameter rows,
#' resolved once in `model_configs`) is passed directly. `NULL` metadata makes
#' the call error, which the per-config `tryCatch` at the call site turns into
#' NA predictions exactly as before.
#' @keywords internal
#' @noRd
.fit_predict_config_impl <- function(cfg, config_id, train_data, test_data, seed) {
  params <- cfg$params[[config_id]]
  if (is.null(cfg$workflow) || is.null(params)) {
    stop("tuning metadata unavailable for config ", config_id)
  }
  set.seed(seed)
  ft <- cfg$workflow %>%
    tune::finalize_workflow(params) %>%
    parsnip::fit(train_data)
  predict(ft, new_data = test_data)$.pred
}

#' Fit the tune::select_best() configuration of one model and predict (internal)
#'
#' Performs the same fit the former `.best_config_predict()` closure did, but
#' from metadata resolved once per model (`best_config_info`: the
#' `tune::select_best()` parameter row, plus the workflow object for models
#' without cached top-K metadata) instead of re-running `select_best()` and
#' `extract_workflow()` on every call. `select_best()` is deterministic on the
#' stored tuning results, so the fit is identical; a `select_best()` or
#' workflow-extraction failure is stored as NULL and re-raised here, giving
#' the surrounding `tryCatch` the same NA outcome as the original in-call
#' failure.
#' @keywords internal
#' @noRd
.best_config_fit_impl <- function(ll, train_data, test_data, model_names,
                                  model_configs, best_config_info,
                                  target_variable, seed) {
  mn <- model_names[ll]
  if (grepl("_AR$", mn)) {
    return(.ar_predict_impl(train_data, test_data, target_variable))
  }
  info <- best_config_info[[ll]]
  wf <- if (!is.null(model_configs[[ll]]) &&
            !is.null(model_configs[[ll]]$workflow)) {
    model_configs[[ll]]$workflow
  } else {
    info$workflow
  }
  if (is.null(info$params) || is.null(wf)) {
    stop("best-configuration metadata unavailable for model ", mn)
  }
  set.seed(seed)
  ft <- wf %>%
    tune::finalize_workflow(info$params) %>%
    parsnip::fit(train_data)
  predict(ft, new_data = test_data)$.pred
}

#' Shared top-K prediction pass for one model on one window (internal)
#'
#' Package-level implementation of the former `.topk_predictions()` closure,
#' with all metadata passed explicitly so it can run on parallel workers
#' without capturing (and serializing) the calling frame. Fits the top-K
#' configurations of one model ONCE on `train_data`, predicts `test_data`,
#' and derives every quantity the calibration loops need from that single
#' pass. Returns a list with:
#'   raw          -- config-level predictions (the pseudo-population for
#'                   multiplicative calibration, following Agarwal et al.,
#'                   2025)
#'   weighted     -- weighted within-model ensemble prediction
#'   best         -- prediction of the tune::select_best() configuration when
#'                   its exact .config id is among the fitted top-K columns
#'                   and produced no NA predictions; NULL otherwise, in which
#'                   case callers fall back to the best-config refit
#'   config_preds -- the unfiltered per-config fit results (matrix or vector
#'                   as returned by sapply), used for per-row extraction on
#'                   the split-conformal path
#' @keywords internal
#' @noRd
.topk_predictions_impl <- function(ll, train_data, test_data, model_names,
                                   model_configs, best_config_info,
                                   target_variable, seed) {
  mn <- model_names[ll]
  if (grepl("_AR$", mn)) {
    p <- .ar_predict_impl(train_data, test_data, target_variable)
    return(list(raw = p, weighted = p, best = p, config_preds = NULL))
  }
  cfg <- model_configs[[ll]]
  if (is.null(cfg) || length(cfg$configs) == 0) {
    # Fallback: single best config (this is also exactly the fit the
    # best-config path performs, so best can be shared too)
    p <- .best_config_fit_impl(ll, train_data, test_data, model_names,
                               model_configs, best_config_info,
                               target_variable, seed)
    return(list(raw = p, weighted = p, best = p, config_preds = NULL))
  }
  preds_mat <- sapply(cfg$configs, function(cid)
    tryCatch(.fit_predict_config_impl(cfg, cid, train_data, test_data, seed),
             error = function(e) rep(NA_real_, nrow(test_data))))
  combined <- .topk_combine(preds_mat, cfg$weights, nrow(test_data))

  best <- NULL
  best_id <- if (is.null(best_config_info[[ll]])) NULL else
    best_config_info[[ll]]$config
  best_idx <- if (is.null(best_id)) NA_integer_ else match(best_id, cfg$configs)
  if (!is.na(best_idx)) {
    pm <- if (is.matrix(preds_mat)) preds_mat else
      matrix(preds_mat, nrow = nrow(test_data))
    bp <- pm[, best_idx]
    if (!anyNA(bp)) best <- as.numeric(bp)
  }

  list(raw = combined$raw, weighted = combined$weighted,
       best = best, config_preds = preds_mat)
}

#' Set the RNG kind from a captured RNGkind() specification (internal)
#'
#' Applies a kind specification of the form returned by `RNGkind()`
#' (kind, normal.kind and -- on R >= 3.6 -- sample.kind).
#' @keywords internal
#' @noRd
.set_rng_kind <- function(kind_spec) {
  kind_spec <- as.character(kind_spec)
  if (length(kind_spec) >= 3) {
    RNGkind(kind = kind_spec[1], normal.kind = kind_spec[2],
            sample.kind = kind_spec[3])
  } else if (length(kind_spec) == 2) {
    RNGkind(kind = kind_spec[1], normal.kind = kind_spec[2])
  } else if (length(kind_spec) == 1) {
    RNGkind(kind = kind_spec[1])
  }
  invisible(NULL)
}

#' Evaluate code under the caller's RNG kind, restoring the prior state (internal)
#'
#' `set.seed(seed, kind = NULL)` seeds whichever RNG kind is currently
#' active, and `future.seed = TRUE` installs an L'Ecuyer-CMRG generator in a
#' worker before each element. The per-fit `set.seed(seed)` calls inside a
#' jackknife window therefore seed a different stream in a multisession
#' worker than in the calling session unless the caller's RNG kind is
#' adopted first. This helper temporarily switches to `rng_kind` (a
#' specification captured with `RNGkind()` in the calling session), runs
#' `code`, and restores the previous RNG state on exit -- including on error
#' -- by reassigning the saved `.Random.seed` vector, which per the
#' documented `.Random.seed` contract encodes both the kind and the stream
#' position (with a kind-only fallback when no `.Random.seed` existed).
#' When the active kind already equals `rng_kind` -- always true in the
#' calling session itself -- nothing is touched, so the sequential path is
#' byte-identical to the previous behaviour.
#' @keywords internal
#' @noRd
.with_rng_kind <- function(rng_kind, code) {
  if (!is.null(rng_kind) &&
      !identical(as.character(RNGkind()), as.character(rng_kind))) {
    prev_seed <- if (exists(".Random.seed", envir = globalenv(),
                            inherits = FALSE)) {
      get(".Random.seed", envir = globalenv())
    } else NULL
    prev_kind <- RNGkind()
    on.exit({
      if (!is.null(prev_seed)) {
        assign(".Random.seed", prev_seed, envir = globalenv())
      } else {
        .set_rng_kind(prev_kind)
      }
    }, add = TRUE)
    .set_rng_kind(rng_kind)
  }
  code
}

#' Compute one complete jackknife calibration window (internal)
#'
#' The parallel unit of the jackknife path in [extract_all_results()]: given
#' the window index `tt`, builds the expanding training sample
#' `data_fit[1:(tt-1), ]` and the held-out observation `data_fit[tt, ]`, runs
#' the shared top-K pass for every model, and derives the within-model
#' ensemble predictions, the best-config predictions (with the original
#' refit fallback), and the config-level pseudo-population. An uncaught
#' error in the shared pass yields all-NA `within` and all-NULL `by_model`
#' for this window; best-config errors are caught per model, so a failing
#' refit yields NA in `best` for that model only while every other model's
#' prediction survives. Score accumulation stays in the calling session so the conformity
#' vectors are assembled in chronological window order regardless of how
#' windows were executed.
#'
#' `rng_kind` is the calling session's `RNGkind()` specification: the window
#' body runs under that RNG kind (see [.with_rng_kind()]) so the per-fit
#' `set.seed(seed)` calls seed exactly the stream they seed in serial
#' execution, even inside a `future.seed = TRUE` worker where the active
#' generator would otherwise be L'Ecuyer-CMRG; the worker's previous RNG
#' state is restored afterwards. `NULL` skips the adoption.
#' @return List with elements `tt`, `within`, `best`, `by_model`.
#' @keywords internal
#' @noRd
.jk_window_predictions <- function(tt, data_fit, target_variable, model_names,
                                   model_configs, best_config_info, seed,
                                   rng_kind = NULL) {
  .with_rng_kind(rng_kind, {
    jk_train <- data_fit[seq_len(tt - 1), ]
    jk_test  <- data_fit[tt, , drop = FALSE]

    # Every failed refit of this window, one row per model and stage, for
    # the "failed_fits" attribute of extract_all_results() and the
    # diagnostics of macroNowcast(). Until 0.0.8.0 the failures were caught
    # and turned into NA without a trace.
    errs <- list()
    note_error <- function(model, stage, e) {
      errs[[length(errs) + 1L]] <<- data.frame(.model_desc = model, stage = stage,
                                                message = conditionMessage(e),
                                                stringsAsFactors = FALSE)
    }

    # Fit each model's top-K configurations once for this window; the shared
    # fits provide the within-model ensemble (weighted), the config-level
    # pseudo-population (raw), and, where the select_best() configuration is
    # unambiguously identified, the best-config prediction. Errors are caught
    # per model: one model's failing refit costs that model's quantities
    # only, not the other models' pools for the window (until 0.0.8.0 a
    # single tryCatch around all models emptied every model's pools).
    jk_shared <- lapply(seq_along(model_names), function(ll) {
      tryCatch(
        .topk_predictions_impl(ll, jk_train, jk_test, model_names,
                               model_configs, best_config_info,
                               target_variable, seed),
        error = function(e) { note_error(model_names[ll], "top-k refit", e); NULL })
    })

    # Within-model ensemble predictions (for per-model conformity scores)
    jk_within <- vapply(jk_shared, function(x)
      if (is.null(x) || is.null(x$weighted)) NA_real_ else as.numeric(x$weighted)[1], numeric(1))

    # Best-config predictions (for the outer ensemble conformity scores and
    # the per-model conformity scores); models whose select_best()
    # configuration could not be reused fall back to the original refit.
    # Errors are caught per model, so one model's failing refit yields NA for
    # that model only and every other model's prediction survives. The
    # ensemble score gates test all(!is.na(jk_best)), so a window with any
    # failure is excluded from the ensemble pools.
    jk_best <- vapply(seq_along(model_names), function(ll) {
      tryCatch({
        b <- if (is.null(jk_shared[[ll]])) NULL else jk_shared[[ll]]$best
        if (is.null(b)) {
          b <- .best_config_fit_impl(ll, jk_train, jk_test, model_names,
                                     model_configs, best_config_info,
                                     target_variable, seed)
        }
        as.numeric(b)[1]
      }, error = function(e) { note_error(model_names[ll], "best-configuration refit", e); NA_real_ })
    }, numeric(1))

    # Per-model config-level predictions at this cal point
    jk_by_model <- lapply(jk_shared, function(x) if (is.null(x)) NULL else x$raw)

    list(tt = tt, within = jk_within, best = jk_best, by_model = jk_by_model,
         errors = if (length(errs)) do.call(rbind, errs) else NULL)
  })
}

#' Assemble the out-of-sample prediction table of the calibration windows (internal)
#'
#' Long table of the expanding-window (jackknife) or calibration-block (split)
#' predictions produced for the conformity scores: one row per calibration
#' date and model, plus an `"Ensemble"` row for every date at which all
#' models' best-configuration predictions are finite (the same gate the
#' ensemble conformity scores use). These are genuine out-of-sample
#' predictions -- each model is refitted on data strictly before the date --
#' and are the loss inputs that [outputNowcast()] uses for the Model
#' Confidence Set. Values are in the units the models were fitted in (first
#' differences when the target was differenced); squared errors are identical
#' in levels because every model adds the same lagged level.
#'
#' @param dates Date vector of the calibration points.
#' @param best_mat Numeric matrix, `length(dates)` x `length(model_names)`,
#'   of best-configuration predictions (NA where a fit failed).
#' @param actual Numeric vector of realised target values at `dates`.
#' @param model_names Character vector of model ids (column order of `best_mat`).
#' @param cal_wts Numeric ensemble weights aligned with `model_names`.
#' @param window_n Integer vector: number of training observations behind each
#'   calibration point.
#' @param ensemble The combiner, `"inverse_loss"` or `"median"` (see
#'   [.ensemble_rows()]).
#' @param guarded Logical matrix of the shape of `best_mat`: the predictions
#'   the plausibility guard set aside, and the columns of the models the
#'   cross-validation guard dropped (not members of the Ensemble); NULL for
#'   none.
#' @param min_members The floor on the Ensemble's membership (see
#'   [.ensemble_rows()]); NULL for the every-member rule.
#' @param suite Logical vector over `model_names`: the models of the suite
#'   (those the cross-validation guard kept), whose missing predictions are
#'   listed in the attribute "members_missing".
#' @return Data frame with columns `date`, `.model_desc`, `.pred_oos`,
#'   `actual`, `window_n`, `n_members` (the Ensemble's members at the date on
#'   its rows, `NA` on the models' rows); zero rows when nothing was
#'   calibrated. The attribute "members_missing" lists the dates where the
#'   Ensemble lacked a member of the suite (`date`, `n_members`, `missing`,
#'   the models' names separated by "; ").
#' @keywords internal
#' @noRd
.oos_prediction_table <- function(dates, best_mat, actual, model_names,
                                  cal_wts, window_n, ensemble = "inverse_loss",
                                  guarded = NULL, min_members = NULL,
                                  suite = rep(TRUE, length(model_names))) {
  empty <- data.frame(date = as.Date(character(0)),
                      .model_desc = character(0), .pred_oos = numeric(0),
                      actual = numeric(0), window_n = integer(0), n_members = integer(0),
                      stringsAsFactors = FALSE)
  missing_empty <- data.frame(date = as.Date(character(0)), n_members = integer(0),
                              missing = character(0), stringsAsFactors = FALSE)
  if (length(dates) == 0L) { attr(empty, "members_missing") <- missing_empty; return(empty) }
  best_mat <- matrix(best_mat, nrow = length(dates))
  if (is.null(guarded)) guarded <- matrix(FALSE, nrow(best_mat), ncol(best_mat))
  out <- lapply(seq_along(model_names), function(ll) {
    data.frame(date = dates, .model_desc = model_names[ll],
               .pred_oos = as.numeric(best_mat[, ll]), actual = actual,
               window_n = as.integer(window_n), n_members = NA_integer_, stringsAsFactors = FALSE)
  })
  ens_all  <- .ensemble_rows(best_mat, cal_wts, ensemble, guarded, min_members)
  n_mem    <- attr(ens_all, "n_members")
  complete <- !is.na(ens_all)
  if (any(complete)) {
    ens <- as.numeric(ens_all[complete])
    out[[length(out) + 1L]] <- data.frame(
      date = dates[complete], .model_desc = "Ensemble", .pred_oos = ens,
      actual = actual[complete], window_n = as.integer(window_n[complete]),
      n_members = as.integer(n_mem[complete]), stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  # the dates where a member of the suite is missing from the Ensemble (its
  # prediction NA, or set aside by the per-date guard), Ensemble or not
  member <- is.finite(best_mat) & !guarded
  lacking <- which(rowSums(!member[, suite, drop = FALSE]) > 0L)
  missing <- if (length(lacking)) data.frame(
    date = dates[lacking], n_members = as.integer(n_mem[lacking]),
    missing = vapply(lacking, function(i) paste(model_names[suite & !member[i, ]], collapse = "; "), character(1)),
    stringsAsFactors = FALSE) else missing_empty
  rownames(missing) <- NULL
  attr(res, "members_missing") <- missing
  res
}

#' Extract all results from a nowcasting fit
#'
#' This function extracts the best model results from a given nowcasting fit, calibrates the
#' models, and creates an ensemble forecast. It allows for the selection of specific metrics
#' for evaluation.
#'
#' @param nowcast_fit A list containing the results of the nowcasting fit, including model results
#' and the dataset used for nowcasting.
#' @param model_names A character vector of model names to be evaluated. Defaults to all models in
#' the `nowcast_fit` object.
#' @param conf_level A numeric value specifying the primary confidence level for prediction intervals.
#' Defaults to 0.9.
#' @param conf_levels A numeric vector of confidence levels at which to compute prediction intervals.
#' Defaults to \code{c(0.80, 0.90, 0.95, 0.99)}. The conformity scores are computed once and
#' intervals are derived at each level, so the additional cost is negligible.
#' @param weights Logical specifying whether weights should be used when computing the average forecast.
#' Defaults to TRUE, and the weights are computed as the inverse of the average loss. If FALSE, a simple average is computed.
#' @param conf_method Character string specifying the method for ensemble prediction intervals.
#' \code{"jackknife"} (default) uses expanding-window leave-future-out residuals for all observations;
#' \code{"split"} uses a single temporal block split (faster but fewer calibration points).
#' @param individual_multiplicative Logical. When \code{TRUE}, per-model prediction
#' intervals are built with multiplicative (PCS-UQ studentised) calibration using
#' the within-model top-\emph{K} hyperparameter pseudo-population, analogous to
#' the calibration already applied to the ensemble interval. Defaults to \code{FALSE},
#' in which case each per-model interval uses the additive conformal-style
#' quantile of the absolute expanding-window (jackknife) or split-window errors
#' of the same \code{tune::select_best()} configuration whose full-sample fit
#' provides \code{.pred}. Models with no tunable configuration (e.g.
#' \code{normalized_AR}) fall back to the additive path automatically.
#' @param top_k Integer. Number of top hyperparameter configurations (ranked by
#' the CV metric) used to form the within-model ensemble and the multiplicative
#' pseudo-population. Larger values capture more hyperparameter uncertainty at
#' linear cost in the jackknife loop. Defaults to \code{10}.
#' @param calib_exclude,calib_start The calibration pool (see the section of
#'   that name): \code{calib_exclude}, a range \code{c(first, last)} of dates
#'   (class \code{Date}, or strings \code{as.Date()} reads) whose calibration
#'   errors are dropped from the pool, both ends included;
#'   \code{calib_start}, a date before which they are dropped. The two
#'   combine. \code{NULL} (the default for both) keeps every date.
#' @param ensemble The combiner of the Ensemble (see the section "Combiner
#'   and plausibility guard"): \code{"inverse_loss"} (default), the mean of
#'   the models' predictions weighted by the inverse of their cross-validated
#'   loss (or \code{weights = FALSE} for equal weights), or \code{"median"},
#'   their median.
#' @param guard_k The per-date plausibility guard: a positive number, the
#'   multiple of the target's range over the training window beyond which a
#'   model's prediction is set aside at a date (see the same section), or
#'   \code{NULL} for no guard. Default 3.
#' @param cv_guard_k The cross-validation guard: a positive number, the
#'   multiple of the suite's median cross-validated loss beyond which a model
#'   leaves the Ensemble for the whole run (see the same section), or
#'   \code{NULL} for no guard. Default 3.
#' @param ensemble_min_share The floor on the Ensemble's membership (see the
#'   same section): the Ensemble exists at a date when at least this share
#'   of the suite, and at least two models, produced a finite prediction
#'   there. Default 0.5; \code{NULL} requires every member, the rule before
#'   0.0.9.9.
#'
#' @param refit_check_k The multiple of the cross-validated error above which
#'   a model's in-sample error flags its fit (see the section "Refit
#'   consistency check"). Default 3; \code{NULL} or a non-finite value
#'   switches the flag off (the table is still returned).
#' @param keep_fits Whether to attach the full-sample fit of every model to
#'   the returned table as the attribute \code{"model_fits"} (a named list
#'   of fitted workflows), which [macroNowcast()] asks for to decompose the
#'   top-ranked models' nowcasts and strips before storing the table.
#'   Default \code{FALSE}: the fits carry their timings, so two otherwise
#'   identical tables would not compare equal with them attached.
#' @return A data frame containing the calibrated forecasts and their corresponding confidence
#' intervals at each requested confidence level. The \code{conf_level} column identifies the level.
#' The attribute \code{"cv_guard"} is the table of the cross-validation guard
#' (\code{wflow_id}, \code{mean}, \code{ratio}, \code{dropped}) and the
#' attribute \code{"ensemble_members"} the dates where the Ensemble lacked a
#' member of the suite (\code{date}, \code{n_members}, \code{missing}; see
#' the section "Combiner and plausibility guard").
#' The attribute \code{"oos_predictions"} holds the out-of-sample predictions
#' made for every model (and the Ensemble) at each conformal calibration point:
#' a data frame with columns \code{date}, \code{.model_desc}, \code{.pred_oos},
#' \code{actual}, \code{window_n} (training observations behind the
#' prediction) and \code{n_members} (the Ensemble's members at the date, on
#' its rows). Each prediction comes from a model refitted on data strictly
#' before its date (expanding windows with \code{conf_method = "jackknife"},
#' the first temporal half with \code{"split"}). \code{\link{macroNowcast}}
#' stores this table as \code{nowcast_oos}, and \code{\link{outputNowcast}}
#' uses it as the loss input of the Model Confidence Set. When the target was
#' differenced the values are in first differences.
#'
#' The table covers the fitted sample (\code{nowcast_fit$data_fit}) and the
#' nowcast rows (target \code{NA}). A historical row with an observed target
#' that is out of the fitted sample because a predictor is missing there is
#' predicted by no model: it is no calibration date, and the recipe's
#' imputation cannot fill a row whose other predictors are missing as well.
#'
#' The attribute \code{"failed_fits"} lists the refits that failed in the
#' calibration windows (\code{date}, \code{.model_desc}, \code{stage},
#' \code{message}; zero rows when none). A failed refit is \code{NA} in the
#' record and contributes no conformity score; the other models' predictions
#' and pools for that window are unaffected. A model whose prediction over
#' the table itself fails is listed with stage \code{"table"}: its rows are
#' \code{NA}, it has no nowcast, and the others are unaffected.
#' \code{\link{macroNowcast}}
#' returns the table in \code{$diagnostics$failed_fits} and warns once.
#'
#' The ARIMAX refits use the regressors that vary over the training rows and
#' are not collinear (a pegged exchange rate, constant in the fitted units,
#' is left out); when the ARIMAX search fails anyway, a univariate ARIMA of
#' the selected order takes its place for that window. The rolling ARIMAX
#' forecasts that fill the AR row of the table are labelled by the dates the
#' windows predict, so rows dropped before or inside the fitted sample (a
#' ragged start, a missing outturn) do not shift them.
#'
#' @section Combiner and plausibility guard:
#' The Ensemble is the inverse-cross-validated-loss weighted mean of the
#' models' predictions, at every date of the prediction table and at every
#' calibration date of the out-of-sample record. The weights give every
#' model some weight, so one wild prediction (the ARIMAX engine with a dozen
#' regressors on a short early window, say, which can miss by hundreds of
#' points) enters the Ensemble, its conformity scores and the record on
#' which the AR-anchored weights are chosen.
#'
#' In practice the weights are close to equal, and that is the intended
#' behaviour. The weight of a model is the inverse of its cross-validated
#' loss (the mean of its selected configuration over the resamples; for the
#' concordance metrics \code{ccc} and \code{rsq} the metric itself, floored
#' at zero), normalised over the suite; a loss of zero or below receives no
#' weight, and when no model has a positive one the weights are equal
#' (\code{weights = FALSE} gives equal weights outright). The models of a
#' suite are tuned on the same resamples and their losses are close, so the
#' weights are too: in a suite of eight, each weight is typically within a
#' few hundredths of the equal weight of 0.125. Sharper schemes (inverse
#' squared losses, weights from the out-of-sample record, a trimmed mean,
#' equal weights) change the out-of-sample accuracy of the Ensemble by
#' amounts within the noise of a short evaluation, while weights from the
#' record tend to concentrate on one model and equal weights give an
#' exploding model a much larger share of the Ensemble.
#' So the package keeps the inverse-loss weights. Where a model's loss is
#' far from the others' the remedy is the cross-validation guard below, not a
#' sharper weight, and \code{ensemble = "median"} is the robust alternative
#' to any weighting.
#' \code{ensemble = "median"} replaces the weighted mean by the median of the
#' models' predictions, everywhere the Ensemble is formed; its bands are
#' built as before (the studentised construction from the same
#' pseudo-population, or the additive rule on its own errors). The
#' plausibility guard, \code{guard_k}, sets aside, at each date, any model's
#' prediction further than \code{guard_k} times the target's range (over the
#' training window) from the median of that date's predictions: the
#' prediction is \code{NA} in the out-of-sample record, the Ensemble is formed
#' from the other models (weights renormalised), and no score pool, not even
#' the model's own, receives the window; the attribute \code{"guarded"} lists
#' every prediction the rule reached (\code{date}, \code{.model_desc},
#' \code{.pred} and \code{center} in the units the models were fitted in,
#' first differences for a differenced target; \code{threshold};
#' \code{stage}, \code{"calibration"} for a calibration window or
#' \code{"table"} for a row of the prediction table, the in-sample rows
#' included; \code{set_aside}). In the prediction table a flagged model keeps
#' its own row; it merely leaves the Ensemble. Two safeguards: a date with
#' fewer than three finite predictions is never guarded, and a date where the
#' rule would flag half or more of its finite predictions is left alone (its
#' median is no centre to trust); such rows appear in \code{"guarded"} with
#' \code{set_aside = FALSE}. The rule needs a sane majority: with two of
#' three models exploding the same way, the third is the odd one out and is
#' set aside. The guard is also off when
#' the threshold is not finite or not positive.
#'
#' The Ensemble at a date is the combination of the members that predicted
#' there: the models the cross-validation guard kept, whose
#' prediction is finite and not set aside by the per-date guard. It exists
#' when at least \code{ensemble_min_share} of the suite, and at least two
#' models, are members (\code{max(2, ceiling(m * share))} of \code{m}, the
#' default share 0.5: four of eight, two of three); otherwise the date has no
#' Ensemble. The surviving weights are renormalised, so on a date where
#' every member predicted the Ensemble is the one of every earlier version.
#' The out-of-sample record carries the number of members on the Ensemble's
#' rows (\code{n_members}), and the attribute \code{"ensemble_members"}
#' lists the dates where a member was missing and which (\code{date},
#' \code{n_members}, \code{missing}). Before 0.0.9.9 the Ensemble existed only
#' where every model predicted, so one failed refit, or one model whose
#' tuned block exceeded the training rows of the early windows, removed the
#' date from the Ensemble's record, its score pool and the Model Confidence
#' Set's loss matrix, at no gain in accuracy. \code{ensemble_min_share =
#' NULL} restores that rule.
#'
#' The cross-validation guard, \code{cv_guard_k}, acts on a model rather than
#' on a prediction: a model whose cross-validated loss (the mean of its
#' selected configuration, the quantity the weights are built on) exceeds
#' \code{cv_guard_k} times the median over the suite leaves the Ensemble for
#' the whole run. It keeps its own rows in the prediction table, the
#' out-of-sample record and the loss tables, with its own band; it is not a
#' member of the Ensemble at any date (the surviving weights are
#' renormalised; under \code{ensemble = "median"} the median is over the
#' members), contributes nothing to the Ensemble's score pool or to the
#' pseudo-population of its nested interval, and the Ensemble's record, on
#' which the AR-anchored nowcast is built, is formed without it. The selected
#' model is never dropped, nor is any model of a suite of fewer than three,
#' and the guard does not apply to a concordance metric (\code{ccc},
#' \code{rsq}). The attribute \code{"cv_guard"} lists every model with its
#' cross-validated loss, its ratio to the median and whether it was dropped;
#' a message names the dropped models at the call.
#'
#' Both guards are on by default, at 3. The per-date guard
#' at 3 repairs the cases it is meant for (linear models whose predictions
#' explode in the rebound after a crisis quarter, many target ranges from
#' the date's median) while setting aside fewer honest extreme calls of a
#' crisis quarter than 2, and far fewer than 1, which would also set aside
#' many correct ones. The cross-validation guard at 3 is meant for a clearly
#' broken model, one whose cross-validated loss is several times the median,
#' and leaves sound models alone, which a threshold of 2 does not always do.
#' \code{guard_k = NULL, cv_guard_k = NULL} turns both guards off.
#'
#' @section Refit consistency check:
#' Each model of the table is refitted once on the fitted sample with its
#' selected configuration (the selected model's fit is reused). The
#' attribute \code{"refit_check"} compares, model by model, the in-sample
#' error of that fit over the fitted sample with the cross-validated error
#' of the same configuration, both in the units the models were fitted in
#' (first differences for a differenced target) and for the tuning metric
#' when it is \code{"rmse"} or \code{"mae"} (the RMSE otherwise, with the
#' ratio \code{NA}). A model is \code{flagged} when the ratio exceeds
#' \code{refit_check_k} (default 3) or when its fitted values are constant
#' (standard deviation below one percent of the target's): the fit is then
#' not the model the tuning validated, whatever the cause (a sample the
#' tuning did not see, a degenerate factor step, an engine that silently
#' returned a constant). The check reports and does not act: the model
#' keeps its rows and its Ensemble membership. \code{\link{macroNowcast}}
#' carries the table in \code{$diagnostics$refit_check} and warns once on
#' the flagged models. An in-sample error well below the cross-validated
#' one is the normal case for a flexible learner and is not flagged.
#'
#' @section Calibration pool:
#' Every band is calibrated on the absolute out-of-sample errors of its
#' predictor over the calibration dates (the expanding windows, or the split
#' block). A period of exceptional errors in that record widens every band
#' built afterwards for as long as its scores stay in the pool: with the
#' pandemic quarters in it, the 90 and 95 percent bands can cover the
#' outturn nearly every time, at about twice the width that nominal
#' coverage needs.
#' \code{calib_exclude} and \code{calib_start} restrict the pool to part of the
#' record: the errors of the excluded dates enter no conformity score, for
#' the per-model additive scores, the Ensemble's additive and studentised
#' scores and the per-model studentised scores alike. Nothing else changes:
#' the quantile rule keeps its finite-sample correction, so a smaller pool
#' makes an infinite band more likely at the higher levels (a finite 95
#' percent band needs 19 scores, a 99 percent band 99: for a record that
#' starts in 2016 with the pandemic quarters excluded, a model's 95 percent
#' band becomes finite around 2023, the Ensemble's later, as the evidence
#' note reports); the out-of-sample record (\code{"oos_predictions"}) keeps
#' every date; the point predictions are untouched. Both ends of
#' \code{calib_exclude} are included, and quarterly dates are the first day
#' of the quarter, so \code{c("2020-01-01", "2021-12-31")} drops 2020Q1 to
#' 2021Q4. The attribute \code{"calibration_pool"} of the result
#' records, for every calibration date, whether it is in the pool. Which
#' dates to keep is the user's choice; the evidence supports excluding
#' 2020Q1 to 2021Q4 for year-on-year growth, at the price of some
#' under-coverage at 80 percent in a few countries.
#'
#' @details With \code{conf_method = "jackknife"}, the expanding-window
#' calibration windows are statistically independent and may execute
#' concurrently under the caller's active \pkg{future} plan (e.g.
#' \code{future::plan(future::multisession, workers = n)} set before the
#' call). IMFNow never creates or modifies the plan itself:
#' with \code{future::plan(future::sequential)} -- the default -- the
#' original serial loop runs unchanged. Parallel execution does not alter
#' the statistical procedure, the per-fit seeding, or the output: windows
#' are recombined in chronological order, every model fit re-seeds itself
#' with the run seed, and parallel workers temporarily adopt the calling
#' session's RNG kind (restoring their previous RNG state afterwards) so
#' those seeds reproduce exactly the random streams of serial execution.
#'
#' @details Each individual-model prediction interval
#' is calibrated on the historical out-of-sample errors of the same predictor
#' it is centered on: the conformity scores are the absolute errors of the
#' model's \code{tune::select_best()} configuration, refitted on each
#' expanding (jackknife) or split calibration window, and \code{.pred} is
#' that same configuration fitted on the full sample. Note that the
#' configuration identity is selected once, using the full-sample tuning
#' results, and is then refitted -- not re-selected -- in each historical
#' window. This is not fully nested historical re-selection, so the usual
#' finite-sample conformal coverage guarantee does not directly apply to
#' these intervals. Score retention is per model: a calibration window
#' contributes a score for a model whenever that model's best-configuration
#' prediction is finite, regardless of other models' failures in the window,
#' and there is no fallback to the top-\emph{K} predictor. A model with
#' fewer than 5 finite calibration scores gets \code{NA} interval bounds at
#' every confidence level, with a single warning naming each affected model
#' and its finite score count. At high confidence levels the finite-sample
#' quantile index \code{ceiling(conf_level * (n + 1))} can exceed the number
#' of scores \code{n}, in which case the interval bounds are infinite; a
#' finite 99\% interval requires at least 99 scores.
#'
#' @examples
#' \dontrun{
#' # Assuming nowcast_fit is a previously fitted model
#' results <- extract_all_results(nowcast_fit)
#' }
#'
#' @export
extract_all_results <- function(nowcast_fit, model_names = NULL, conf_level = 0.9,
                                conf_levels = c(0.80, 0.90, 0.95, 0.99),
                                weights = TRUE,
                                conf_method = c("jackknife", "split"),
                                individual_multiplicative = FALSE,
                                top_k = 10L,
                                calib_exclude = NULL,
                                calib_start = NULL,
                                ensemble = c("inverse_loss", "median"),
                                guard_k = 3,
                                cv_guard_k = 3,
                                ensemble_min_share = 0.5,
                                refit_check_k = 3,
                                keep_fits = FALSE){

  # Ensure the primary conf_level is included in the set
  conf_levels <- sort(unique(c(conf_levels, conf_level)))

  conf_method <- match.arg(conf_method)
  calib_pool  <- .calib_pool_spec(calib_exclude, calib_start)
  ensemble    <- match.arg(ensemble)
  guard_k     <- .guard_k_spec(guard_k)
  cv_guard_k  <- .guard_k_spec(cv_guard_k, "cv_guard_k")
  ensemble_min_share <- .ensemble_min_share_spec(ensemble_min_share)
  guard_rows  <- NULL   # the predictions the plausibility guard sets aside
  failed_fits <- NULL   # the refits that failed in the calibration windows (date, model, stage, message)
  guard_record <- function(dates, flags, stage) {
    d <- attr(flags, "detail")
    if (is.null(d)) return(NULL)
    data.frame(date = dates[d$row], .model_desc = model_names[d$col], .pred = d$.pred,
               center = d$center, threshold = d$threshold, stage = stage, set_aside = d$set_aside,
               stringsAsFactors = FALSE)
  }

  metric_select <- nowcast_fit$metric

  data     <- nowcast_fit$data_nowcast
  # The fitted sample is the one macroNowcast() fitted the selected model on
  # (0.0.8.4). Until 0.0.8.3 it was recomputed here from the stored data,
  # whose historical rows with two or more gaps had been filled by then, so
  # the filled rows trained every per-model fit and refit and were
  # calibration dates of the record.
  data_fit <- if (is.data.frame(nowcast_fit$data_fit)) nowcast_fit$data_fit else data %>% na.omit()

  if(is.null(model_names)){
    model_names <- nowcast_fit$all_results$wflow_id
  }

  target_variable <- as.character(nowcast_fit$formula_nowcast)[[2]]

  all_best_results <- list()
  for(ll in 1:length(model_names)){

    if(!is.null(nowcast_fit$final_fit) && model_names[ll] == nowcast_fit$best_model_name){
      # Reuse the already-fitted best model to guarantee identical predictions
      all_best_results[[ll]] <- nowcast_fit$final_fit
    } else {
      temp_results <-
        nowcast_fit$all_results %>%
        workflowsets::extract_workflow_set_result(id = model_names[ll]) %>%
        tune::select_best(metric = metric_select)

      # Update your workflow and fit:
      set.seed(nowcast_fit$seed)
      fitted_temp <-  nowcast_fit$all_results %>%
        workflowsets::extract_workflow(model_names[ll]) %>%
        finalize_workflow(temp_results) %>%
        parsnip::fit(data_fit)

      all_best_results[[ll]] <- fitted_temp
    }

  }

  model_table_all <- modeltime::as_modeltime_table(
      all_best_results
    )

  # With lags_y > 0 and several nowcast rows, the lag cells of the later
  # nowcast rows are filled model by model from the model's own predictions
  # of the earlier ones (see .fill_target_lags()); every prediction of the
  # nowcast rows below uses the model's filled data. One nowcast row, or
  # lags_y = 0: `data` as is.
  lags_y <- if (is.null(nowcast_fit$lags_y)) 0L else nowcast_fit$lags_y
  data_by_model <- lapply(all_best_results, .fill_target_lags_model, data, target_variable, lags_y)
  # The table covers the fitted sample and the nowcast rows (0.0.8.5; see
  # .table_rows()). Until 0.0.8.4 it covered every row of the
  # data: a historical row left out of the sample for two or more gaps, which
  # the recipe cannot impute, made the forest refuse the row and the step
  # abort, and made the DFM read the whole table as new rows.
  data_by_model <- lapply(data_by_model, .table_rows, data_fit, target_variable)
  data_tab <- .table_rows(data, data_fit, target_variable)

  # Calibrate and forecast each model individually with the same seed,
  # so conformal_split uses the same RNG state as in macroNowcast. A model
  # whose prediction over the table fails keeps its rows, NA, and is listed
  # in "failed_fits" with stage "table" (0.0.8.5); the others are unaffected.
  nowcast_calibration <- NULL
  table_failed <- character(0)
  for(ll in 1:length(model_names)){
    set.seed(nowcast_fit$seed)
    forecast_single <- tryCatch({
      calibration_single <- model_table_all[ll,] %>%
          modeltime::modeltime_calibrate(new_data = data_by_model[[ll]], quiet = TRUE)
      calibration_single %>%
          modeltime::modeltime_forecast(new_data = data_by_model[[ll]], actual_data = data_fit,
                                        conf_interval = conf_level, conf_method = "conformal_split") %>%
            dplyr::filter(.key == "prediction")
    }, error = function(e) {
      failed_fits <<- rbind(failed_fits, data.frame(date = max(data_by_model[[ll]]$date),
                                                    .model_desc = model_names[ll], stage = "table",
                                                    message = conditionMessage(e), stringsAsFactors = FALSE))
      table_failed <<- c(table_failed, model_names[ll])
      tibble::tibble(.model_id = ll, .model_desc = model_names[ll], .key = "prediction",
                     .index = data_by_model[[ll]]$date, .value = NA_real_,
                     .conf_lo = NA_real_, .conf_hi = NA_real_)
    })

    forecast_single$.model_desc <- model_names[ll]
    nowcast_calibration <- rbind(nowcast_calibration, forecast_single)
  }
  if (length(table_failed) > 0L) {
    warning("The prediction over the fitted sample and the nowcast rows failed for ",
            paste(table_failed, collapse = ", "), " (first: '",
            failed_fits$message[match(table_failed[1], failed_fits$.model_desc)],
            "'); its rows of the table are NA and it has no nowcast. See the \"failed_fits\" attribute.",
            call. = FALSE)
  }

  # Refit consistency (0.0.8.4): the in-sample error of each
  # fitted model over the fitted sample against its cross-validated error,
  # in the units the models were fitted in. A model whose in-sample error
  # exceeds `refit_check_k` times its cross-validated error, or whose fitted
  # values are constant, is not the model the tuning validated (a Cubist
  # fitted on rows with extrapolated predictors can come back at plus or
  # minus a large constant on every date, many times its cross-validated
  # RMSE). Reported in the attribute "refit_check"; the flagged
  # models are warned about by macroNowcast().
  refit_check <- .refit_check(nowcast_calibration, data_fit, target_variable, model_names,
                              nowcast_fit$table_all_ranked, metric_select, k = refit_check_k)

  if(sum(grepl("_AR",model_names))>0){ tryCatch({
      # Rolling ARIMAX forecasts for the AR row of the table, labelled by the
      # dates the windows predict (see .ar_rolling_table()); the regressors of
      # the nowcast rows are taken from `data` as supplied.
      ar_ll     <- match("normalized_AR", model_names)
      data_ar   <- if (is.na(ar_ll)) data else data_by_model[[ar_ll]]
      xreg_cols <- setdiff(names(data_fit), c("date", target_variable))
      xreg_all  <- if (length(xreg_cols) > 0) as.matrix(data_ar[, xreg_cols, drop = FALSE]) else NULL
      prediction_data <- .ar_rolling_table(data_ar, data_fit, target_variable,
                                           xreg_all = xreg_all, conf_level = conf_level)

      # Replace the AR rows of the table by date
      ar_rows <- which(nowcast_calibration$.model_desc == "normalized_AR" &
                       nowcast_calibration$.key == "prediction")
      hit <- match(nowcast_calibration$.index[ar_rows], prediction_data$.index)
      if (any(!is.na(hit))) {
        nowcast_calibration[ar_rows[!is.na(hit)], c(".value", ".conf_lo", ".conf_hi")] <-
          prediction_data[hit[!is.na(hit)], c(".value", ".conf_lo", ".conf_hi")]
      }
      }, error = function(e) {
        warning("The rolling ARIMAX forecasts of the table could not be computed: ",
                conditionMessage(e), "; the AR row keeps the modeltime forecast.", call. = FALSE)
        NULL
      })
      }

  # Now create a model ensemble nowcast. Notice that weights are defined differently depending on the metric.
  ##  - If metric measures concordance (ccc, rsq), higher metric, better model, then models with higher values should get better results
  ##  - If metric measures accuracy (rmse, mae, etc...) lower metric, better model, then models with lower values should get better results
  if(isTRUE(weights)){
      metric_weights <- nowcast_fit$table_all_ranked$data %>% dplyr::select(c(wflow_id,mean,std_err)) %>%
                              dplyr::filter(wflow_id %in% model_names) %>%
                                  dplyr::mutate(weights = .ensemble_weights(mean, nowcast_fit$metric))
  } else {

    metric_weights <- nowcast_fit$table_all_ranked$data %>% dplyr::select(c(wflow_id,mean,std_err)) %>%
       dplyr::filter(wflow_id %in% model_names) %>%
          dplyr::mutate(weights = 1 / dplyr::n())

  }

  # The cross-validation guard (0.0.9.0): a model whose cross-validated loss
  # exceeds cv_guard_k times the median of the suite is no member of the
  # Ensemble anywhere below (its own rows, record and band are untouched);
  # `.ensemble_rows()` renormalises the surviving weights. `cv_dropped_mw` is
  # in the order of `metric_weights`, `cv_dropped` (below) in that of
  # `model_names`.
  cv_guard <- .cv_guard_table(metric_weights, nowcast_fit$metric, cv_guard_k, nowcast_fit$best_model_name)
  cv_dropped_mw <- cv_guard$dropped
  # The floor on the Ensemble's membership (0.0.9.1): at least two models and
  # at least `ensemble_min_share` of the suite the cross-validation guard kept.
  min_members <- .ensemble_min_members(sum(!cv_dropped_mw), ensemble_min_share)
  if (any(cv_dropped_mw)) {
    message("Cross-validation guard: ", paste0(cv_guard$wflow_id[cv_dropped_mw], " (",
            format(round(cv_guard$ratio[cv_dropped_mw], 2), nsmall = 1), " times the median ",
            nowcast_fit$metric, ")", collapse = ", "),
            " left the Ensemble for this run (cv_guard_k = ", cv_guard_k, "); own rows and band kept.")
  }

  tab_pred_wide <- nowcast_calibration %>% dplyr::select(c(.index,.model_desc,.value)) %>%
                          tidyr::pivot_wider(names_from = .model_desc, values_from = .value)

  order_vars <- sapply(metric_weights$wflow_id,function(x) which(x == colnames(tab_pred_wide)[-1]))
  # The Ensemble of the prediction table (every date of `data`: in-sample
  # fitted values and the nowcast rows), by the chosen combiner, after the
  # plausibility guard has set aside the implausible predictions of a date
  # (see .ensemble_rows() and .guard_flags()). With the guard off and the
  # inverse-loss combiner this is the weighted sum of the models' predictions
  # in the order of `metric_weights`, as it has always been.
  pred_mat_now <- as.matrix(tab_pred_wide[, order_vars + 1])
  guard_now    <- .guard_flags(pred_mat_now, guard_k, .target_range(data_fit[[target_variable]]))
  if (!is.null(attr(guard_now, "detail"))) {
    model_names_mw <- metric_weights$wflow_id
    d <- attr(guard_now, "detail")
    guard_rows <- rbind(guard_rows, data.frame(
      date = tab_pred_wide$.index[d$row], .model_desc = model_names_mw[d$col], .pred = d$.pred,
      center = d$center, threshold = d$threshold, stage = "table", set_aside = d$set_aside,
      stringsAsFactors = FALSE))
  }
  ensemble_prediction <- .ensemble_rows(pred_mat_now, metric_weights$weights, ensemble,
                                        guard_now | .cv_guard_matrix(cv_dropped_mw, nrow(pred_mat_now)),
                                        min_members)
  ensemble_prediction <- as.numeric(ensemble_prediction)

  # --- Nested ensemble conformal prediction intervals -------------------------
  # Two-level ensemble for uncertainty quantification:
  #   Inner level: within each model type, average over top-K hyperparameter
  #     configs (weighted by inverse CV loss). This captures hyperparameter
  #     uncertainty within each model.
  #   Outer level: weighted average across model types (same weights as before).
  # Conformity scores are computed via jackknife+ (expanding-window) or split.
  n_obs_fit <- nrow(data_fit)
  w_idx     <- match(model_names, metric_weights$wflow_id)
  cal_wts   <- metric_weights$weights[w_idx]
  cv_dropped <- cv_dropped_mw[w_idx]    # the models the cross-validation guard dropped, in model_names order

  # --- Pre-compute within-model config weights (top K per model) ---
  top_k <- as.integer(top_k)
  concordance_metrics <- c("ccc", "rsq")

  model_configs <- lapply(seq_along(model_names), function(ll) {
    mn <- model_names[ll]
    if (grepl("_AR$", mn)) return(NULL)  # AR has no tunable configs

    res <- tryCatch(
      nowcast_fit$all_results %>%
        workflowsets::extract_workflow_set_result(id = mn) %>%
        tune::collect_metrics() %>%
        dplyr::filter(.metric == metric_select),
      error = function(e) NULL)
    if (is.null(res) || nrow(res) == 0) return(NULL)

    # Rank and keep top K
    if (metric_select %in% concordance_metrics) {
      res <- res %>% dplyr::arrange(dplyr::desc(mean))
    } else {
      res <- res %>% dplyr::arrange(mean)
    }
    res <- utils::head(res, top_k)

    # Weights: inverse loss (or proportional to concordance metric)
    if (metric_select %in% concordance_metrics) {
      w <- pmax(res$mean, 0)
    } else {
      w <- 1 / res$mean
    }
    # Guard: if all weights are zero or non-finite, fall back to equal weights
    if (sum(w, na.rm = TRUE) == 0 || any(!is.finite(w))) {
      w <- rep(1 / nrow(res), nrow(res))
    } else {
      w <- w / sum(w)
    }

    # Tuning metadata resolved once here rather than on every calibration
    # fit: the model's workflow object and the parameter row of each retained
    # config (the same rows .fit_predict_config_impl previously re-derived
    # from collect_metrics on every call). NULL entries make
    # .fit_predict_config_impl error for that config, which the per-config
    # tryCatch turns into NA predictions exactly as before.
    # Detached from the environment its recipe selectors captured (a recipe
    # written inside macroNowcast() would otherwise carry that frame),
    # so that the export to parallel jackknife workers stays small.
    wflow <- tryCatch(
      .detach_workflow_env(nowcast_fit$all_results %>% workflowsets::extract_workflow(mn)),
      error = function(e) NULL)
    params <- lapply(res$.config, function(cid) {
      tryCatch(
        res %>%
          dplyr::filter(.config == cid) %>%
          dplyr::select(-mean, -n, -std_err, -.metric, -.estimator, -.config) %>%
          dplyr::distinct(),
        error = function(e) NULL)
    })
    names(params) <- res$.config

    list(configs = res$.config, weights = w, workflow = wflow, params = params)
  })

  # Metadata for the exact tune::select_best() configuration of each model,
  # resolved once (it depends only on the stored tuning results, not on the
  # calibration window): the .config id used to reuse that configuration's
  # already-fitted top-K prediction, the select_best() parameter row used by
  # the best-config refit fallback, and (only for models without cached
  # top-K metadata) the workflow object. Resolving these here means parallel
  # jackknife workers never need the full tuning results
  # (nowcast_fit$all_results) shipped to them. A NULL parameter entry makes
  # the fallback fit error, which the surrounding tryCatch turns into the
  # same NA outcome as the original in-call select_best() failure; a config
  # id absent from the fitted top-K columns likewise forces the original
  # best-config refit, so select_best() semantics are never approximated.
  best_config_info <- lapply(seq_along(model_names), function(ll) {
    mn <- model_names[ll]
    if (grepl("_AR$", mn)) return(NULL)
    params <- tryCatch({
      nowcast_fit$all_results %>%
        workflowsets::extract_workflow_set_result(id = mn) %>%
        tune::select_best(metric = metric_select)
    }, error = function(e) NULL)
    wf <- if (!is.null(model_configs[[ll]]) &&
              !is.null(model_configs[[ll]]$workflow)) {
      NULL  # already cached in model_configs; avoid a duplicate copy
    } else {
      tryCatch(.detach_workflow_env(nowcast_fit$all_results %>% workflowsets::extract_workflow(mn)),
               error = function(e) NULL)
    }
    list(config   = if (is.null(params)) NULL else params$.config,
         params   = params,
         workflow = wf)
  })

  # Thin wrappers over the package-level implementations defined above
  # extract_all_results (.topk_predictions_impl, .best_config_fit_impl):
  # the split-conformal call sites and the serial code read unchanged, while
  # parallel jackknife workers call the same implementations with the same
  # explicitly passed metadata, so no path captures (or serializes) this
  # function's frame.
  .topk_predictions <- function(ll, train_data, test_data) {
    .topk_predictions_impl(ll, train_data, test_data, model_names,
                           model_configs, best_config_info,
                           target_variable, nowcast_fit$seed)
  }

  .best_config_predict <- function(model_name, train_data, test_data) {
    .best_config_fit_impl(match(model_name, model_names), train_data,
                          test_data, model_names, model_configs,
                          best_config_info, target_variable,
                          nowcast_fit$seed)
  }

  # Minimum spread floor: prevents division by zero when all models agree.
  # Set to a small fraction of the residual SD of the target variable.
  spread_floor <- sd(data_fit[[target_variable]], na.rm = TRUE) * 0.01

  if (conf_method == "jackknife") {
    # Jackknife (expanding-window).
    # Per-model conformity scores use the expanding-window predictions of
    # each model's select_best() configuration -- the same fixed predictor
    # whose full-sample fit provides .pred (predictor/interval consistency).
    # Hyperparameter uncertainty is available separately via
    # individual_multiplicative.
    # Outer ensemble conformity scores use best-config predictions per model.
    # Multiplicative calibration: studentized scores scaled by local model
    # disagreement (Agarwal et al., 2025, PCS-UQ framework).
    min_train   <- max(10, length(model_names) + 2)
    conf_scores <- numeric(0)
    mult_scores_lower <- numeric(0)
    mult_scores_upper <- numeric(0)
    model_conf_scores <- lapply(seq_along(model_names), function(x) numeric(0))
    # Per-model studentised (multiplicative) scores, used when
    # individual_multiplicative = TRUE.
    model_mult_lower  <- lapply(seq_along(model_names), function(x) numeric(0))
    model_mult_upper  <- lapply(seq_along(model_names), function(x) numeric(0))

    jk_idx <- (min_train + 1):n_obs_fit

    # Each jackknife calibration window is independent once the data and the
    # per-model tuning metadata are fixed, so the window computations (the
    # model fitting; .jk_window_predictions above) run concurrently when the
    # caller has an active multi-worker future plan. IMFNow never creates or
    # modifies the plan: future::plan(sequential) -- including the default
    # plan inside nested future workers -- keeps the original serial loop.
    # future.seed = TRUE satisfies the future framework's RNG discipline,
    # but it also installs an L'Ecuyer-CMRG generator in the worker before
    # each element, and set.seed() seeds whichever RNG kind is currently
    # active. The model fits re-seed themselves with set.seed(seed), so each
    # window temporarily adopts the caller's RNG kind (captured below and
    # applied via .with_rng_kind) to make every fit draw from exactly the
    # stream it draws from in the calling session; the worker's previous RNG
    # state is restored afterwards, and in the calling session the kinds
    # already match so nothing is touched. future.scheduling = 4 splits the
    # windows into roughly four futures per worker: expanding training
    # windows make later windows more expensive, and several smaller chunks
    # dispatched to workers as they free up balance that gradient without
    # paying per-window serialization overhead.
    caller_rng_kind <- RNGkind()
    n_workers <- tryCatch(future::nbrOfWorkers(), error = function(e) 1L)

    # The export to the workers against future.globals.maxSize (see
    # R/export_size.R): when a finite limit would be exceeded, the windows
    # run sequentially with a warning rather than fail at dispatch.
    run_parallel <- isTRUE(n_workers > 1)
    if (run_parallel) {
      export_limit <- getOption("future.globals.maxSize", Inf)
      export_size  <- .export_size(list(data_fit, model_names, model_configs, best_config_info))
      if (!.export_within_limit(export_size, export_limit)) {
        run_parallel <- FALSE
        warning("The export to the parallel workers (", .format_bytes(export_size),
                ": the fitted sample and the tuning metadata of the selected and top-K configurations) ",
                "exceeds future.globals.maxSize (", .format_bytes(export_limit), "); the calibration windows ",
                "run sequentially. Raise options(future.globals.maxSize = ) to run them on the ",
                n_workers, " workers.", call. = FALSE)
      }
    }
    jk_windows <- if (run_parallel) {
      future.apply::future_lapply(
        jk_idx, .jk_window_predictions,
        data_fit = data_fit, target_variable = target_variable,
        model_names = model_names, model_configs = model_configs,
        best_config_info = best_config_info, seed = nowcast_fit$seed,
        rng_kind = caller_rng_kind,
        future.seed = TRUE, future.scheduling = 4L)
    } else {
      lapply(
        jk_idx, .jk_window_predictions,
        data_fit = data_fit, target_variable = target_variable,
        model_names = model_names, model_configs = model_configs,
        best_config_info = best_config_info, seed = nowcast_fit$seed,
        rng_kind = caller_rng_kind)
    }

    # Restore the original window order explicitly before accumulating the
    # conformity scores (future_lapply already returns results in input
    # order; this guards the invariant independently of the backend).
    jk_windows <- jk_windows[order(match(
      vapply(jk_windows, function(w) w$tt, numeric(1)), jk_idx))]

    # The refits that failed, window by window (see .jk_window_predictions()).
    failed_fits <- do.call(rbind, lapply(jk_windows, function(w) {
      if (is.null(w$errors)) return(NULL)
      cbind(date = rep(data_fit$date[w$tt], nrow(w$errors)), w$errors)
    }))

    # Out-of-sample prediction record (one row per window) for the MCS loss
    # inputs: the same best-config predictions that feed the conformity scores.
    oos_best <- matrix(NA_real_, nrow = length(jk_idx), ncol = length(model_names))
    oos_guard <- matrix(FALSE, nrow = length(jk_idx), ncol = length(model_names))
    oos_dates <- data_fit$date[jk_idx]
    oos_actual <- data_fit[[target_variable]][jk_idx]
    # Calibration pool: the windows whose date the user kept (all of them by
    # default). A window outside the pool still enters the out-of-sample
    # record above; it contributes no conformity score below.
    pool_keep <- .calib_pool_keep(oos_dates, calib_pool)

    for (win in jk_windows) {
      tt          <- win$tt
      jk_within   <- win$within
      jk_best     <- win$best
      jk_by_model <- win$by_model
      jk_all      <- unlist(jk_by_model[!cv_dropped])   # the Ensemble's pseudo-population: members only

      y_tt <- data_fit[[target_variable]][tt]

      # Plausibility guard (off unless guard_k is set): a best-config
      # prediction further than guard_k times the target's range over the
      # training window from the median of this window's predictions is set
      # aside: out of the record, of the Ensemble and of every score pool,
      # its pseudo-population with it. Listed in the attribute "guarded".
      g_tt <- .guard_flags(matrix(as.numeric(jk_best), nrow = 1), guard_k,
                           .target_range(data_fit[[target_variable]][seq_len(tt - 1)]))
      if (!is.null(attr(g_tt, "detail"))) {
        guard_rows <- rbind(guard_rows, guard_record(data_fit$date[tt], g_tt, "calibration"))
      }
      if (any(g_tt)) {
        jk_best[g_tt[1, ]] <- NA_real_
        for (ll in which(g_tt[1, ])) jk_by_model[[ll]] <- NA_real_
        jk_all <- unlist(jk_by_model[!cv_dropped])
      }
      jk_ens <- as.numeric(.ensemble_rows(matrix(as.numeric(jk_best), nrow = 1), cal_wts, ensemble,
                                          g_tt | .cv_guard_matrix(cv_dropped, 1L), min_members))
      ens_ok <- !is.na(jk_ens)

      oos_best[match(tt, jk_idx), ]  <- as.numeric(jk_best)
      oos_guard[match(tt, jk_idx), ] <- g_tt[1, ]
      if (!pool_keep[match(tt, jk_idx)]) next

      # Per-model studentised (multiplicative) conformity scores
      if (individual_multiplicative) {
        alpha <- 1 - conf_level
        for (ll in seq_along(model_names)) {
          preds_m <- jk_by_model[[ll]]
          preds_m <- preds_m[!is.na(preds_m)]
          if (length(preds_m) < 3) next
          center_m <- stats::median(preds_m)
          h_lo_m   <- max(center_m - stats::quantile(preds_m, alpha / 2), spread_floor)
          h_up_m   <- max(stats::quantile(preds_m, 1 - alpha / 2) - center_m, spread_floor)
          if (y_tt <= center_m) {
            model_mult_lower[[ll]] <- c(model_mult_lower[[ll]], (center_m - y_tt) / h_lo_m)
            model_mult_upper[[ll]] <- c(model_mult_upper[[ll]], 0)
          } else {
            model_mult_lower[[ll]] <- c(model_mult_lower[[ll]], 0)
            model_mult_upper[[ll]] <- c(model_mult_upper[[ll]], (y_tt - center_m) / h_up_m)
          }
        }
      }

      if (ens_ok) {
        # Additive conformity score (kept for backward compatibility)
        conf_scores <- c(conf_scores, abs(y_tt - jk_ens))
      }

      # Asymmetric multiplicative scores from the pseudo-population
      jk_all_valid <- jk_all[!is.na(jk_all)]
      if (length(jk_all_valid) >= 3 && ens_ok) {
        alpha     <- 1 - conf_level
        center_tt <- stats::median(jk_all_valid)
        h_lower   <- max(center_tt - stats::quantile(jk_all_valid, alpha / 2), spread_floor)
        h_upper   <- max(stats::quantile(jk_all_valid, 1 - alpha / 2) - center_tt, spread_floor)

        if (y_tt <= center_tt) {
          mult_scores_lower <- c(mult_scores_lower, (center_tt - y_tt) / h_lower)
          mult_scores_upper <- c(mult_scores_upper, 0)
        } else {
          mult_scores_lower <- c(mult_scores_lower, 0)
          mult_scores_upper <- c(mult_scores_upper, (y_tt - center_tt) / h_upper)
        }
      }

      # Per-model conformity scores: expanding-window errors of the same
      # select_best() configuration whose full-sample fit provides .pred.
      # Retention is per model: model ll keeps this window's score whenever
      # its own best-config prediction is finite, regardless of any other
      # model's failures. There is deliberately no top-K fallback for a
      # missing best-config prediction -- that would reintroduce the
      # predictor mismatch this calibration removes.
      for (ll in seq_along(model_names)) {
        if (!is.na(jk_best[ll])) {
          model_conf_scores[[ll]] <- c(model_conf_scores[[ll]],
                                       abs(y_tt - jk_best[ll]))
        }
      }
    }

    oos_predictions <- .oos_prediction_table(oos_dates, oos_best, oos_actual,
                                             model_names, cal_wts,
                                             window_n = jk_idx - 1L,
                                             ensemble = ensemble,
                                             guarded = oos_guard | .cv_guard_matrix(cv_dropped, nrow(oos_guard)),
                                             min_members = min_members, suite = !cv_dropped)

  } else {
    # Split conformal.
    # Per-model: best-config predictions for conformity scores -- the same
    # fixed select_best() configuration whose full-sample fit provides
    # .pred (predictor/interval consistency).
    # Outer ensemble: best-config predictions for conformity scores.
    # Multiplicative calibration computed from config-level pseudo-population.
    n_cal     <- floor(n_obs_fit / 2)
    n_trn     <- n_obs_fit - n_cal
    cal_train <- data_fit[seq_len(n_trn), ]
    cal_test  <- data_fit[seq(n_trn + 1, n_obs_fit), ]

    # Engines whose predictions are computed row by row on new_data, so row r
    # of a block prediction equals the prediction for row r alone. Recursive /
    # horizon-dependent engines (modeltime's NNETAR, dfm_reg, ARIMAX) forecast
    # over the whole new_data window, so a row of a block forecast is NOT the
    # same as a single-row forecast there; they keep their original per-row
    # calibration calls below. Unknown custom specs are conservatively
    # excluded too.
    row_independent_classes <- c("linear_reg", "pls", "boost_tree", "bart",
                                 "cubist_rules", "rand_forest",
                                 "rand_forest_ts", "mars", "mlp",
                                 "nearest_neighbor", "decision_tree",
                                 "bag_tree", "svm_linear", "svm_poly",
                                 "svm_rbf")
    model_row_independent <- vapply(seq_along(model_names), function(ll) {
      if (grepl("_AR$", model_names[ll])) return(FALSE)
      spec <- tryCatch(
        workflows::extract_spec_parsnip(
          workflowsets::extract_workflow(nowcast_fit$all_results,
                                         model_names[ll])),
        error = function(e) NULL)
      !is.null(spec) && inherits(spec, row_independent_classes)
    }, logical(1))

    # Fit each model's top-K configurations once on cal_train predicting the
    # whole calibration block; the shared fits feed the within-model,
    # best-config, and (for row-independent engines) config-level
    # calculations below.
    cal_shared <- lapply(seq_along(model_names), function(ll) {
      tryCatch(.topk_predictions(ll, cal_train, cal_test),
               error = function(e) {
                 failed_fits <<- rbind(failed_fits, data.frame(date = cal_test$date[1], .model_desc = model_names[ll],
                                                               stage = "top-k refit (calibration block)",
                                                               message = conditionMessage(e), stringsAsFactors = FALSE))
                 NULL
               })
    })

    # Within-model ensemble predictions. These do not feed
    # the additive per-model conformity scores (which use cal_best below);
    # they are a free byproduct of the shared top-K pass and are kept for
    # inspection/debugging parity with the jackknife window results.
    cal_within <- matrix(NA_real_, nrow = n_cal, ncol = length(model_names))
    for (ll in seq_along(model_names)) {
      if (!is.null(cal_shared[[ll]])) {
        cal_within[, ll] <- cal_shared[[ll]]$weighted
      }
    }

    # Best-config predictions (for outer ensemble conformity scores);
    # models whose select_best() configuration could not be reused fall
    # back to the original refit.
    cal_best <- matrix(NA_real_, nrow = n_cal, ncol = length(model_names))
    for (ll in seq_along(model_names)) {
      cal_best[, ll] <- tryCatch({
        b <- if (is.null(cal_shared[[ll]])) NULL else cal_shared[[ll]]$best
        if (is.null(b)) .best_config_predict(model_names[ll], cal_train, cal_test) else b
      }, error = function(e) {
        failed_fits <<- rbind(failed_fits, data.frame(date = cal_test$date[1], .model_desc = model_names[ll],
                                                      stage = "best-configuration refit (calibration block)",
                                                      message = conditionMessage(e), stringsAsFactors = FALSE))
        rep(NA_real_, n_cal)
      })
    }

    # Plausibility guard on the calibration block (see the jackknife path):
    # flagged predictions leave the record, the Ensemble and the pools.
    cal_guard <- .guard_flags(cal_best, guard_k, .target_range(cal_train[[target_variable]]))
    if (!is.null(attr(cal_guard, "detail"))) {
      guard_rows <- rbind(guard_rows, guard_record(cal_test$date, cal_guard, "calibration"))
    }
    if (any(cal_guard)) cal_best[cal_guard] <- NA_real_

    oos_predictions <- .oos_prediction_table(cal_test$date, cal_best,
                                             cal_test[[target_variable]],
                                             model_names, cal_wts,
                                             window_n = rep(n_trn, n_cal),
                                             ensemble = ensemble,
                                             guarded = cal_guard | .cv_guard_matrix(cv_dropped, nrow(cal_guard)),
                                             min_members = min_members, suite = !cv_dropped)
    # Calibration pool: the calibration rows whose date the user kept (all of
    # them by default); the others are in the record but score nothing.
    oos_dates <- cal_test$date
    pool_keep <- .calib_pool_keep(oos_dates, calib_pool)

    # Per-model config-level predictions at each calibration row.
    # Collected once and reused for both the cross-model pool (ensemble
    # multiplicative) and the within-model pool (per-model multiplicative).
    # Row-independent engines take row rr of the shared block predictions
    # (each configuration fitted once instead of once per calibration row);
    # all other engines keep the original single-row calls.
    cal_by_model <- lapply(seq_len(n_cal), function(rr) {
      lapply(seq_along(model_names), function(ll) {
        tryCatch({
            shared_ll <- cal_shared[[ll]]
            if (model_row_independent[ll] && !is.null(shared_ll)) {
              if (!is.null(shared_ll$config_preds)) {
                .topk_row_preds(shared_ll$config_preds, n_cal, rr)
              } else {
                # No tunable configs: the single best-config block prediction
                # is row-independent for these engines too.
                shared_ll$raw[rr]
              }
            } else {
              .topk_predictions(ll, cal_train, cal_test[rr, , drop = FALSE])$raw
            }
        }, error = function(e) {
          failed_fits <<- rbind(failed_fits, data.frame(date = cal_test$date[rr], .model_desc = model_names[ll],
                                                        stage = "top-k refit (calibration row)",
                                                        message = conditionMessage(e), stringsAsFactors = FALSE))
          NULL
        })
      })
    })
    if (any(cal_guard)) {
      for (rr in seq_len(n_cal)) for (ll in which(cal_guard[rr, ])) {
        if (is.list(cal_by_model[[rr]]) && length(cal_by_model[[rr]]) >= ll) cal_by_model[[rr]][[ll]] <- NA_real_
      }
    }
    cal_all_preds <- lapply(cal_by_model, function(l) unlist(l[!cv_dropped]))   # members only

    # Outer ensemble conformity scores (additive, for backward compatibility)
    cal_ens_all <- as.numeric(.ensemble_rows(cal_best, cal_wts, ensemble,
                                             cal_guard | .cv_guard_matrix(cv_dropped, nrow(cal_guard)), min_members))
    ok <- !is.na(cal_ens_all) & pool_keep
    if (sum(ok) > 0) {
      cal_ens     <- cal_ens_all[ok]
      conf_scores <- abs(cal_test[[target_variable]][ok] - cal_ens)
    } else {
      conf_scores <- numeric(0)
    }

    # Asymmetric multiplicative scores from the pseudo-population
    mult_scores_lower <- numeric(0)
    mult_scores_upper <- numeric(0)
    alpha <- 1 - conf_level
    for (rr in seq_len(n_cal)) {
      if (!pool_keep[rr]) next
      preds_rr <- cal_all_preds[[rr]]
      preds_rr <- preds_rr[!is.na(preds_rr)]
      if (length(preds_rr) < 3) next
      y_rr      <- cal_test[[target_variable]][rr]
      center_rr <- stats::median(preds_rr)
      h_lower   <- max(center_rr - stats::quantile(preds_rr, alpha / 2), spread_floor)
      h_upper   <- max(stats::quantile(preds_rr, 1 - alpha / 2) - center_rr, spread_floor)

      if (y_rr <= center_rr) {
        mult_scores_lower <- c(mult_scores_lower, (center_rr - y_rr) / h_lower)
        mult_scores_upper <- c(mult_scores_upper, 0)
      } else {
        mult_scores_lower <- c(mult_scores_lower, 0)
        mult_scores_upper <- c(mult_scores_upper, (y_rr - center_rr) / h_upper)
      }
    }

    # Per-model conformity scores from the best-config predictions (same
    # predictor as .pred; see the jackknife path). Retention is per model:
    # rows where model ll's own best-config prediction is finite. No top-K
    # fallback.
    model_conf_scores <- lapply(seq_along(model_names), function(ll) {
      ok_ll <- !is.na(cal_best[, ll]) & pool_keep
      if (sum(ok_ll) >= 5) {
        abs(cal_test[[target_variable]][ok_ll] - cal_best[ok_ll, ll])
      } else {
        numeric(0)
      }
    })

    # Per-model studentised (multiplicative) conformity scores
    model_mult_lower <- lapply(seq_along(model_names), function(x) numeric(0))
    model_mult_upper <- lapply(seq_along(model_names), function(x) numeric(0))
    if (individual_multiplicative) {
      alpha <- 1 - conf_level
      for (rr in seq_len(n_cal)) {
        if (!pool_keep[rr]) next
        by_model_rr <- cal_by_model[[rr]]
        if (!is.list(by_model_rr) || length(by_model_rr) == 0) next
        y_rr <- cal_test[[target_variable]][rr]
        for (ll in seq_along(model_names)) {
          preds_m <- by_model_rr[[ll]]
          preds_m <- preds_m[!is.na(preds_m)]
          if (length(preds_m) < 3) next
          center_m <- stats::median(preds_m)
          h_lo_m   <- max(center_m - stats::quantile(preds_m, alpha / 2), spread_floor)
          h_up_m   <- max(stats::quantile(preds_m, 1 - alpha / 2) - center_m, spread_floor)
          if (y_rr <= center_m) {
            model_mult_lower[[ll]] <- c(model_mult_lower[[ll]], (center_m - y_rr) / h_lo_m)
            model_mult_upper[[ll]] <- c(model_mult_upper[[ll]], 0)
          } else {
            model_mult_lower[[ll]] <- c(model_mult_lower[[ll]], 0)
            model_mult_upper[[ll]] <- c(model_mult_upper[[ll]], (y_rr - center_m) / h_up_m)
          }
        }
      }
    }
  }

  # --- Compute intervals at multiple confidence levels ------------------------
  # Conformity scores (conf_scores, mult_scores_*, model_conf_scores) are
  # computed once above. Only the quantile step varies by confidence level,
  # so the cost of additional levels is negligible.
  n_mult <- length(mult_scores_lower)

  # Full-sample pseudo-population spread for the nowcast point(s) (computed once),
  # per model and pooled across models.
  new_by_model <- tryCatch({
    lapply(seq_along(model_names), function(ll)
      .topk_predictions(ll, data_fit, data_by_model[[ll]])$raw)
  }, error = function(e) vector("list", length(model_names)))
  new_all_preds <- unlist(new_by_model[!cv_dropped])   # the Ensemble's pseudo-population: members only
  new_all_valid <- new_all_preds[!is.na(new_all_preds)]

  # Pre-sort scores for efficient quantile lookup
  sorted_gamma   <- if (n_mult >= 5) sort(pmax(mult_scores_lower, mult_scores_upper)) else NULL
  sorted_conf    <- if (length(conf_scores) >= 5) sort(conf_scores) else NULL
  sorted_model   <- lapply(model_conf_scores, function(s) if (length(s) >= 5) sort(s) else NULL)
  sorted_model_gamma <- lapply(seq_along(model_names), function(ll) {
    g <- pmax(model_mult_lower[[ll]], model_mult_upper[[ll]])
    if (length(g) >= 5) sort(g) else NULL
  })

  # A model with no usable calibration pool gets NA interval bounds at every
  # confidence level -- deliberately no fallback to another predictor's
  # scores or to the modeltime conformal_split band. Pool availability does
  # not depend on the confidence level: the multiplicative pool applies when
  # individual_multiplicative is enabled and its prerequisites hold
  # (mirroring the used_mult conditions inside the level loop); otherwise a
  # model needs at least 5 finite best-config scores. Warn once per call,
  # naming each affected model and its finite score count.
  model_mult_available <- vapply(seq_along(model_names), function(ll) {
    if (!isTRUE(individual_multiplicative)) return(FALSE)
    preds_m_new <- if (length(new_by_model) >= ll) new_by_model[[ll]] else NULL
    !is.null(sorted_model_gamma[[ll]]) && sum(!is.na(preds_m_new)) >= 3
  }, logical(1))
  model_no_scores <- !model_mult_available &
    vapply(sorted_model, is.null, logical(1))
  if (any(model_no_scores)) {
    warning("Fewer than 5 finite best-configuration calibration scores; ",
            "interval bounds are NA at every conf_level for: ",
            paste0(model_names[model_no_scores], " (",
                   vapply(model_conf_scores[model_no_scores], length,
                          integer(1)), ")", collapse = ", "),
            call. = FALSE)
  }

  multi_level_list <- list()

  for (cl in conf_levels) {
    alpha_cl <- 1 - cl

    # --- Per-model intervals at this level ---
    cal_cl <- nowcast_calibration
    for (ll in seq_along(model_names)) {
      mask <- cal_cl$.model_desc == model_names[ll]

      used_mult <- FALSE
      if (individual_multiplicative) {
        g_sorted    <- sorted_model_gamma[[ll]]
        preds_m_new <- if (length(new_by_model) >= ll) new_by_model[[ll]] else NULL
        preds_m_new <- preds_m_new[!is.na(preds_m_new)]
        if (!is.null(g_sorted) && length(preds_m_new) >= 3) {
          n_gm    <- length(g_sorted)
          q_idx   <- ceiling(cl * (n_gm + 1))
          gamma_m <- if (q_idx > n_gm) Inf else g_sorted[q_idx]

          center_m_new <- stats::median(preds_m_new)
          h_lo_m_new   <- max(center_m_new - stats::quantile(preds_m_new, alpha_cl / 2), spread_floor)
          h_up_m_new   <- max(stats::quantile(preds_m_new, 1 - alpha_cl / 2) - center_m_new, spread_floor)

          cal_cl$.conf_lo[mask] <- cal_cl$.value[mask] - gamma_m * h_lo_m_new
          cal_cl$.conf_hi[mask] <- cal_cl$.value[mask] + gamma_m * h_up_m_new
          used_mult <- TRUE
        }
      }

      if (!used_mult) {
        s <- sorted_model[[ll]]
        if (!is.null(s)) {
          n_ll      <- length(s)
          q_idx_ll  <- ceiling(cl * (n_ll + 1))
          conf_q_ll <- if (q_idx_ll > n_ll) Inf else s[q_idx_ll]
          cal_cl$.conf_lo[mask] <- cal_cl$.value[mask] - conf_q_ll
          cal_cl$.conf_hi[mask] <- cal_cl$.value[mask] + conf_q_ll
        } else {
          # Fewer than 5 finite best-config scores (see the warning above):
          # no defensible interval for this model. Do not silently keep the
          # modeltime conformal_split band computed at the primary level.
          cal_cl$.conf_lo[mask] <- NA_real_
          cal_cl$.conf_hi[mask] <- NA_real_
        }
      }
    }

    # --- Ensemble intervals at this level (multiplicative or additive) ---
    if (!is.null(sorted_gamma) && length(new_all_valid) >= 3) {
      q_idx      <- ceiling(cl * (n_mult + 1))
      gamma_star <- if (q_idx > n_mult) Inf else sorted_gamma[q_idx]

      center_new  <- stats::median(new_all_valid)
      h_lower_new <- max(center_new - stats::quantile(new_all_valid, alpha_cl / 2), spread_floor)
      h_upper_new <- max(stats::quantile(new_all_valid, 1 - alpha_cl / 2) - center_new, spread_floor)

      ens_lower <- ensemble_prediction - gamma_star * h_lower_new
      ens_upper <- ensemble_prediction + gamma_star * h_upper_new
    } else if (!is.null(sorted_conf)) {
      n_eff  <- length(sorted_conf)
      q_idx  <- ceiling(cl * (n_eff + 1))
      conf_q <- if (q_idx > n_eff) Inf else sorted_conf[q_idx]

      ens_lower <- ensemble_prediction - conf_q
      ens_upper <- ensemble_prediction + conf_q
    } else {
      ensemble_residuals <- data_tab[[target_variable]] - ensemble_prediction
      ens_lower <- ensemble_prediction +
        quantile(ensemble_residuals, (1 - cl) / 2, na.rm = TRUE)
      ens_upper <- ensemble_prediction +
        quantile(ensemble_residuals, cl + (1 - cl) / 2, na.rm = TRUE)
    }

    # Add ensemble row (use first model as template for dates/structure)
    ens_row <- cal_cl %>% dplyr::filter(.model_desc == model_names[1]) %>%
      dplyr::mutate(.model_desc = "Ensemble", .value = ensemble_prediction,
                    .conf_lo = ens_lower, .conf_hi = ens_upper)

    cal_cl <- rbind(cal_cl, ens_row) %>%
      dplyr::select(.model_desc, .index, .value, .conf_lo, .conf_hi) %>%
      dplyr::rename(date = .index, .pred = .value,
                    .pred_lower = .conf_lo, .pred_upper = .conf_hi)
    cal_cl$conf_level <- cl

    multi_level_list <- c(multi_level_list, list(cal_cl))
  }

  nowcast_calibration <- dplyr::bind_rows(multi_level_list)

  # If dependent variable was transformed in first-differences, create the nowcast in levels
  if(nowcast_fit$nonstat_depvar == 1){

    data_orig_target <- nowcast_fit$data_nowcast_orig[,c("date",target_variable)]  %>%
      dplyr::mutate(!!sym(paste0("l1",target_variable)) := dplyr::lag(!!sym(target_variable),order_by = date)) %>%
      dplyr::select(-!!sym(target_variable))

    nowcast_calibration <- nowcast_calibration %>% dplyr::inner_join(data_orig_target, by = "date")

    for(jj in unique(nowcast_calibration$.model_desc)){
      for(cc in conf_levels){

        pred.nowcast <- nowcast_calibration[nowcast_calibration$.model_desc == jj &
                                            nowcast_calibration$conf_level == cc,]
        for(ll in 1:nrow(pred.nowcast)){
          if(is.na(pred.nowcast[ll, paste0("l1",target_variable)]) && ll > 1){
            pred.nowcast[ll, paste0("l1",target_variable)] <- pred.nowcast[ll - 1, paste0("l1",target_variable)] + pred.nowcast$.pred[ll]
          }
        }

        pred.nowcast <- pred.nowcast %>%
          dplyr::mutate(.pred = .pred + !!sym(paste0("l1",target_variable))) %>%
          dplyr::mutate(.pred_lower = .pred_lower + !!sym(paste0("l1",target_variable))) %>%
          dplyr::mutate(.pred_upper = .pred_upper + !!sym(paste0("l1",target_variable)))

        nowcast_calibration[nowcast_calibration$.model_desc == jj &
                            nowcast_calibration$conf_level == cc,] <- pred.nowcast
      }
    }

    nowcast_calibration <- nowcast_calibration %>%
                              dplyr::select(c(.model_desc,date,.pred,.pred_lower,.pred_upper,conf_level))
  }

  attr(nowcast_calibration, "oos_predictions") <- oos_predictions
  attr(nowcast_calibration, "calibration_pool") <- data.frame(date = oos_dates, in_pool = pool_keep)
  if (is.null(guard_rows)) {
    guard_rows <- data.frame(date = as.Date(character(0)), .model_desc = character(0), .pred = numeric(0),
                             center = numeric(0), threshold = numeric(0), stage = character(0),
                             set_aside = logical(0), stringsAsFactors = FALSE)
  }
  rownames(guard_rows) <- NULL
  attr(nowcast_calibration, "refit_check") <- refit_check
  # The full-sample fits behind the table, for the Shapley decompositions of
  # the top-ranked models in macroNowcast() (0.0.9.8), which asks for them
  # with `keep_fits = TRUE` and strips the attribute before storing the
  # table. Not attached otherwise (0.0.9.9): the fits carry their timings,
  # so two otherwise identical tables would not compare equal.
  if (isTRUE(keep_fits))
    attr(nowcast_calibration, "model_fits") <- stats::setNames(all_best_results, model_names)
  attr(nowcast_calibration, "guarded") <- guard_rows
  attr(nowcast_calibration, "cv_guard") <- cv_guard
  attr(nowcast_calibration, "ensemble_members") <- attr(oos_predictions, "members_missing")
  attr(nowcast_calibration, "failed_fits") <- if (is.null(failed_fits)) {
    data.frame(date = as.Date(character(0)), .model_desc = character(0), stage = character(0),
               message = character(0), stringsAsFactors = FALSE)
  } else failed_fits

  return(nowcast_calibration)

}
