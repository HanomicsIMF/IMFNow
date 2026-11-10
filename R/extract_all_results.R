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
  xreg_train <- .extract_xreg_impl(train_data, target_variable)
  xreg_test  <- .extract_xreg_impl(test_data, target_variable)
  h <- nrow(test_data)
  # Try ARIMAX; fall back to ARIMA without xreg on failure
  fit_auto <- tryCatch(
    forecast::auto.arima(train_data[[target_variable]], xreg = xreg_train,
                         seasonal = FALSE, D = 0, ic = "bic"),
    error = function(e) forecast::auto.arima(train_data[[target_variable]],
                                              seasonal = FALSE, D = 0, ic = "bic")
  )
  ar_ord <- forecast::arimaorder(fit_auto)
  has_xreg <- !is.null(xreg_train) && !is.null(fit_auto$xreg)
  # forecast::Arima() (not stats::arima()) so that the regressor matrix is
  # stored in the fitted object. With stats::arima(), forecast() has to
  # re-evaluate the `xreg` expression recorded in the model call inside its
  # own frame, which fails for anything but a global object; the ARIMAX
  # prediction then errored in every calibration window (0.0.5.x).
  xr_train <- if (has_xreg) xreg_train else NULL
  xr_test  <- if (has_xreg) xreg_test  else NULL
  fit <- tryCatch(
    forecast::Arima(train_data[[target_variable]], order = ar_ord,
                    xreg = xr_train, method = "CSS"),
    error = function(e) {
      xr_test <<- NULL
      forecast::Arima(train_data[[target_variable]], order = ar_ord, method = "CSS")
    }
  )
  as.numeric(forecast::forecast(fit, h = h, xreg = xr_test)$mean)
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

    # Fit each model's top-K configurations once for this window; the shared
    # fits provide the within-model ensemble (weighted), the config-level
    # pseudo-population (raw), and, where the select_best() configuration is
    # unambiguously identified, the best-config prediction.
    jk_shared <- tryCatch({
      lapply(seq_along(model_names), function(ll)
        .topk_predictions_impl(ll, jk_train, jk_test, model_names,
                               model_configs, best_config_info,
                               target_variable, seed))
    }, error = function(e) NULL)

    # Within-model ensemble predictions (for per-model conformity scores)
    jk_within <- if (is.null(jk_shared)) rep(NA_real_, length(model_names)) else
      sapply(jk_shared, function(x) x$weighted)

    # Best-config predictions (for the outer ensemble conformity scores and
    # the per-model conformity scores); models whose
    # select_best() configuration could not be reused fall back to the
    # original refit. Errors are caught per model, so one model's failing
    # refit yields NA for that model only and every other model's prediction
    # survives. The ensemble score gates test all(!is.na(jk_best)), so a
    # window with any failure is excluded from the ensemble pools exactly as
    # it was when a single error invalidated the whole vector.
    jk_best <- sapply(seq_along(model_names), function(ll) {
      tryCatch({
        b <- if (is.null(jk_shared)) NULL else jk_shared[[ll]]$best
        if (is.null(b)) {
          .best_config_fit_impl(ll, jk_train, jk_test, model_names,
                                model_configs, best_config_info,
                                target_variable, seed)
        } else b
      }, error = function(e) NA_real_)
    })

    # Per-model config-level predictions at this cal point
    jk_by_model <- if (is.null(jk_shared)) vector("list", length(model_names)) else
      lapply(jk_shared, function(x) x$raw)

    list(tt = tt, within = jk_within, best = jk_best, by_model = jk_by_model)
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
#' @return Data frame with columns `date`, `.model_desc`, `.pred_oos`,
#'   `actual`, `window_n`; zero rows when nothing was calibrated.
#' @keywords internal
#' @noRd
.oos_prediction_table <- function(dates, best_mat, actual, model_names,
                                  cal_wts, window_n) {
  empty <- data.frame(date = as.Date(character(0)),
                      .model_desc = character(0), .pred_oos = numeric(0),
                      actual = numeric(0), window_n = integer(0),
                      stringsAsFactors = FALSE)
  if (length(dates) == 0L) return(empty)
  best_mat <- matrix(best_mat, nrow = length(dates))
  out <- lapply(seq_along(model_names), function(ll) {
    data.frame(date = dates, .model_desc = model_names[ll],
               .pred_oos = as.numeric(best_mat[, ll]), actual = actual,
               window_n = as.integer(window_n), stringsAsFactors = FALSE)
  })
  complete <- stats::complete.cases(best_mat)
  if (any(complete)) {
    ens <- as.numeric(best_mat[complete, , drop = FALSE] %*% cal_wts)
    out[[length(out) + 1L]] <- data.frame(
      date = dates[complete], .model_desc = "Ensemble", .pred_oos = ens,
      actual = actual[complete], window_n = as.integer(window_n[complete]),
      stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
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
#'
#' @return A data frame containing the calibrated forecasts and their corresponding confidence
#' intervals at each requested confidence level. The \code{conf_level} column identifies the level.
#' The attribute \code{"oos_predictions"} holds the out-of-sample predictions
#' made for every model (and the Ensemble) at each conformal calibration point:
#' a data frame with columns \code{date}, \code{.model_desc}, \code{.pred_oos},
#' \code{actual} and \code{window_n} (training observations behind the
#' prediction). Each prediction comes from a model refitted on data strictly
#' before its date (expanding windows with \code{conf_method = "jackknife"},
#' the first temporal half with \code{"split"}). \code{\link{macroNowcast}}
#' stores this table as \code{nowcast_oos}, and \code{\link{outputNowcast}}
#' uses it as the loss input of the Model Confidence Set. When the target was
#' differenced the values are in first differences.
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
                                top_k = 10L){

  # Ensure the primary conf_level is included in the set
  conf_levels <- sort(unique(c(conf_levels, conf_level)))

  conf_method <- match.arg(conf_method)

  metric_select <- nowcast_fit$metric

  data     <- nowcast_fit$data_nowcast
  data_fit <- data %>% na.omit()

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

  ## Predictions for all models, changing depending on whether we have lagged values of y in the explanatory variables
  if(nowcast_fit$lags_y > 0 & (nrow(data) - nrow(data_fit))>1){

    nowcast_calibration <- IMFNow::recursive_nowcast(mdltime_table = model_table_all, data_train = data_fit, data_test = data %>% dplyr::filter(is.na(!!sym(target_variable))), depvar = target_variable,
                                                model_names, FORECAST_HORIZON = nrow(data) - nrow(data_fit), conf_level = conf_level, seed = nowcast_fit$seed)

  } else {

    # Calibrate and forecast each model individually with the same seed,
    # so conformal_split uses the same RNG state as in macroNowcast
    nowcast_calibration <- NULL
    for(ll in 1:length(model_names)){
      set.seed(nowcast_fit$seed)
      calibration_single <- model_table_all[ll,] %>%
          modeltime::modeltime_calibrate(new_data = data, quiet = FALSE)

      forecast_single <- calibration_single %>%
          modeltime::modeltime_forecast(new_data = data, actual_data = data_fit,
                                        conf_interval = conf_level, conf_method = "conformal_split") %>%
            dplyr::filter(.key == "prediction")

      forecast_single$.model_desc <- model_names[ll]
      nowcast_calibration <- rbind(nowcast_calibration, forecast_single)
    }
  }

  if(sum(grepl("_AR",model_names))>0){ tryCatch({
      # Reprocess nowcasts predictions for the ARIMA/ARIMAX model.
      # Extract exogenous regressors (all predictors except date and target).
      xreg_cols <- setdiff(names(data_fit), c("date", target_variable))
      xreg_fit  <- if (length(xreg_cols) > 0) as.matrix(data_fit[, xreg_cols]) else NULL

      # Fit on full sample; fall back to no xreg if ARIMAX fails
      refit_best_model <- tryCatch(
        forecast::auto.arima(data_fit[,target_variable], xreg = xreg_fit,
                             seasonal = FALSE, D = 0, ic = "bic"),
        error = function(e) {
          forecast::auto.arima(data_fit[,target_variable],
                               seasonal = FALSE, D = 0, ic = "bic")
        }
      )
      # Check if the fitted model actually used xreg
      has_xreg_ar <- !is.null(xreg_fit) && !is.null(refit_best_model$xreg)
      if (!has_xreg_ar) xreg_fit <- NULL

      best_order_ar <- forecast::arimaorder(refit_best_model)

      arima_forecast_fun <- function(x, xreg_train, xreg_new, h, level) {
        # forecast::Arima() stores xreg in the object (see .ar_predict_impl)
        fit <- forecast::Arima(x, order = best_order_ar, xreg = xreg_train, method = "CSS")
        forecast::forecast(fit, h = h, level = level, xreg = xreg_new)
      }

      # Rolling forecasts with expanding window; skip windows that fail
      rolling_forecast_ar <- sapply(seq(10,nrow(data_fit),1), function(u){
        tryCatch({
          rows <- max(1,(u - 24 + 1)):u
          eval_y <- data_fit[rows, target_variable]
          eval_xreg <- if (has_xreg_ar) xreg_fit[rows, , drop = FALSE] else NULL
          h_val <- ifelse(u != nrow(data_fit), 1, nrow(data) - nrow(data_fit))
          if (has_xreg_ar && h_val > 0) {
            fcast_rows <- (u + 1):min(u + h_val, nrow(data))
            xreg_all <- as.matrix(data[, xreg_cols])
            xreg_new <- xreg_all[fcast_rows, , drop = FALSE]
          } else {
            xreg_new <- NULL
          }
          arima_forecast_fun(x = eval_y, xreg_train = eval_xreg,
                             xreg_new = xreg_new, h = h_val, level = conf_level)
        }, error = function(e) {
          # Fall back to univariate ARIMA for this window
          rows <- max(1,(u - 24 + 1)):u
          eval_y <- data_fit[rows, target_variable]
          h_val <- ifelse(u != nrow(data_fit), 1, nrow(data) - nrow(data_fit))
          fit <- forecast::Arima(eval_y, order = best_order_ar, method = "CSS")
          forecast::forecast(fit, h = h_val, level = conf_level)
        })},
        simplify = FALSE)

      prediction_data <- data.frame(data$date[11:nrow(data)],
                                    do.call(rbind,lapply(rolling_forecast_ar,function(x) cbind(x$mean,x$lower,x$upper))))
      names(prediction_data) <- c(".index",".value",".conf_lo",".conf_hi")

      # Replace in the main dataset
      nowcast_calibration[nowcast_calibration$.model_desc == "normalized_AR" & nowcast_calibration$.key == "prediction" & nowcast_calibration$.index %in% prediction_data$.index,c(".value",".conf_lo",".conf_hi"),] <- prediction_data[,2:ncol(prediction_data)]
      }, error = function(e) NULL) # Silently skip AR rolling forecast if it fails entirely
      }

  # Now create a model ensemble nowcast. Notice that weights are defined differently depending on the metric.
  ##  - If metric measures concordance (ccc, rsq), higher metric, better model, then models with higher values should get better results
  ##  - If metric measures accuracy (rmse, mae, etc...) lower metric, better model, then models with lower values should get better results
  if(isTRUE(weights)){
      weighted_ensemble <- function(mean, metric) {
          if(metric %in% c("ccc","rsq")){
             mean <- ifelse(mean > 0, mean, 0)
             s <- sum(mean)
             weights_loss <- if (s > 0) mean / s else rep(1 / length(mean), length(mean))
          } else {
            inv_mean <- ifelse(mean > 0, 1 / mean, 0)
            s <- sum(inv_mean)
            weights_loss <- if (s > 0) inv_mean / s else rep(1 / length(mean), length(mean))
          }
          return(weights_loss)
      }

      metric_weights <- nowcast_fit$table_all_ranked$data %>% dplyr::select(c(wflow_id,mean,std_err)) %>%
                              dplyr::filter(wflow_id %in% model_names) %>%
                                  dplyr::mutate(weights = weighted_ensemble(mean, nowcast_fit$metric))
  } else {

    metric_weights <- nowcast_fit$table_all_ranked$data %>% dplyr::select(c(wflow_id,mean,std_err)) %>%
       dplyr::filter(wflow_id %in% model_names) %>%
          dplyr::mutate(weights = 1 / dplyr::n())

  }

  tab_pred_wide <- nowcast_calibration %>% dplyr::select(c(.index,.model_desc,.value)) %>%
                          tidyr::pivot_wider(names_from = .model_desc, values_from = .value)

  order_vars <- sapply(metric_weights$wflow_id,function(x) which(x == colnames(tab_pred_wide)[-1]))
  ensemble_prediction <- apply(t(kronecker(metric_weights$weights,array(1,c(1,nrow(tab_pred_wide))))) * tab_pred_wide[,order_vars+1],1,sum)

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
    jk_windows <- if (isTRUE(n_workers > 1)) {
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

    # Out-of-sample prediction record (one row per window) for the MCS loss
    # inputs: the same best-config predictions that feed the conformity scores.
    oos_best <- matrix(NA_real_, nrow = length(jk_idx), ncol = length(model_names))
    oos_dates <- data_fit$date[jk_idx]
    oos_actual <- data_fit[[target_variable]][jk_idx]

    for (win in jk_windows) {
      tt          <- win$tt
      jk_within   <- win$within
      jk_best     <- win$best
      jk_by_model <- win$by_model
      jk_all      <- unlist(jk_by_model)

      y_tt <- data_fit[[target_variable]][tt]
      oos_best[match(tt, jk_idx), ] <- as.numeric(jk_best)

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

      if (all(!is.na(jk_best))) {
        jk_ens <- sum(jk_best * cal_wts)
        # Additive conformity score (kept for backward compatibility)
        conf_scores <- c(conf_scores, abs(y_tt - jk_ens))
      }

      # Asymmetric multiplicative scores from the pseudo-population
      jk_all_valid <- jk_all[!is.na(jk_all)]
      if (length(jk_all_valid) >= 3 && all(!is.na(jk_best))) {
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
                                             window_n = jk_idx - 1L)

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
               error = function(e) NULL)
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
      }, error = function(e) rep(NA_real_, n_cal))
    }

    oos_predictions <- .oos_prediction_table(cal_test$date, cal_best,
                                             cal_test[[target_variable]],
                                             model_names, cal_wts,
                                             window_n = rep(n_trn, n_cal))

    # Per-model config-level predictions at each calibration row.
    # Collected once and reused for both the cross-model pool (ensemble
    # multiplicative) and the within-model pool (per-model multiplicative).
    # Row-independent engines take row rr of the shared block predictions
    # (each configuration fitted once instead of once per calibration row);
    # all other engines keep the original single-row calls.
    cal_by_model <- lapply(seq_len(n_cal), function(rr) {
      tryCatch({
        lapply(seq_along(model_names), function(ll) {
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
        })
      }, error = function(e) vector("list", length(model_names)))
    })
    cal_all_preds <- lapply(cal_by_model, unlist)

    # Outer ensemble conformity scores (additive, for backward compatibility)
    ok <- complete.cases(cal_best)
    if (sum(ok) > 0) {
      cal_ens     <- as.numeric(cal_best[ok, , drop = FALSE] %*% cal_wts)
      conf_scores <- abs(cal_test[[target_variable]][ok] - cal_ens)
    } else {
      conf_scores <- numeric(0)
    }

    # Asymmetric multiplicative scores from the pseudo-population
    mult_scores_lower <- numeric(0)
    mult_scores_upper <- numeric(0)
    alpha <- 1 - conf_level
    for (rr in seq_len(n_cal)) {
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
      ok_ll <- !is.na(cal_best[, ll])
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
      .topk_predictions(ll, data_fit, data)$raw)
  }, error = function(e) vector("list", length(model_names)))
  new_all_preds <- unlist(new_by_model)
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
      ensemble_residuals <- data[[target_variable]] - ensemble_prediction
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

  return(nowcast_calibration)

}
