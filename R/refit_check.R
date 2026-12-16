# =============================================================================
# Refit consistency check (0.0.8.4): the in-sample error of
# each model's fit over the fitted sample against the cross-validated error
# of its selected configuration. See the section "Refit consistency check"
# of ?extract_all_results.
# =============================================================================

.empty_refit_check <- function() {
  data.frame(.model_desc = character(0), metric = character(0), cv = numeric(0),
             insample = numeric(0), ratio = numeric(0), sd_fitted = numeric(0),
             constant = logical(0), k = numeric(0), flagged = logical(0),
             stringsAsFactors = FALSE)
}

# `table` is the prediction table of the models (`.model_desc`, `.index`,
# `.value`, one row per model and date, in the fitted units); `data_fit` the
# fitted sample; `ranked` the tuning table (`$data` with `wflow_id` and
# `mean`, the cross-validated metric of the selected configuration).
.refit_check <- function(table, data_fit, target, model_names, ranked, metric, k = 3) {
  out <- .empty_refit_check()
  if (!is.data.frame(table) || nrow(table) == 0L || !is.data.frame(data_fit) || nrow(data_fit) == 0L) return(out)
  cv_tab <- tryCatch(as.data.frame(ranked$data)[, c("wflow_id", "mean")], error = function(e) NULL)
  metric <- if (is.null(metric)) "rmse" else as.character(metric)[1]
  use <- if (metric %in% c("rmse", "mae")) metric else "rmse"
  err_fun <- if (use == "mae") function(e) mean(abs(e)) else function(e) sqrt(mean(e^2))
  y <- data_fit[[target]]
  floor_sd <- stats::sd(y, na.rm = TRUE) * 0.01
  k_num <- suppressWarnings(as.numeric(k))[1]
  flag_on <- is.finite(k_num) && k_num > 0
  rows <- lapply(model_names, function(m) {
    tm <- table[table$.model_desc == m, , drop = FALSE]
    idx <- match(as.Date(data_fit$date), as.Date(tm$.index))
    fitted <- as.numeric(tm$.value)[idx]
    ok <- is.finite(fitted) & is.finite(y)
    insample <- if (sum(ok) >= 2L) err_fun(fitted[ok] - y[ok]) else NA_real_
    sd_fit <- if (sum(ok) >= 2L) stats::sd(fitted[ok]) else NA_real_
    cv <- if (is.null(cv_tab)) NA_real_ else suppressWarnings(as.numeric(cv_tab$mean[match(m, cv_tab$wflow_id)]))
    ratio <- if (metric %in% c("rmse", "mae") && is.finite(cv) && cv > 0 && is.finite(insample)) insample / cv else NA_real_
    constant <- is.finite(sd_fit) && is.finite(floor_sd) && floor_sd > 0 && sd_fit < floor_sd
    flagged <- flag_on && ((is.finite(ratio) && ratio > k_num) || isTRUE(constant))
    data.frame(.model_desc = m, metric = use, cv = cv, insample = insample, ratio = ratio,
               sd_fitted = sd_fit, constant = constant, k = if (flag_on) k_num else NA_real_,
               flagged = flagged, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
