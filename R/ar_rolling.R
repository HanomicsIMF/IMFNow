# The ARIMAX regressor matrix and the rolling ARIMAX forecasts of the
# prediction table (internal). Shared by macroNowcast() (the best model's
# table when the AR is selected) and extract_all_results() (the AR row of the
# table of all models), which until 0.0.8.1 carried two copies of the block.

# The regressor columns an ARIMAX fit can use: those that vary over the
# fitted rows and are not collinear with the others (or the intercept).
# forecast::auto.arima() refuses a rank-deficient regressor matrix outright,
# so a pegged exchange rate (a column of zeros in the fitted units) or two
# identical series used to cost the ARIMAX in every window; dropping them
# here keeps the other regressors. Returns the names (column order kept),
# character(0) for nothing usable.
.xreg_cols_keep <- function(x) {
  if (is.null(x) || length(dim(x)) != 2L || ncol(x) == 0L) return(character(0))
  cols <- colnames(x)
  if (is.null(cols)) cols <- colnames(x) <- paste0("x", seq_len(ncol(x)))
  varies <- vapply(seq_len(ncol(x)), function(j) {
    v <- x[, j]; v <- v[is.finite(v)]
    length(v) > 1L && diff(range(v)) > 0
  }, logical(1))
  keep <- cols[varies]
  if (length(keep) > 1L) {
    m  <- cbind(1, x[, keep, drop = FALSE])
    ok <- stats::complete.cases(m)
    if (sum(ok) > 1L) {
      q <- qr(m[ok, , drop = FALSE])
      independent <- setdiff(q$pivot[seq_len(q$rank)], 1L) - 1L
      keep <- keep[sort(independent)]
    }
  }
  keep
}

# Rolling ARIMAX forecasts over the fitted sample and the nowcast rows, for
# the prediction table. The order is chosen once by auto.arima() on all of
# `data_fit` (ARIMAX on the usable regressors, univariate when that fails);
# each window `u` (from `roll_start` to the last fitted row) refits that
# order by CSS on the last `window` fitted rows and forecasts the next fitted
# row (or, from the last window, the nowcast rows: the rows of `data` after
# the last fitted date). A window whose ARIMAX forecast fails (regressors
# missing at the forecast date, a singular fit) falls back to the univariate
# model of the same order.
#
# `data` holds every row in date order, `data_fit` its complete rows (the
# rows the models were fitted on), `xreg_all` the regressor matrix aligned
# with the rows of `data` (NULL for none). Labels come from the dates the
# windows predict: `data_fit$date[u + 1]` and the nowcast dates, never from
# row positions in `data`, so rows dropped before or inside the fitted
# sample do not shift them.
#
# Returns a data frame with `.index` (Date), `.value`, `.conf_lo`, `.conf_hi`
# at `conf_level`; zero rows when fewer than `roll_start` + 1 fitted rows.
.ar_rolling_table <- function(data, data_fit, target, xreg_all = NULL, conf_level = 0.9,
                              roll_start = 10L, window = 24L) {
  empty <- data.frame(.index = as.Date(character(0)), .value = numeric(0),
                      .conf_lo = numeric(0), .conf_hi = numeric(0))
  n_fit <- nrow(data_fit)
  if (n_fit <= roll_start) return(empty)
  y_fit    <- data_fit[[target]]
  fit_rows <- match(data_fit$date, data$date)
  xreg_fit_all <- if (!is.null(xreg_all)) xreg_all[fit_rows, , drop = FALSE] else NULL
  keep     <- .xreg_cols_keep(xreg_fit_all)
  xreg_fit <- if (length(keep)) xreg_fit_all[, keep, drop = FALSE] else NULL
  xreg_new <- if (length(keep)) xreg_all[, keep, drop = FALSE] else NULL

  refit <- NULL
  if (!is.null(xreg_fit)) {
    refit <- tryCatch(forecast::auto.arima(y_fit, xreg = xreg_fit, seasonal = FALSE, D = 0, ic = "bic"),
                      error = function(e) NULL)
  }
  has_x <- !is.null(refit) && !is.null(refit$xreg)
  if (is.null(refit)) refit <- forecast::auto.arima(y_fit, seasonal = FALSE, D = 0, ic = "bic")
  ord <- forecast::arimaorder(refit)

  nowcast_rows <- which(data$date > max(data_fit$date))
  out <- lapply(seq.int(roll_start, n_fit), function(u) {
    rows <- max(1L, u - window + 1L):u
    if (u < n_fit) {
      pred_dates <- data_fit$date[u + 1L]
      pred_rows  <- match(pred_dates, data$date)
    } else {
      pred_rows  <- nowcast_rows
      pred_dates <- data$date[pred_rows]
    }
    h <- length(pred_rows)
    if (h == 0L) return(NULL)
    fc <- NULL
    if (has_x) {
      fc <- tryCatch({
        fit <- forecast::Arima(y_fit[rows], order = ord, xreg = xreg_fit[rows, , drop = FALSE], method = "CSS")
        forecast::forecast(fit, h = h, level = conf_level, xreg = xreg_new[pred_rows, , drop = FALSE])
      }, error = function(e) NULL)
    }
    if (is.null(fc)) {
      fit <- forecast::Arima(y_fit[rows], order = ord, method = "CSS")
      fc  <- forecast::forecast(fit, h = h, level = conf_level)
    }
    data.frame(.index = pred_dates, .value = as.numeric(fc$mean),
               .conf_lo = as.numeric(fc$lower), .conf_hi = as.numeric(fc$upper))
  })
  out <- do.call(rbind, out)
  if (is.null(out)) empty else out
}

# Whether a workflow_map() result stands for a failed tuning: a try-error,
# an empty result (the workflow was skipped), or a tuning result without a
# single finite metric (every fit failed inside the resamples, which
# collect_metrics() reports as "All models failed").
.tuning_result_failed <- function(r) {
  if (inherits(r, "try-error") || length(r) == 0L) return(TRUE)
  m <- tryCatch(tune::collect_metrics(r), error = function(e) NULL)
  is.null(m) || nrow(m) == 0L || !any(is.finite(m$mean))
}

# The message of a failed workflow_map() result: the condition of a
# try-error, the first note of a tuning result whose fits all failed, or a
# note that the workflow was skipped without one.
.result_error_message <- function(r) {
  if (inherits(r, "try-error")) {
    cond <- attr(r, "condition")
    if (!is.null(cond)) return(conditionMessage(cond))
    return(trimws(as.character(r)))
  }
  if (length(r) > 0L && ".notes" %in% names(r)) {
    notes <- tryCatch(do.call(rbind, r$.notes), error = function(e) NULL)
    if (is.data.frame(notes) && nrow(notes) > 0L && "note" %in% names(notes)) {
      return(paste0("every fit failed in the resamples; first note: ",
                    trimws(gsub("\\s+", " ", notes$note[1]))))
    }
    return("every fit failed in the resamples (run with verbose = TRUE for the notes)")
  }
  "no result (the workflow was skipped by workflow_map(); run with verbose = TRUE to see why)"
}
