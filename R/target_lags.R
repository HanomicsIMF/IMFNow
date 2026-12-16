# =============================================================================
# The target's lag columns on the nowcast rows (lags_y > 0).
#
# macroNowcast() adds the columns l1<target>, l2<target>, ... with
# timetk::tk_augment_lags(); on the nowcast rows (target NA) a lag cell is
# NA whenever the date it points to is itself a nowcast row. Until 0.0.8.2
# those cells were handled by recursive_nowcast(), which assumed one lag
# column per forecast step (it wrote l2<target>, l3<target>, ... that did
# not exist, failing beyond two nowcast rows) and returned a table of a
# different shape from the single-row path (the interval step then failed
# on the Ensemble rows). The helpers below fill the cells once, model by
# model, from the target's history and the model's own predictions of the
# earlier nowcast rows; the callers then take the single-row path on the
# filled data, whatever the number of nowcast rows.
# =============================================================================

# The names of the target's lag columns, in lag order.
.target_lag_cols <- function(depvar, lags_y) {
  lags_y <- as.integer(lags_y)
  if (is.na(lags_y) || lags_y < 1L) return(character(0))
  paste0("l", seq_len(lags_y), depvar)
}

# Fill the target's lag columns of the nowcast rows of `data` (rows whose
# target is NA, in date order) from the target's history and, where a lag
# points to an earlier nowcast row, from `predict_fun(row)`, the model's own
# prediction of that row made once its lag cells are filled. Only cells
# that are NA are written. Returns `data` with the cells filled and, as the
# attribute "recursive_predictions", the predictions used (a data frame
# with `date` and `.pred`; NULL when no prediction was needed). Without lag
# columns, or with no nowcast row, `data` is returned unchanged.
.fill_target_lags <- function(data, depvar, lags_y, predict_fun) {
  lag_cols <- .target_lag_cols(depvar, lags_y)
  lag_cols <- lag_cols[lag_cols %in% names(data)]
  if (length(lag_cols) == 0L || !depvar %in% names(data)) return(data)
  y   <- data[[depvar]]
  now <- which(is.na(y))
  if (length(now) == 0L) return(data)
  if ("date" %in% names(data) && is.unsorted(data$date)) {
    stop("`data` must be in date order to fill the target's lag columns.", call. = FALSE)
  }
  y_work <- y
  used   <- NULL
  last   <- max(now)
  for (i in now) {
    for (k in seq_along(lag_cols)) {
      if (i - k >= 1L && is.na(data[[lag_cols[k]]][i])) {
        data[[lag_cols[k]]][i] <- y_work[i - k]
      }
    }
    # A later nowcast row within reach of the lags needs this row's value.
    if (i < last && any((i + seq_along(lag_cols)) %in% now)) {
      p <- predict_fun(data[i, , drop = FALSE])
      p <- suppressWarnings(as.numeric(p))[1]
      y_work[i] <- p
      used <- rbind(used, data.frame(date = if ("date" %in% names(data)) data$date[i] else i,
                                     .pred = p))
    }
  }
  attr(data, "recursive_predictions") <- used
  data
}

# The same, with a fitted workflow or modeltime model: the prediction of a
# row is `predict(fit, new_data = row)$.pred`.
.fill_target_lags_model <- function(fit, data, depvar, lags_y) {
  if (is.null(fit) || length(.target_lag_cols(depvar, lags_y)) == 0L) return(data)
  .fill_target_lags(data, depvar, lags_y, function(row) {
    stats::predict(fit, new_data = row)$.pred
  })
}
