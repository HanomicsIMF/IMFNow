# The calibration-pool option of the conformal intervals (internal).
#
# Every band of the package is calibrated on the absolute out-of-sample errors
# of its predictor over the expanding-window (or split-block) record. The pool
# can be restricted to a part of that record: `calib_exclude` drops the dates
# in a closed range (the pandemic quarters, say), `calib_start` drops the
# dates before a date; the two combine. Only the pool changes: the quantile
# rule with its finite-sample correction, the record itself (`nowcast_oos`),
# the weights of the AR-anchored nowcast and every point prediction stay as
# they are. See the "Calibration pool" section of ?extract_all_results.

# Validate the two arguments: a list with `exclude` (a Date vector of length
# 2, or NULL) and `start` (a single Date, or NULL).
.calib_pool_spec <- function(calib_exclude = NULL, calib_start = NULL) {
  as_dates <- function(x, what) {
    d <- tryCatch(as.Date(x), error = function(e) NULL)
    if (is.null(d) || anyNA(d)) {
      stop("`", what, "` must hold dates (class Date, or strings as.Date() reads).", call. = FALSE)
    }
    d
  }
  exclude <- NULL
  if (!is.null(calib_exclude)) {
    if (length(calib_exclude) != 2L) {
      stop("`calib_exclude` must be a range of two dates: c(first, last) of the dates to drop ",
           "from the calibration pool.", call. = FALSE)
    }
    exclude <- as_dates(calib_exclude, "calib_exclude")
    if (exclude[1] > exclude[2]) {
      stop("`calib_exclude`: the first date (", format(exclude[1]), ") is after the last (",
           format(exclude[2]), ").", call. = FALSE)
    }
  }
  start <- NULL
  if (!is.null(calib_start)) {
    if (length(calib_start) != 1L) stop("`calib_start` must be a single date.", call. = FALSE)
    start <- as_dates(calib_start, "calib_start")
  }
  list(exclude = exclude, start = start)
}

# Which of `dates` are in the pool under `spec` (from .calib_pool_spec()).
.calib_pool_keep <- function(dates, spec) {
  dates <- as.Date(dates)
  keep <- rep(TRUE, length(dates))
  if (!is.null(spec$exclude)) keep <- keep & !(dates >= spec$exclude[1] & dates <= spec$exclude[2])
  if (!is.null(spec$start))   keep <- keep & dates >= spec$start
  keep
}
