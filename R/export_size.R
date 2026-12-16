# =============================================================================
# Export-size check before the calibration windows are dispatched to
# parallel workers. The windows' globals are the
# fitted sample and the tuning metadata of the selected and top-K
# configurations. future refuses an export above getOption(
# "future.globals.maxSize") with an error that used to end the interval
# step; the check below measures the export the way future does
# (utils::object.size()) and, when the option is finite and exceeded,
# runs the windows sequentially with a warning instead. The option is
# unlimited by default since future 1.75.0 (500 MiB on some paths before),
# so the check matters when a limit is set.
# =============================================================================

# The size in bytes of the objects exported to the workers.
.export_size <- function(globals) {
  tryCatch(as.numeric(utils::object.size(globals)), error = function(e) NA_real_)
}

# Whether an export of `size` bytes is within `limit` (NA size or an
# infinite or missing limit: yes).
.export_within_limit <- function(size, limit) {
  if (is.null(limit) || !is.finite(limit) || is.na(size)) return(TRUE)
  size <= limit
}

.format_bytes <- function(x) {
  if (!is.finite(x)) return(as.character(x))
  if (x >= 1024^3) return(sprintf("%.1f GB", x / 1024^3))
  if (x >= 1024^2) return(sprintf("%.1f MB", x / 1024^2))
  sprintf("%.0f kB", x / 1024)
}
