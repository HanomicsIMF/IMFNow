# The out-of-sample record on the scale of the target's levels, the note on
# where each model's record starts, and the note on the rows the predictors
# cost at the start of the sample (internal; 0.0.8.1).

# Adds `.pred_level` and `actual_level` to the out-of-sample record. The
# record (`.pred_oos`, `actual`) is on the fitted scale, first differences
# when the target was differenced; the level at a record date is the
# difference plus the target's observed level at the previous date, which is
# known at every record date. When the target was not differenced the two
# new columns repeat `.pred_oos` and `actual`. `data_levels` is the data as
# supplied, with the target in levels and a `date` column; `rec` is any
# table with `date` and `.pred_oos` (and `actual`) columns, so the
# benchmark and anchored rows take the same columns.
.record_levels <- function(rec, data_levels, depvar, nonstat_depvar) {
  if (!is.data.frame(rec) || nrow(rec) == 0L) return(rec)
  if (".pred_level" %in% names(rec)) return(rec)
  has_actual <- "actual" %in% names(rec)
  if (isTRUE(nonstat_depvar == 1)) {
    y   <- data_levels[[depvar]]
    idx <- match(rec$date, data_levels$date)
    lag_level <- ifelse(!is.na(idx) & idx > 1L, y[pmax(idx - 1L, 1L)], NA_real_)
  } else {
    lag_level <- 0
  }
  new <- data.frame(.pred_level = rec$.pred_oos + lag_level)
  if (has_actual) new$actual_level <- rec$actual + lag_level
  # the level columns follow `actual` (or `.pred_oos`), ahead of `window_n`
  # and the columns the anchored table adds, so that the benchmark and
  # anchored tables keep the record's layout
  after <- if (has_actual) "actual" else ".pred_oos"
  k <- match(after, names(rec))
  out <- cbind(rec[, seq_len(k), drop = FALSE], new,
               rec[, setdiff(seq_along(rec), seq_len(k)), drop = FALSE])
  rownames(out) <- NULL
  out
}

# The first date at which each model's out-of-sample record is finite, and
# a note when they differ (a model whose refit needs more rows than the
# others, as the random forest did before its block was capped, starts the
# Ensemble's record late with it). Returns NULL when every model starts on
# the same date or the record is empty; otherwise the message text.
.record_start_note <- function(nowcast_oos) {
  if (!is.data.frame(nowcast_oos) || nrow(nowcast_oos) == 0L) return(NULL)
  rec <- nowcast_oos[nowcast_oos$.model_desc != "Ensemble" & is.finite(nowcast_oos$.pred_oos), ]
  if (nrow(rec) == 0L) return(NULL)
  first <- vapply(split(rec$date, rec$.model_desc), function(d) as.numeric(min(d)), numeric(1))
  first <- sort(first)
  if (length(unique(first)) <= 1L) return(NULL)
  late <- first[first > first[1]]
  ens  <- nowcast_oos$date[nowcast_oos$.model_desc == "Ensemble" & is.finite(nowcast_oos$.pred_oos)]
  paste0("The out-of-sample record starts on ", format(as.Date(first[1], origin = "1970-01-01")),
         " for ", paste(names(first)[first == first[1]], collapse = ", "), " and later for ",
         paste0(names(late), " (", format(as.Date(late, origin = "1970-01-01")), ")", collapse = ", "),
         if (length(ens)) paste0("; the Ensemble, which needs every model, from ", format(min(ens))) else "",
         ".")
}

# The rows lost at the start of the sample to predictors observed later than
# the target: NULL when the fitted sample starts with the target's first
# observed row, otherwise the message text naming the first fitted date and
# the predictors that are missing before it.
.sample_start_note <- function(data, data_fit, depvar) {
  if (nrow(data_fit) == 0L) return(NULL)
  observed <- data$date[!is.na(data[[depvar]])]
  if (length(observed) == 0L) return(NULL)
  first_fit <- min(data_fit$date)
  if (first_fit <= min(observed)) return(NULL)
  before <- data[data$date < first_fit & !is.na(data[[depvar]]), , drop = FALSE]
  if (nrow(before) == 0L) return(NULL)
  preds <- setdiff(names(data), c("date", depvar))
  culprits <- preds[vapply(preds, function(v) anyNA(before[[v]]), logical(1))]
  paste0("The fitted sample starts on ", format(first_fit), ": ", nrow(before),
         " earlier row(s) with an observed target are left out because ",
         if (length(culprits)) paste0(paste(culprits, collapse = ", "), if (length(culprits) > 1) " are" else " is",
                                      " missing there") else "a predictor is missing there",
         ".")
}

# The historical rows (observed target) inside the fitted span that are left
# out of the sample because a predictor is missing there: one message naming
# the dates and the predictors, once (0.0.8.4). NULL when there is none.
.sample_gap_note <- function(data, data_fit, depvar) {
  if (nrow(data_fit) == 0L) return(NULL)
  span <- data$date >= min(data_fit$date) & data$date <= max(data_fit$date)
  gaps <- data[span & !is.na(data[[depvar]]) & !(data$date %in% data_fit$date), , drop = FALSE]
  if (nrow(gaps) == 0L) return(NULL)
  preds <- setdiff(names(data), c("date", depvar))
  culprits <- preds[vapply(preds, function(v) anyNA(gaps[[v]]), logical(1))]
  paste0(nrow(gaps), " row(s) with an observed target inside the fitted span are left out of the ",
         "fitted sample and the out-of-sample record because a predictor is missing there (",
         paste(format(gaps$date), collapse = ", "), "; ",
         paste(culprits, collapse = ", "), ").")
}

# The rows of `data` the models predict for the prediction table (0.0.8.5):
# the fitted sample and the nowcast rows (target NA). A
# historical row with an observed target that is out of the fitted sample
# because a predictor is missing there is not predicted: it is no record
# date, the recipe's imputation cannot fill a row whose other predictors are
# missing too (the forest then refuses the row and the interval step
# aborted), and an engine that reads the training rows
# off the leading rows of new_data (the DFM) mistook the whole table for new
# rows when such a row sat among them, returning a constant.
.table_rows <- function(data, data_fit, depvar) {
  keep <- data$date %in% data_fit$date | is.na(data[[depvar]])
  out <- data[keep, , drop = FALSE]
  rownames(out) <- NULL
  out
}
