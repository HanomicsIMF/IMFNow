#' Sensitivity of the nowcast to a missing predictor
#'
#' How much the best-model nowcast moves when one predictor is missing in
#' the nowcast quarter, predictor by predictor, under the two missing-data
#' treatments that need no refit: the recipe's linear imputation
#' (`na_handling = "impute_linear"`, the default of [macroNowcast()], which
#' regresses the missing predictor on the others) and the previous
#' quarter's value carried forward (`"forward_fill"`; a zero first
#' difference for a series the pipeline differenced). The answer tells a
#' forecaster which releases are worth waiting for and which can be imputed without
#' consequence. It is the exercise of the working paper's "Sensitivity to a
#' late predictor release" section, packaged.
#'
#' For each predictor in turn its value in the nowcast row is set to `NA`
#' and the already-fitted best-model workflow (`nowcast_fit$final_fit`) is
#' asked to predict that row: nothing is re-tuned or refitted. The shift
#' relative to the nowcast on the row as observed is a sensitivity to the
#' missing-data rule, not an information value: it is the gap between the
#' imputed and the observed value of the predictor times the model's
#' response to it. The imputed prediction is only available when the fit
#' was made with `na_handling = "impute_linear"` (the recipe then carries
#' the imputation step); under the other rules it is `NA`. Values are in
#' the units the model was fitted in (first differences for a differenced
#' target); the shifts are the same in levels. When the row already has a
#' missing predictor, the baseline is the nowcast with that gap imputed, as
#' [macroNowcast()] produced it.
#'
#' @param nowcast_fit A fit from [macroNowcast()].
#' @param date The nowcast date to examine (`Date`, or a string `as.Date()`
#'   reads); default the last nowcast date, that is the last row of the data
#'   whose target is missing.
#' @param predictors Character vector of the predictors to set aside in turn;
#'   default every predictor column of the fitted data (`data_nowcast`),
#'   lagged columns included when `lags_x > 0`.
#'
#' @return A data frame with one row per predictor, sorted by the size of
#'   `shift_imputed`: `predictor`, `observed_value` (its value in the nowcast
#'   row), `previous_value` (in the previous row), `nowcast_observed` (the
#'   nowcast with the row as observed), `nowcast_imputed` and
#'   `nowcast_forward_fill` (with the predictor imputed, or carried forward)
#'   and the two shifts `shift_imputed`, `shift_forward_fill`. The attribute
#'   `"date"` holds the date examined.
#'
#' @examples
#' \dontrun{
#' fit <- macroNowcast(gdp ~ ., data = data_example$UGA)
#' nowcast_sensitivity(fit)
#' }
#' @export
nowcast_sensitivity <- function(nowcast_fit, date = NULL, predictors = NULL) {
  if (!is.list(nowcast_fit) || !is.data.frame(nowcast_fit$data_nowcast) ||
      is.null(nowcast_fit$final_fit) || !inherits(nowcast_fit$formula_nowcast, "formula")) {
    stop("`nowcast_fit` must be a fit from macroNowcast() (with `data_nowcast`, `final_fit` and `formula_nowcast`).")
  }
  data   <- nowcast_fit$data_nowcast
  target <- as.character(nowcast_fit$formula_nowcast)[[2]]
  nowcast_dates <- data$date[is.na(data[[target]])]
  if (length(nowcast_dates) == 0) stop("The fit has no nowcast row (no row with a missing target).")
  if (is.null(date)) {
    date <- max(nowcast_dates)
  } else {
    date <- as.Date(date)
    if (length(date) != 1L || is.na(date)) stop("`date` must be a single date.")
    if (!date %in% nowcast_dates) {
      stop("`date` (", format(date), ") is not a nowcast date of the fit; the nowcast dates are ",
           paste(format(nowcast_dates), collapse = ", "), ".")
    }
  }
  all_predictors <- setdiff(names(data), c(target, "date"))
  if (is.null(predictors)) {
    predictors <- all_predictors
  } else {
    unknown <- setdiff(predictors, all_predictors)
    if (length(unknown) > 0) {
      stop("Not predictors of the fit: ", paste(unknown, collapse = ", "), ".")
    }
  }
  if (length(predictors) == 0) stop("The fit has no predictor.")

  row  <- data[data$date == date, , drop = FALSE]
  prev_dates <- data$date[data$date < date]
  prev <- if (length(prev_dates) > 0) data[data$date == max(prev_dates), , drop = FALSE] else NULL
  if (nrow(row) != 1L) stop("The date ", format(date), " does not identify a single row.")

  differenced <- character(0)
  if (is.data.frame(nowcast_fit$differencing)) {
    differenced <- nowcast_fit$differencing$variable[nowcast_fit$differencing$differenced]
  }
  predict_row <- function(r) {
    tryCatch(as.numeric(stats::predict(nowcast_fit$final_fit, new_data = r)$.pred),
             error = function(e) NA_real_)
  }
  baseline <- predict_row(row)
  if (is.na(baseline)) {
    warning("The fitted workflow could not predict the nowcast row as observed; the shifts are NA.",
            call. = FALSE)
  }
  if (!identical(nowcast_fit$na_handling, "impute_linear")) {
    message("The fit was made with na_handling = \"", nowcast_fit$na_handling,
            "\": the recipe carries no imputation step, so `nowcast_imputed` is NA.")
  }

  rows <- lapply(predictors, function(v) {
    r_imp <- row; r_imp[[v]] <- NA_real_
    ff_value <- if (v %in% differenced) 0 else if (!is.null(prev)) prev[[v]] else NA_real_
    r_ff <- row; r_ff[[v]] <- ff_value
    p_imp <- if (identical(nowcast_fit$na_handling, "impute_linear")) predict_row(r_imp) else NA_real_
    p_ff  <- if (is.na(ff_value)) NA_real_ else predict_row(r_ff)
    data.frame(predictor = v,
               observed_value = as.numeric(row[[v]]),
               previous_value = if (is.null(prev)) NA_real_ else as.numeric(prev[[v]]),
               nowcast_observed = baseline,
               nowcast_imputed = p_imp,
               nowcast_forward_fill = p_ff,
               shift_imputed = p_imp - baseline,
               shift_forward_fill = p_ff - baseline,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out <- out[order(-abs(out$shift_imputed), -abs(out$shift_forward_fill), out$predictor,
                   na.last = TRUE), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "date") <- date
  out
}
