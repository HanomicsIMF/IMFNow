#' Impute Missing Predictor Values via Linear Regression
#'
#' Imputes missing values in numeric predictor columns by linear regression on
#' the other predictors, fitted on training rows. For a row with a single gap
#' this is the imputation of [recipes::step_impute_linear()] (the gap is
#' regressed on all the other predictors); for a row with several gaps each
#' gap is regressed on the predictors **observed in that row**, which is what
#' the recipe step cannot do (it regresses on all the others and returns `NA`
#' when one of them is missing too). When no regression is possible (no
#' predictor observed in the row, or too few training rows) the gap is
#' forward filled from the last observed value of the column, or filled with
#' the training mean when nothing precedes it, and a warning names the cells
#' filled that way.
#'
#' [macroNowcast()] uses this helper for the exogenous-regressor matrix of the
#' ARIMA route (which goes to [forecast::auto.arima()] rather than through a
#' recipe) and, under `na_handling = "impute_linear"`, to fill the nowcast
#' rows with two or more missing predictors before the recipes see them,
#' with `bounds = TRUE`; rows with one gap keep the recipe's own imputation.
#' Since 0.0.9.9 a historical row (observed target) with missing predictors
#' is never filled: it stays out of the fitted sample and of the
#' out-of-sample record, as a row with one gap always did.
#'
#' This function replaces an earlier helper, `diagnose_missingness()`, which
#' produced a column-wise missingness summary and an optional heatmap but did
#' not impute.
#'
#' @param data A data frame containing the predictors to impute and, optionally,
#'        additional columns (e.g. `date`, a dependent variable) that should be
#'        left untouched.
#' @param predictor_vars Character vector of column names to consider for
#'        imputation. If `NULL` (default), every numeric, non-`Date` column is
#'        treated as a predictor.
#' @param training_rows Optional integer vector of row indices in `data` to use
#'        for fitting the linear imputation models. Defaults to all rows; for
#'        pipelines that want to fit imputation only on
#'        complete-case training data, pass the relevant row indices.
#' @param quiet Logical. `TRUE` suppresses the warning that names the cells
#'        filled by the fallback (they are still recorded in the attribute).
#' @param bounds Logical. `TRUE` keeps every regressed value inside the range
#'        of its column over `training_rows`: a value outside it is set to
#'        the nearer end, and the cell is recorded in the attribute
#'        `"imputation_bounded"` (`row`, `date` when the data have a `date`
#'        column, `column`, `value` as regressed, `bounded` as kept). Default
#'        `FALSE` (the regression as it is). [macroNowcast()] uses `TRUE`: a
#'        regression on the other predictors extrapolates when the row is
#'        far from the training rows (a tourism series regressed on the other
#'        predictors in a pandemic quarter can come back at tens of
#'        thousands of percent).
#'
#' @return The input data frame with missing values in `predictor_vars`
#'         filled in. Non-predictor columns are returned unchanged. The
#'         attribute `"imputation_fallback"` is a data frame of the cells
#'         that no regression could fill (`row`, `date` when the data have a
#'         `date` column, `column`, `rule` in `"forward_fill"` or `"mean"`);
#'         absent when every gap was regressed. If no predictor column has
#'         missing values, `data` is returned unchanged.
#'
#' @details
#' Rows are processed in order. For a row with gaps in the columns `M` and
#' observed values in the columns `O` (both among `predictor_vars`), each
#' `c` in `M` is predicted from `lm(c ~ O)` fitted on the rows of
#' `data[training_rows, ]` where `c` and `O` are complete (at least two such
#' rows); the regressors are the row's observed values, never values imputed
#' for the same row. Fits are shared between rows with the same gap pattern.
#' With one gap, `O` is every other predictor and the result is the one of
#' the previous versions of this function and of the recipe step.
#'
#' @examples
#' \dontrun{
#' df <- data.frame(
#'   date = seq(as.Date("2024-01-01"), by = "quarter", length.out = 8),
#'   x1   = c(1, 2, 3, 4, 5, 6, 7, NA),     # trailing NA
#'   x2   = c(2, 4, 6, 8, 10, 12, 14, 16),
#'   x3   = c(NA, 2, 3, 4, 5, 6, 7, 8)      # initial NA
#' )
#' impute_predictors_linear(df)
#' }
#'
#' @seealso [recipes::step_impute_linear()], [macroNowcast()]
#'
#' @export
impute_predictors_linear <- function(data, predictor_vars = NULL,
                                     training_rows = NULL, quiet = FALSE,
                                     bounds = FALSE) {

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.")
  }

  if (is.null(predictor_vars)) {
    is_num   <- vapply(data, is.numeric, logical(1))
    is_date  <- vapply(data, function(x) inherits(x, "Date") ||
                                          inherits(x, "POSIXt"), logical(1))
    predictor_vars <- names(data)[is_num & !is_date]
  }

  predictor_vars <- intersect(predictor_vars, names(data))
  if (length(predictor_vars) == 0L) return(data)

  na_mat <- is.na(as.matrix(data[predictor_vars]))
  na_rows <- which(rowSums(na_mat) > 0)
  if (length(na_rows) == 0L) return(data)

  if (is.null(training_rows)) training_rows <- seq_len(nrow(data))

  # Regressors are read from the data as supplied: a value imputed for one
  # column of a row is never a regressor for another column of the same row.
  orig <- data
  fits <- new.env(parent = emptyenv())
  fallback <- list()

  training_mean <- function(col) mean(orig[[col]][training_rows], na.rm = TRUE)
  training_range <- function(col) suppressWarnings(range(orig[[col]][training_rows], na.rm = TRUE))
  bounded <- list()

  # lm(col ~ obs) on the training rows complete in c(col, obs); FALSE when
  # it cannot be fitted. Cached by gap pattern.
  get_fit <- function(col, obs) {
    key <- paste(col, paste(obs, collapse = "|"), sep = " ~ ")
    if (!is.null(fits[[key]])) return(fits[[key]])
    fit_data <- orig[training_rows, c(col, obs), drop = FALSE]
    fit_data <- fit_data[stats::complete.cases(fit_data), , drop = FALSE]
    fit <- if (nrow(fit_data) >= 2L) {
      tryCatch(stats::lm(stats::reformulate(obs, response = col), data = fit_data),
               error = function(e) NULL)
    } else NULL
    fits[[key]] <- if (is.null(fit)) FALSE else fit
    fits[[key]]
  }

  for (i in na_rows) {
    miss <- predictor_vars[na_mat[i, ]]
    obs  <- predictor_vars[!na_mat[i, ]]
    for (col in miss) {
      value <- NA_real_
      if (length(obs) > 0L) {
        fit <- get_fit(col, obs)
        if (!isFALSE(fit)) {
          value <- tryCatch(
            as.numeric(stats::predict(fit, newdata = orig[i, obs, drop = FALSE])),
            error = function(e) NA_real_)
        }
      }
      if (isTRUE(bounds) && is.finite(value)) {
        rng <- training_range(col)
        if (all(is.finite(rng)) && (value < rng[1] || value > rng[2])) {
          clipped <- min(max(value, rng[1]), rng[2])
          bounded[[length(bounded) + 1L]] <- data.frame(
            row = i,
            date = if ("date" %in% names(orig)) orig$date[i] else NA,
            column = col, value = value, bounded = clipped, stringsAsFactors = FALSE)
          value <- clipped
        }
      }
      if (!is.finite(value)) {
        prev <- orig[[col]][seq_len(i - 1L)]
        prev <- prev[!is.na(prev)]
        rule <- if (length(prev) > 0L) "forward_fill" else "mean"
        value <- if (rule == "forward_fill") prev[length(prev)] else training_mean(col)
        fallback[[length(fallback) + 1L]] <- data.frame(
          row = i,
          date = if ("date" %in% names(orig)) orig$date[i] else NA,
          column = col, rule = rule, stringsAsFactors = FALSE)
      }
      data[[col]][i] <- value
    }
  }

  if (length(bounded) > 0L) {
    bd <- do.call(rbind, bounded)
    if (!"date" %in% names(orig)) bd$date <- NULL
    rownames(bd) <- NULL
    attr(data, "imputation_bounded") <- bd
  }

  if (length(fallback) > 0L) {
    fb <- do.call(rbind, fallback)
    if (!"date" %in% names(orig)) fb$date <- NULL
    attr(data, "imputation_fallback") <- fb
    if (!isTRUE(quiet)) {
      where <- vapply(split(fb, fb$row), function(d) {
        paste0(if ("date" %in% names(d)) format(d$date[1]) else paste0("row ", d$row[1]),
               ": ", paste(unique(d$column), collapse = ", "),
               " (", paste(unique(d$rule), collapse = "/"), ")")
      }, character(1))
      warning("impute_predictors_linear(): no regression possible for ", nrow(fb),
              " cell(s); filled by forward fill of the last observed value (or the training mean ",
              "when nothing precedes): ", paste(where, collapse = "; "), ".",
              call. = FALSE)
    }
  }

  data
}
