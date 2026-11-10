### Create custom metric for acf
## See yardstick manual at https://yardstick.tidymodels.org/articles/custom-metrics.html
#' Implementation of the MACF Metric
#'
#' Computes the absolute first-order autocorrelation of residuals.
#'
#' @param truth Numeric vector of true values.
#' @param estimate Numeric vector of predicted values.
#' @param case_weights Optional case weights (unused).
#' @return A single numeric value.
#' @export
#'
macf_impl <- function(truth, estimate, case_weights = NULL) {
  abs(acf(truth - estimate,lag.max = 1, plot = FALSE)$acf[2])
}

#' Vector Interface for MACF Metric
#'
#' Vectorized computation of the MACF metric with NA handling.
#'
#' @param truth Numeric vector of true values.
#' @param estimate Numeric vector of predicted values.
#' @param na_rm Logical. Remove NAs before computation? Default `TRUE`.
#' @param case_weights Optional case weights.
#' @param ... Additional arguments (unused).
#' @return A single numeric value.
#' @export
#'
macf_vec <- function(truth, estimate, na_rm = TRUE, case_weights = NULL, ...) {
  
  yardstick::check_numeric_metric(truth, estimate, case_weights)
  
  if (na_rm) {
    result <- yardstick_remove_missing(truth, estimate, case_weights)
    
    truth <- result$truth
    estimate <- result$estimate
    case_weights <- result$case_weights
  } else if (yardstick::yardstick_any_missing(truth, estimate, case_weights)) {
    return(NA_real_)
  }
  
  macf_impl(truth, estimate, case_weights = case_weights)
}

#' Data Frame Method for MACF Metric
#'
#' Applies the MACF metric computation to a data frame via
#' \code{yardstick::numeric_metric_summarizer}.
#'
#' @param data A data frame.
#' @param truth Column name for the true values.
#' @param estimate Column name for the predicted values.
#' @param na_rm Logical. Remove NAs before computation? Default `TRUE`.
#' @param case_weights Optional case weights.
#' @param ... Additional arguments (unused).
#' @return A tibble with the metric result.
#' @export
#'
macf.data.frame <- function(data, truth, estimate, na_rm = TRUE, case_weights = NULL, ...) {
  
  yardstick::numeric_metric_summarizer(
    name = "macf",
    fn = macf_vec,
    data = data,
    truth = !!enquo(truth),
    estimate = !!enquo(estimate),
    na_rm = na_rm,
    case_weights = !!enquo(case_weights)
  )
  
}  