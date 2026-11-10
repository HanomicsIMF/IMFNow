### Create custom metric for acf
## See yardstick manual at https://yardstick.tidymodels.org/articles/custom-metrics.html
#' Mean Absolute ACF Custom Metric
#'
#' A custom yardstick metric that measures the absolute first-order
#' autocorrelation of residuals. Lower values indicate less autocorrelated
#' forecast errors.
#'
#' @param data A data frame.
#' @param truth Column name for the true values.
#' @param estimate Column name for the predicted values.
#' @param na_rm Logical. Remove NAs before computation? Default `TRUE`.
#' @param case_weights Optional case weights.
#' @param ... Additional arguments passed to methods.
#' @return A tibble with the metric result.
#' @export
#'
macf <- function(data, truth, estimate, na_rm = TRUE, case_weights = NULL, ...) {
  
  macf.data.frame(
    data = data,
    truth = {{ truth }},
    estimate = {{ estimate }},
    na_rm = na_rm,
    case_weights = {{ case_weights }},
    ...
  )

}

