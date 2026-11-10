# Internal helper for the sampling-Shapley (Strumbelj-Kononenko) estimator.
#
# `DALEX::predict_parts(type = "shap")` returns the Monte-Carlo Shapley
# decomposition in long form: one row per variable per sampled permutation
# (`B` = 1..B) plus the aggregated averages (`B == 0`), with the baseline
# ("intercept") and the model prediction stored as attributes rather than
# rows, and no `cumulative`/`position` columns. Downstream consumers in this
# package (`outputNowcast`, `shap_values`, and the non-stationarity
# adjustment in `macroNowcast`) expect the `break_down` layout: one row per
# variable bracketed by explicit "intercept" and "prediction" rows. This
# helper converts the former into the latter.
#
# The additive identity prediction = intercept + sum(phi_j) holds exactly:
# each sampled permutation's contributions telescope to
# (prediction - intercept), and the B == 0 rows are their mean, which
# preserves the sum.

#' Convert a sampling-Shapley predict_parts result to break_down layout
#'
#' @param shap_obj Result of `DALEX::predict_parts(..., type = "shap")`
#'   (classes `"shap"`/`"break_down_uncertainty"`).
#' @return A `data.frame` with the `iBreakDown::break_down` row and column
#'   layout: columns `variable`, `contribution`, `variable_name`,
#'   `variable_value`, `cumulative`, `sign`, `position`, `label`; first row
#'   `"intercept"`, last row `"prediction"` (with `variable_name = ""`),
#'   variable rows ordered by decreasing absolute contribution.
#' @keywords internal
#' @noRd
.shap_as_breakdown <- function(shap_obj) {

  df  <- as.data.frame(shap_obj)
  agg <- df[df$B == 0, , drop = FALSE]

  # Display order only (additivity is order-free): decreasing |phi|,
  # mirroring break_down's importance ordering.
  agg <- agg[order(-abs(agg$contribution)), , drop = FALSE]

  intercept  <- as.numeric(attr(shap_obj, "intercept"))
  label      <- if (nrow(agg) > 0) as.character(agg$label[1]) else "workflow"
  prediction <- intercept + sum(agg$contribution)

  n <- nrow(agg)
  data.frame(
    variable       = c("intercept", as.character(agg$variable), "prediction"),
    contribution   = c(intercept, agg$contribution, prediction),
    variable_name  = c("intercept", as.character(agg$variable_name), ""),
    variable_value = c("1", as.character(agg$variable_value), ""),
    cumulative     = c(intercept, intercept + cumsum(agg$contribution), prediction),
    sign           = c(as.character(sign(c(intercept, agg$contribution))), "X"),
    position       = (n + 2):1,
    label          = label,
    stringsAsFactors = FALSE
  )
}
