# The cross-validation near-ties of the selected model (internal; 0.0.9.4).
#
# The selected model is the one with the best mean cross-validated loss (the
# best mean concordance for `ccc` and `rsq`). The second-ranked model is
# often within one standard error of the first, and the selected model is
# often not the out-of-sample best of its suite; no selection rule tried on
# the records (the best past out-of-sample record among the near-ties, or
# overall) did better than the plain cross-validation rank, while the
# Ensemble and the anchored Ensemble did. So the selection is unchanged and the near-ties are reported: a
# table in `$diagnostics$near_ties` and a message at the fit, so that a
# reader knows when the selected model is one of several that the
# cross-validation could not separate. The headline of `outputNowcast()`,
# the anchored Ensemble, does not depend on the selection.

# One row per model of the ranked table (`tab`: `wflow_id`, `mean`,
# `std_err`, the data of `table_all_ranked`), in the order of the metric:
# `gap` to the best mean (in the metric's units, non-negative), `gap_se` the
# gap in units of the best model's standard error, `tied` when the gap is at
# most `se` standard errors (the best model is tied with itself), `rank`.
# `gap_se` is NA, and no other model tied, when the best model's standard
# error is not finite and positive.
.near_ties <- function(tab, metric, se = 1) {
  tab <- as.data.frame(tab)
  if (!all(c("wflow_id", "mean") %in% names(tab)) || nrow(tab) == 0L) return(.empty_near_ties(se))
  if (!"std_err" %in% names(tab)) tab$std_err <- NA_real_
  higher <- metric %in% c("ccc", "rsq")
  tab <- tab[order(if (higher) -tab$mean else tab$mean), , drop = FALSE]
  best_mean <- tab$mean[1]; best_se <- tab$std_err[1]
  gap <- if (higher) best_mean - tab$mean else tab$mean - best_mean
  gap_se <- if (is.finite(best_se) && best_se > 0) gap / best_se else rep(NA_real_, nrow(tab))
  tied <- gap == 0 | (is.finite(gap_se) & gap_se <= se)
  tied[is.na(tied)] <- FALSE
  out <- data.frame(wflow_id = as.character(tab$wflow_id), mean = as.numeric(tab$mean),
                    std_err = as.numeric(tab$std_err), gap = as.numeric(gap), gap_se = as.numeric(gap_se),
                    tied = tied, rank = seq_len(nrow(tab)), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  attr(out, "se") <- se
  out
}

.empty_near_ties <- function(se = 1) {
  out <- data.frame(wflow_id = character(0), mean = numeric(0), std_err = numeric(0), gap = numeric(0),
                    gap_se = numeric(0), tied = logical(0), rank = integer(0), stringsAsFactors = FALSE)
  attr(out, "se") <- se
  out
}

# The message for a selection that is a near-tie: NULL when no other model
# is within `se` standard errors of the selected one.
.near_ties_note <- function(near_ties, metric) {
  if (!is.data.frame(near_ties) || nrow(near_ties) < 2L || sum(near_ties$tied) < 2L) return(NULL)
  short <- function(x) sub("^normalized_", "", x)
  best <- near_ties[1, ]
  others <- near_ties[-1, , drop = FALSE]; others <- others[others$tied, , drop = FALSE]
  se <- attr(near_ties, "se"); if (is.null(se)) se <- 1
  paste0("Selected model: ", short(best$wflow_id), " (cross-validated ", metric, " ",
         format(signif(best$mean, 3)), "); ",
         paste0(short(others$wflow_id), " (", format(round(others$gap_se, 2), nsmall = 2), " SE)", collapse = ", "),
         if (nrow(others) > 1L) " are" else " is", " within ",
         if (se == 1) "one standard error" else paste(format(se), "standard errors"),
         " of it. The selection is a near-tie; the headline of outputNowcast() is the anchored Ensemble, ",
         "which does not depend on it (see $diagnostics$near_ties).")
}
