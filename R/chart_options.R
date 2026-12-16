# The display options of the charts of outputNowcast() (internal; 0.0.9.6):
# display names for the predictors, the top-k Shapley
# bars with an "Other" bar, the loss chart as a ratio to the selected model,
# and the size arguments of the saved figures.

# Display names for variables: `labels` is NULL (underscores become spaces)
# or a character vector named by variable (unnamed variables take the
# default). Returns a character vector named by `vars`.
.display_labels <- function(vars, labels = NULL) {
  vars <- as.character(vars)
  out <- gsub("_", " ", vars, fixed = TRUE)
  names(out) <- vars
  if (is.null(labels)) return(out)
  if (!is.character(labels) || is.null(names(labels)) || any(!nzchar(names(labels))))
    stop("`labels` must be NULL or a character vector named by variable (c(ind_prod = \"Industrial production\")).", call. = FALSE)
  hit <- intersect(names(labels), vars)
  out[hit] <- unname(labels[hit])
  out
}

# The Shapley bars drawn: the `top_k` largest contributions in absolute
# value, the rest summed into one "Other (n predictors)" bar (NULL or Inf:
# every predictor). `bars` has `variable` and `contribution`; the result adds
# `label` (the display name) and `other` (TRUE on the summed bar).
.shap_bars <- function(bars, top_k = 10L, labels = NULL) {
  bars <- as.data.frame(bars)[, c("variable", "contribution"), drop = FALSE]
  bars <- bars[order(-abs(bars$contribution)), , drop = FALSE]
  bars$label <- if (nrow(bars)) unname(.display_labels(bars$variable, labels)) else character(0)
  bars$other <- logical(nrow(bars))
  if (!is.null(top_k) && is.finite(top_k) && nrow(bars) > top_k + 1L) {
    keep <- bars[seq_len(top_k), , drop = FALSE]
    rest <- bars[-seq_len(top_k), , drop = FALSE]
    other <- data.frame(variable = "Other", contribution = sum(rest$contribution),
                        label = paste0("Other (", nrow(rest), " predictors)"), other = TRUE,
                        stringsAsFactors = FALSE)
    bars <- rbind(keep[, names(other)], other)
  }
  rownames(bars) <- NULL
  bars
}

.shap_top_k_spec <- function(top_k) {
  if (is.null(top_k)) return(NULL)
  if (!is.numeric(top_k) || length(top_k) != 1L || is.na(top_k) || top_k < 1)
    stop("`shap_top_k` must be NULL or a single number of at least 1.", call. = FALSE)
  if (is.finite(top_k)) as.integer(floor(top_k)) else top_k
}

# The loss chart's data: one row per model with the metric's mean and
# standard error and, on the ratio scale, their ratio to the selected
# model's mean (1 for the selected model). The ratio scale is used for an
# error metric only; a concordance metric (`ccc`, `rsq`) keeps the metric.
.loss_chart_data <- function(loss_table, best_model, metric, scale = c("ratio", "metric")) {
  scale <- match.arg(scale)
  lower_better <- !(metric %in% c("ccc", "rsq"))
  if (!lower_better) scale <- "metric"
  lt <- data.frame(model = gsub("^normalized_", "", loss_table$wflow_id),
                   mean = as.numeric(loss_table$mean), std_err = as.numeric(loss_table$std_err),
                   best = loss_table$wflow_id == best_model, stringsAsFactors = FALSE)
  best_mean <- lt$mean[lt$best][1]
  if (scale == "ratio" && (!is.finite(best_mean) || best_mean <= 0)) scale <- "metric"
  if (scale == "ratio") {
    lt$x <- lt$mean / best_mean; lt$xmin <- (lt$mean - lt$std_err) / best_mean; lt$xmax <- (lt$mean + lt$std_err) / best_mean
  } else {
    lt$x <- lt$mean; lt$xmin <- lt$mean - lt$std_err; lt$xmax <- lt$mean + lt$std_err
  }
  lt$model <- factor(lt$model, levels = rev(unique(lt$model)))
  attr(lt, "scale") <- scale
  attr(lt, "best_mean") <- best_mean
  lt
}

.plot_size_spec <- function(plot_size) {
  if (!is.numeric(plot_size) || length(plot_size) != 2L || any(!is.finite(plot_size)) || any(plot_size <= 0))
    stop("`plot_size` must be two positive numbers, the width and the height of the saved figures in inches.", call. = FALSE)
  as.numeric(plot_size)
}

# Wraps a title, subtitle or caption to the width of the saved figure:
# about 10 characters per inch at 11 points of text, scaled by the size of
# the text (`size`, in points: the subtitle is at `base_size`, the title at
# `base_size + 3` and bold, so a little wider per character).
.wrap_chart_text <- function(x, plot_size, base_size, size = base_size, bold = FALSE) {
  if (is.null(x) || !nzchar(x)) return(x)
  width <- max(30L, floor(10 * plot_size[1] * 11 / (size * if (isTRUE(bold)) 1.15 else 1)))
  paste(unlist(lapply(strsplit(x, "\n", fixed = TRUE)[[1]], strwrap, width = width)), collapse = "\n")
}
