# =============================================================================
# The charts of outputNowcast(), each drawn in a frame that holds only what
# it draws (0.0.9.9). A ggplot object keeps the environment its aesthetics
# were written in; drawn inline in outputNowcast() the four charts carried
# its whole frame, the fit included, so that the diagnostics saved to disk
# weighed four times the fit (gigabytes per country on a large panel).
# Every aesthetic below names a column of the chart's data, and every
# label is a string computed by the caller.
# =============================================================================

# The prediction chart: the band (`band_df`: date, lower, upper), the
# target and the selected model's prediction (`long`: date, series, value)
# and the nowcast points (`nowcast_pts`, the same layout).
.prediction_chart <- function(band_df, long, nowcast_pts, series_lab, col_actual, col_nowcast,
                              title, subtitle, caption, y_lab, theme_chart) {
  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = band_df, ggplot2::aes(x = date, ymin = lower, ymax = upper),
                         fill = col_nowcast, alpha = 0.15) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_line(data = long, ggplot2::aes(x = date, y = value, colour = series, linetype = series),
                       linewidth = 0.8) +
    ggplot2::geom_point(data = nowcast_pts, ggplot2::aes(x = date, y = value, colour = series),
                        size = 2.4, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(actual = col_actual, nowcast = col_nowcast),
                                 labels = series_lab, breaks = names(series_lab), name = NULL) +
    ggplot2::scale_linetype_manual(values = c(actual = "solid", nowcast = "22"),
                                   labels = series_lab, breaks = names(series_lab), name = NULL) +
    ggplot2::scale_x_date(date_breaks = "1 year", date_labels = "%Y",
                          expand = ggplot2::expansion(mult = c(0.01, 0.03))) +
    ggplot2::labs(title = title, subtitle = subtitle, caption = caption, x = NULL, y = y_lab) +
    theme_chart +
    ggplot2::theme(legend.position = "bottom", legend.key.width = grid::unit(1.6, "lines"))
}

# The loss chart from `lt` (.loss_chart_data() plus `value_label`): one row
# per model with x, xmin, xmax, best.
.loss_chart <- function(lt, ratio_scale, col_actual, col_nowcast, title, subtitle, x_lab, base_size, theme_chart) {
  p <- ggplot2::ggplot(lt, ggplot2::aes(y = model, x = x)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = xmin, xmax = xmax, colour = best), linewidth = 0.7) +
    ggplot2::geom_point(ggplot2::aes(colour = best), size = 2.4) +
    ggplot2::geom_text(ggplot2::aes(x = xmax, label = value_label), hjust = -0.4, size = 0.3 * (base_size - 1), colour = "grey20") +
    ggplot2::scale_colour_manual(values = c(`TRUE` = col_nowcast, `FALSE` = col_actual), guide = "none") +
    ggplot2::labs(title = title, subtitle = subtitle, x = x_lab, y = NULL) +
    theme_chart +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_line(colour = "grey88", linewidth = 0.3))
  if (isTRUE(ratio_scale)) {
    p + ggplot2::geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3, linetype = "dotted") +
      ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = c(0.05, 0.15)))
  } else {
    p + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15)))
  }
}

# The Shapley chart of the selected model from `bars` (.shap_bars() plus
# sign, value_label and hjust).
.shapley_chart <- function(bars, col_actual, col_nowcast, col_other, title, subtitle, caption, x_lab, base_size, theme_chart) {
  ggplot2::ggplot(bars, ggplot2::aes(x = contribution, y = label, fill = sign)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::geom_text(ggplot2::aes(label = value_label, hjust = hjust), size = 0.3 * (base_size - 1), colour = "grey20") +
    ggplot2::scale_fill_manual(values = c(pos = col_actual, neg = col_nowcast, other = col_other), guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.18)) +
    ggplot2::labs(title = title, subtitle = subtitle, caption = caption, x = x_lab, y = NULL) +
    theme_chart +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_line(colour = "grey88", linewidth = 0.3))
}

# The Shapley chart of the top-ranked models side by side from `tops`
# (.shap_top_bars(), `model` a factor in the models' order).
.shapley_top_chart <- function(tops, model_cols, model_labs, model_ids, title, subtitle, caption, x_lab, theme_chart) {
  ggplot2::ggplot(tops, ggplot2::aes(x = contribution, y = label, fill = model)) +
    ggplot2::geom_col(width = 0.72, position = ggplot2::position_dodge(width = 0.78)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = model_cols, labels = model_labs, breaks = model_ids, name = NULL) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.08)) +
    ggplot2::labs(title = title, subtitle = subtitle, caption = caption, x = x_lab, y = NULL) +
    theme_chart +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), legend.position = "bottom",
                   panel.grid.major.x = ggplot2::element_line(colour = "grey88", linewidth = 0.3))
}
