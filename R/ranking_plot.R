# =============================================================================
# The ranking chart of the tuned models, and the fit's formula, without the
# environments they would otherwise carry (0.0.9.9).
#
# A ggplot object keeps the environment its aesthetics were written in
# (`plot_env`, and the environment of every mapping). workflowsets::autoplot()
# writes them inside its own frame, which holds the workflow set, and the
# frame it is called from, macroNowcast()'s, holds the cross-validation
# results of every model and, since 0.0.9.8, the fitted workflows kept for
# the Shapley decompositions. Nothing of that is needed to draw the chart,
# but serialize() and saveRDS() follow the environments: on a large panel
# a saved fit could reach gigabytes, almost all of it this chart, and the
# same again in every object that kept it (a model formula written in a caller's frame
# carries that frame too, and with it the fit itself). The chart is
# therefore rebuilt from its data in a frame that holds only that data,
# and the formula is returned with the global environment.
# =============================================================================

# The ranking chart of `grid_results` on `metric`: workflowsets::autoplot()
# for the data (one row per model, its best configuration: `wflow_id`,
# `.config`, `.metric`, `mean`, `std_err`, `n`, `preprocessor`, `model`,
# `rank`), redrawn by .ranking_plot_from(). Internal.
.ranking_plot <- function(grid_results, metric) {
  df <- as.data.frame(workflowsets::autoplot(grid_results, rank_metric = metric, metric = metric,
                                             select_best = TRUE)$data)
  .ranking_plot_from(df, metric)
}

# The chart from its data alone: the mean cross-validated metric of each
# model's best configuration by rank, with one standard error, coloured by
# model, as autoplot() draws it. The frame holds `df` and `metric` only.
.ranking_plot_from <- function(df, metric) {
  ggplot2::ggplot(df, ggplot2::aes(x = rank, y = mean, colour = model)) +
    ggplot2::geom_point() +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = mean - std_err, ymax = mean + std_err), width = 0.2) +
    ggplot2::labs(x = "Workflow Rank", y = metric)
}

# The formula with the global environment, so that a fit does not carry the
# frame the formula was written in. The model's variables come from the
# data, never from that environment. Internal.
.detach_formula <- function(formula) {
  if (inherits(formula, "formula")) environment(formula) <- globalenv()
  formula
}
