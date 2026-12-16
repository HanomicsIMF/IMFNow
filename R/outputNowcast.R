#' Generate Nowcast Output
#'
#' This function produces nowcast output for a specified country using a fitted model. It generates plots and saves the results as CSV files.
#'
#' @param nowcast_fit A fitted model object that contains the nowcast formula and predictions.
#' @param country_iso3 A character string: the ISO3 code of the country,
#'   from which the display name is derived with \pkg{countrycode}; a code
#'   the catalogue does not know, or any other label (a region, a sector), is
#'   used as the label itself.
#' @param start_date A Date object representing the start date for the analysis. Defaults to "2018-01-01".
#' @param save_path A character string indicating the directory path where results and plots will be saved. Defaults to the current working directory.
#' @param export_csv A logical value indicating whether to save main outputs to csv files. Defaults to FALSE.
#' @param display_plots A logical value indicating whether to print the plots
#'   on the current graphics device. Defaults to FALSE.
#' @param save_plots A logical value indicating whether to save plots to the specified save path. Defaults to FALSE.
#' @param country_name An optional label for the panel, used in the titles
#'   and the file names in place of the name derived from \code{country_iso3}.
#' @param headline The series the headline nowcast is taken from, in the
#'   order they are tried: the first with a finite value at the nowcast date
#'   is the headline. Default \code{c("anchored_ensemble", "ensemble",
#'   "best")}: the AR-anchored Ensemble (\code{nowcast_fit$anchored}), the
#'   Ensemble of the per-model table, the selected model
#'   (\code{nowcast_fit$nowcast}). \code{"best"} alone names the selected
#'   model, the headline of every version before 0.0.9.9. See the section
#'   "The headline".
#' @param labels Display names for the predictors on the Shapley chart:
#'   \code{NULL} (underscores become spaces: \code{ind_prod} is shown as
#'   "ind prod") or a character vector named by variable
#'   (\code{c(ind_prod = "Industrial production")}; variables not named keep
#'   the default). The tables keep the variable names.
#' @param shap_top_k The number of predictors drawn on the Shapley charts:
#'   the \code{shap_top_k} largest contributions in absolute value (on the
#'   top-models chart, the predictors with the largest contribution in any
#'   model), the rest summed in one "Other (n predictors)" bar (drawn last,
#'   in grey). Default 10; \code{NULL} or \code{Inf} draws every predictor.
#'   The tables always hold every predictor.
#' @param loss_scale The horizontal scale of the loss chart: \code{"ratio"}
#'   (default), the ratio of each model's mean cross-validated loss to the
#'   selected model's on a log axis (the selected model at 1, a dotted
#'   line), so that one model with a loss far above the rest does not
#'   flatten the differences between the others; or \code{"metric"}, the
#'   metric itself, the chart of every version before 0.0.9.9. A concordance
#'   metric (\code{ccc}, \code{rsq}) is always drawn on its own scale. The
#'   metric's value is printed next to each model on either scale.
#' @param plot_size Width and height, in inches, of the saved figures
#'   (default \code{c(10, 6)}; every figure, the Shapley chart included, is
#'   saved at 300 dpi).
#' @param base_size Base font size of the charts, passed to
#'   \code{\link{theme_IMF}} (default 11; 14 or more for a slide).
#'
#' @section The headline:
#' Since 0.0.9.9 the headline nowcast is, by default, the AR-anchored
#' Ensemble: it combines the Ensemble with the AR(1) benchmark, its weight
#' chosen on the out-of-sample record, and does not depend on the selection
#' of a single model. The headline is reported in \code{headline} (one row per
#' nowcast date: the series, its value and band at \code{conf_level}, the
#' anchored series' AR weight and the number of errors its band is
#' calibrated on), printed as a message, and exported as
#' \code{nowcast_headline.csv}. Nothing else changes: the prediction chart,
#' \code{nowcast_results} and \code{nowcast_best_model.csv} are the selected
#' model's, as before, because the SHAP decomposition belongs to it and
#' downstream readers read those files.
#'
#' A second chart, \code{headline_plot} (saved as \code{headline_<label>.png}),
#' shows the out-of-sample record of the anchored Ensemble and of the
#' selected model in levels of the target, from \code{start_date}, with the
#' nowcast points at the end: every value on it was predicted from data
#' before its date, so the two series are compared on equal terms (the
#' prediction chart's history is the selected model's in-sample fit). Each
#' series carries its band at \code{conf_level}, calibrated on its own
#' absolute out-of-sample errors over the record (the anchored Ensemble's
#' nowcast band is the stored one, built the same way; the selected model's
#' nowcast point takes the same construction here, its conformal-split band
#' staying on the prediction chart); the anchored Ensemble's band is filled,
#' the selected model's dotted. The table behind the chart is
#' \code{headline_record} (\code{date}, \code{series}, \code{kind}
#' \code{"record"} or \code{"nowcast"}, \code{.pred}, \code{actual},
#' \code{lower}, \code{upper}, \code{conf_level}), exported as
#' \code{nowcast_headline_record.csv}. Both are \code{NULL} for a fit
#' without an out-of-sample record (one made with \code{compute_intervals =
#' FALSE}), which has no anchored series either: its headline is the
#' Ensemble of the per-model table this function recomputes, or the
#' selected model.
#'
#' @return A list containing the following elements:
#' \item{nowcast_results}{A data frame containing the nowcast results including actual, predicted, and confidence intervals.}
#' \item{norm_shapley}{A data frame of Shapley values showing the contribution of each variable to the prediction (every row of the decomposition but the intercept and the total, the \code{"Lagged GDP"} row of a differenced target included).}
#' \item{prediction_plot}{A ggplot object: the target and the best model's
#'   prediction over the history, the nowcast marked at the nowcast dates, the
#'   conformal prediction interval at \code{conf_level} as a shaded band, and
#'   the headline nowcast with its interval in the caption.}
#' \item{loss_plot}{A ggplot object: the cross-validated metric of every model
#'   (mean and one standard error across the replications), best model first
#'   and highlighted, on the scale \code{loss_scale} names, with the
#'   metric's value printed next to each model.}
#' \item{shapley_plot}{\code{NULL}, with \code{norm_shapley}, for a fit made
#'   with \code{compute_shap = FALSE}. Otherwise a ggplot object: the Shapley contributions of the
#'   predictors to the nowcast, on their own scale. When the target was
#'   differenced, the lagged level that the back-transformation adds (the
#'   \code{"Lagged GDP"} row of \code{norm_shapley}, often half of the total)
#'   is stated in the caption with its value and is not drawn as a bar. The
#'   predictors carry the display names of \code{labels}; beyond
#'   \code{shap_top_k} of them the rest are summed in an "Other" bar; when
#'   no predictor contributes (a model that kept none) the caption says so.}
#' \item{norm_shapley_top}{A data frame of the Shapley decompositions of the
#'   top-ranked models (\code{nowcast_fit$shap_top}, see the section "Shapley
#'   decompositions" of \code{\link{macroNowcast}}): one row per model and
#'   predictor (\code{model}, \code{variable}, \code{contribution}; the
#'   \code{"Lagged GDP"} row of a differenced target included, the intercept
#'   and the total left out), the selected model first. \code{NULL} for a fit
#'   made with \code{compute_shap = FALSE}. Exported as
#'   \code{shapley_top_models.csv}.}
#' \item{shapley_top_plot}{A ggplot object when \code{shap_top} holds two or
#'   more models, else \code{NULL}: the predictors' contributions in the
#'   top-ranked models side by side (one colour per model, the selected
#'   model first), the \code{shap_top_k} predictors with the largest
#'   contribution in any model drawn and the rest summed per model in an
#'   "Other" bar, the nowcast and intercept of each model in the caption.
#'   Saved as \code{shapley_top_models_<label>.png}.}
#' \item{MCS_results}{The raw Model Confidence Set table (\code{MCSprocedure}'s
#'   \code{@show} slot; its contents depend on the installed MCS version).
#'   The loss is the squared error of each model's (and the Ensemble's)
#'   prediction. The losses are out of sample: they
#'   come from \code{nowcast_fit$nowcast_oos}, the expanding-window (or
#'   split-block) predictions made by refitting each model on data strictly
#'   before every calibration date. The in-sample fitted values of the
#'   full-sample models are used only as a fallback (see
#'   \code{MCS_loss_basis}).}
#' \item{MCS_loss_basis}{\code{"out_of_sample"} when the MCS loss matrix was
#'   built from \code{nowcast_fit$nowcast_oos}; \code{"in_sample"} when it
#'   had to fall back to the historical fitted values of the full-sample
#'   models (fits made with \code{compute_intervals = FALSE}, fits without
#'   a stored out-of-sample record, or fewer than 10 calibration dates at
#'   which every model and the Ensemble produced a finite prediction). An
#'   in-sample MCS rewards flexible learners that fit the history closely and
#'   should not be read as evidence about predictive ability; a message says
#'   when it is used. \code{NULL} when the MCS was not run.}
#' \item{MCS_n_obs}{Number of dates (rows of the loss matrix) the MCS was
#'   computed on.}
#' \item{MCS_models_dropped}{Candidates (models or \code{"Ensemble"}) left out
#'   of the out-of-sample loss matrix because they had fewer than 10 finite
#'   out-of-sample predictions; empty when none was dropped.}
#' \item{oos_loss_table}{Data frame comparing every model, the Ensemble,
#'   the univariate benchmarks (naive carry-forward, four-quarter moving
#'   average, AR(1); see \code{\link{univariate_benchmarks}}) and the
#'   AR-anchored nowcasts (\code{"Anchored_Ensemble"}, \code{"Anchored_Best"};
#'   see \code{\link{anchored_nowcast}}) on the dates of
#'   the out-of-sample record where the Ensemble is finite: \code{model},
#'   \code{kind} (\code{"model"}, \code{"ensemble"}, \code{"benchmark"} or
#'   \code{"anchored"}), \code{n}, \code{rmse}, \code{mae}, \code{me} and
#'   \code{rmse_rel_naive}; sorted by RMSE. A row's statistics are computed
#'   on the dates where its prediction is finite (\code{n}): the anchored
#'   rows cover the dates from the ninth record error on, fewer than the
#'   others, and \code{rmse_rel_naive} divides each row's RMSE by the naive
#'   RMSE on that row's own dates. Exported as
#'   \code{loss_out_of_sample.csv}; the benchmark and anchored rows are also
#'   appended to \code{nowcast_out_of_sample.csv}. \code{NULL} when the fit
#'   has no out-of-sample record.}
#' \item{benchmarks_nowcast}{The benchmarks' level forecasts for the nowcast
#'   dates (\code{date}, \code{.model_desc}, \code{.pred}, \code{window_n});
#'   exported as \code{nowcast_benchmarks.csv}.}
#' \item{calibration_pool}{The calibration pool of the bands
#'   (\code{nowcast_fit$calibration_pool}): \code{exclude}, \code{start} and
#'   the number of calibration dates \code{n_in_pool} and \code{n_out_of_pool};
#'   a message says so when a restriction is active. \code{NULL} for a fit
#'   without the element.}
#' \item{headline}{The headline nowcast, one row per nowcast date (see the
#'   section "The headline"): \code{date}, \code{headline} (the series),
#'   \code{.pred}, \code{.pred_lower}, \code{.pred_upper}, \code{conf_level},
#'   \code{w_ar}, \code{n_scores}; exported as \code{nowcast_headline.csv}.}
#' \item{headline_plot}{A ggplot object: the out-of-sample record of the
#'   anchored Ensemble and the selected model with their bands and nowcast
#'   points (see the same section); \code{NULL} without a record.}
#' \item{headline_record}{The table behind \code{headline_plot}; exported as
#'   \code{nowcast_headline_record.csv}.}
#' \item{anchored_nowcast}{The AR-anchored nowcasts for the nowcast dates
#'   with their bands at every confidence level and the weight on the AR(1)
#'   (\code{nowcast_fit$anchored$nowcast}); exported as
#'   \code{nowcast_anchored.csv}. \code{NULL} when the fit has no
#'   out-of-sample record.}
#' \item{differencing}{The stationarity treatment of the fit
#'   (\code{nowcast_fit$differencing}: \code{variable}, \code{differenced},
#'   \code{rule}, \code{kpss_d}); a message states which series are in first
#'   differences, and the table is exported as \code{differencing.csv}.
#'   \code{NULL} for a fit without the element.}
#'
#' \code{nowcast_out_of_sample.csv} holds the out-of-sample record
#' (\code{nowcast_fit$nowcast_oos}) with the benchmark and anchored rows
#' appended: \code{.pred_oos} and \code{actual} on the fitted scale (first
#' differences when the target was differenced) and \code{.pred_level} and
#' \code{actual_level} in levels of the target.
#'
#' With \code{export_csv = TRUE}, the predictions that the plausibility guard
#' of \code{\link{macroNowcast}} set aside (\code{nowcast_fit$guard$removed}),
#' if any, are exported as \code{nowcast_guarded.csv}; a guarded prediction is
#' \code{NA} in the out-of-sample record, so the Model Confidence Set, which
#' keeps the dates where every candidate is finite, drops that date. When the
#' cross-validation guard dropped a model from the Ensemble, its table
#' (\code{nowcast_fit$diagnostics$cv_guard}) is exported as
#' \code{ensemble_cv_guard.csv}.
#' \item{MCS_survivors}{Character vector of models in the \code{(conf_level)}
#'   Model Confidence Set, i.e. those with MCS p-value >= 1 - \code{conf_level}
#'   (Hansen et al., 2011). Stable across MCS package versions; \code{NULL}
#'   when fewer than two models were fitted. Deliberately follows Hansen's
#'   running-max MCS p-value rule rather than the MCS package's
#'   \code{Info$included} slot, which filters on the per-elimination-step
#'   p-value and can exclude models whose MCS p-value survives.}
#'
#' @details The all-model/Ensemble prediction table used for the
#' \code{nowcast_all_models.csv} export and the in-sample MCS fallback is
#' taken from \code{nowcast_fit$nowcast_all_models}, which
#' \code{\link{macroNowcast}} stores when run with
#' \code{compute_intervals = TRUE}. That stored table is the canonical
#' estimation result, and reusing it avoids re-running the expensive
#' \code{\link{extract_all_results}} jackknife/all-model machinery during an
#' output step. When the stored table is absent or unusable (fits produced
#' with \code{compute_intervals = FALSE}, fits without a stored interval
#' table, or a stored table missing the required columns, models, or
#' confidence level), \code{outputNowcast} falls back to recomputing it via
#' \code{\link{extract_all_results}} with the default interval settings and
#' emits a message.
#'
#' @export
#'

outputNowcast <- function(nowcast_fit, country_iso3, start_date = as.Date("2018-01-01"), save_path = getwd(), export_csv = FALSE, display_plots = FALSE, save_plots = FALSE, country_name = NULL,
                          headline = c("anchored_ensemble", "ensemble", "best"),
                          labels = NULL, shap_top_k = 10L, loss_scale = c("ratio", "metric"),
                          plot_size = c(10, 6), base_size = 11){
    loss_scale <- match.arg(loss_scale)
    shap_top_k <- .shap_top_k_spec(shap_top_k)
    plot_size  <- .plot_size_spec(plot_size)
    .display_labels(character(0), labels)       # validates `labels`
    theme_chart <- IMFNow::theme_IMF(base_size = base_size)
    wrap <- function(x) .wrap_chart_text(x, plot_size, base_size)
    wrap_title <- function(x) .wrap_chart_text(x, plot_size, base_size, size = base_size + 3, bold = TRUE)

    target_variable <- as.character(nowcast_fit$formula_nowcast)[[2]]
    headline_chain <- .headline_spec(headline)   # `headline` below is the prediction chart's caption
    # The label of the panel in titles and file names: `country_name` when
    # given, else the name countrycode derives from `country_iso3`, else
    # `country_iso3` itself (a panel that is not a country, or a code the
    # catalogue does not know).
    country_name <- .panel_label(country_iso3, country_name)
    file_label   <- gsub("[/\\\\:*?\"<>|]", "_", country_name)

    if (isTRUE(nowcast_fit$intervals_failed)) {
      warning("The interval step of this fit failed in macroNowcast() (",
              nowcast_fit$intervals_error, "): the stored per-model table and the ",
              "out-of-sample record are missing. outputNowcast() recomputes the ",
              "per-model table with extract_all_results() and falls back to the ",
              "in-sample MCS; if the cause was the parallel export size, raise ",
              "options(future.globals.maxSize = ) or use plan(sequential) first.",
              call. = FALSE)
    }

    # Create directories to export plots and database in excel format if they do not exist already
    if(isTRUE(save_plots)){

        fig_folder <- paste0(save_path,"/figs/")
        dir.create(fig_folder, showWarnings = FALSE, recursive = TRUE)

    }

    nowcast_df <- nowcast_fit$nowcast  # assume this includes .pred, .pred_lower, .pred_upper

    # Labels shared by the plots: name the target, the confidence level, the
    # selection metric and the best model instead of hard-coding "GDP".
    conf_pct     <- if (!is.null(nowcast_fit$conf_level)) paste0(round(100 * nowcast_fit$conf_level), "%") else NULL
    metric_name  <- if (!is.null(nowcast_fit$metric)) nowcast_fit$metric else "metric"
    metric_lower_better <- !(metric_name %in% c("ccc", "rsq"))
    best_model_label <- gsub("^normalized_", "", nowcast_fit$best_model_name)
    target_label <- target_variable
    col_actual  <- unname(.corp_cols["plotdarkblue"])
    col_nowcast <- unname(.corp_cols["plotorange"])

    if(is.null(nowcast_fit$data_nowcast_orig)){
        data <- nowcast_fit$data_nowcast
    } else {
        data <- nowcast_fit$data_nowcast_orig
    }

    # Create full date-aligned results table
    nowcast_results <- data %>%
      dplyr::select(date) %>%
      dplyr::mutate(
        actual = data[[target_variable]]
      )

    # Fill in predicted values
    nowcast_results <- merge(nowcast_results,as.data.frame(nowcast_df), by = "date") %>%
            dplyr::rename(nowcast = .pred, lower = .pred_lower, upper = .pred_upper)

    # Filter for plotting
    filtered_results <- nowcast_results %>%
      dplyr::filter(date >= start_date)

    ## Prediction plot: the target, the best model's prediction (in sample
    ## over the history, the nowcast at the nowcast dates, marked by a
    ## point) and the conformal band as a ribbon; the headline nowcast and
    ## its band in the caption.
    nowcast_dates <- data$date[is.na(data[[target_variable]])]
    series_lab <- c(actual = target_label, nowcast = paste0("Nowcast (", best_model_label, ")"))
    long <- rbind(data.frame(date = filtered_results$date, series = "actual", value = filtered_results$actual),
                  data.frame(date = filtered_results$date, series = "nowcast", value = filtered_results$nowcast))
    long <- long[!is.na(long$value), , drop = FALSE]
    band_df <- filtered_results[is.finite(filtered_results$lower) & is.finite(filtered_results$upper), , drop = FALSE]
    nowcast_pts <- long[long$series == "nowcast" & long$date %in% nowcast_dates, , drop = FALSE]
    last_row <- nowcast_results[nowcast_results$date == max(nowcast_results$date), , drop = FALSE]
    fmt <- function(x) formatC(x, format = "f", digits = 2)
    headline <- paste0("Nowcast ", format(last_row$date, "%Y-%m"), ": ", fmt(last_row$nowcast),
                       if (!is.null(conf_pct) && is.finite(last_row$lower) && is.finite(last_row$upper))
                         paste0(" (", conf_pct, " interval ", fmt(last_row$lower), " to ", fmt(last_row$upper), ")")
                       else " (no finite interval at this level)", ".")
    p <- .prediction_chart(band_df, long, nowcast_pts, series_lab, col_actual, col_nowcast,
      title = wrap_title(paste0(country_name, ": ", target_label, " nowcast")),
      subtitle = wrap(paste0("Best model by cross-validated ", metric_name, ": ", best_model_label,
                             if (!is.null(conf_pct)) paste0(". Shaded: ", conf_pct,
                               " conformal prediction interval, calibrated on the model's expanding-window out-of-sample errors") else "")),
      caption = headline, y_lab = target_label, theme_chart = theme_chart)

    if(isTRUE(display_plots)) print(p)

    # Save plot
    if(isTRUE(save_plots))
        ggplot2::ggsave(filename = paste0( fig_folder, "nowcast_",  file_label, ".png"),
                        plot = p, width = plot_size[1], height = plot_size[2], dpi = 300, bg = "white")


    ## Loss plot: the cross-validated metric of every model, mean and one
    ## standard error across the replications, best model first and
    ## highlighted. On the ratio scale (the default for an error metric) the
    ## axis is the ratio to the selected model's mean on a log scale, so one
    ## model with a loss far above the rest does not flatten the others, and
    ## the metric's value is printed next to each point (0.0.9.6).
    lt <- .loss_chart_data(nowcast_fit$table_all_ranked$data, nowcast_fit$best_model_name, metric_name, loss_scale)
    loss_scale_used <- attr(lt, "scale")
    lt$value_label <- formatC(lt$mean, format = "fg", digits = 3, flag = "#")
    loss_x_lab <- if (loss_scale_used == "ratio") {
      paste0("Cross-validated ", metric_name, " relative to ", best_model_label, " (log scale)")
    } else paste0("Cross-validated ", metric_name)
    ploss <- .loss_chart(lt, ratio_scale = loss_scale_used == "ratio", col_actual, col_nowcast,
      title = wrap_title(paste0(country_name, ": cross-validated ", metric_name, " by model")),
      subtitle = wrap(paste0(if (metric_lower_better) "Lower is better" else "Higher is better",
                             ". Mean and one standard error across the block-bootstrap replications",
                             "; the best model, ", best_model_label, ", is highlighted",
                             if (loss_scale_used == "ratio") paste0(" (", metric_name, " ", formatC(attr(lt, "best_mean"), format = "fg", digits = 3, flag = "#"), " = 1)") else "", ".")),
      x_lab = loss_x_lab, base_size = base_size, theme_chart = theme_chart)

    if(isTRUE(display_plots)) print(ploss)

    # Save plot
    if(isTRUE(save_plots))
        ggplot2::ggsave(filename = paste0( fig_folder, "loss_comparison_", file_label, ".png"),
               plot = ploss, width = plot_size[1], height = plot_size[2], dpi = 300, bg = "white")

    ## Shapley values (NULL for a fit made with compute_shap = FALSE: no
    ## decomposition, no plot, the rest of the output as usual)
    shapley_prediction <- nowcast_fit$shap
    has_shap <- !is.null(shapley_prediction) && nrow(as.data.frame(shapley_prediction)) > 0
    Shapley <- if (has_shap) as.data.frame(shapley_prediction) else NULL
    intercept_value <- NA_real_
    SHAPLEY <- NULL
    Shapleyplot <- NULL
    if (has_shap) {

    intercept_value <- Shapley %>%
      dplyr::filter(variable_name == "intercept") %>%
      dplyr::pull(contribution)
    intercept_value <- intercept_value[1]

    SHAPLEY <- Shapley %>%
      dplyr::filter(!variable_name %in% c("intercept", "")) %>%
      dplyr::select(contribution, variable_name) %>%
      dplyr::rename("variable" = variable_name) %>%
      dplyr::filter(contribution != 0)

    ## Shapley plot: the predictors' contributions as bars on their own
    ## scale. When the target was differenced the decomposition carries a
    ## "Lagged GDP" row, last quarter's level added back by the
    ## back-transformation: not a predictor, and often about half of the
    ## total for a differenced target, so it is stated in the caption with its value and kept off the bars.
    lagged_value <- Shapley$contribution[Shapley$variable_name == "Lagged GDP"]
    lagged_value <- if (length(lagged_value) > 0) lagged_value[1] else NA_real_
    nowcast_value <- Shapley$contribution[Shapley$variable_name == ""]
    nowcast_value <- if (length(nowcast_value) > 0) nowcast_value[length(nowcast_value)] else NA_real_
    bars <- .shap_bars(SHAPLEY[SHAPLEY$variable != "Lagged GDP", , drop = FALSE], shap_top_k, labels)
    no_bars <- nrow(bars) == 0L
    if (no_bars) bars <- data.frame(variable = "(no predictor contributes)", contribution = 0,
                                    label = "(no predictor contributes)", other = FALSE, stringsAsFactors = FALSE)
    bars$sign <- ifelse(bars$other, "other", ifelse(bars$contribution >= 0, "pos", "neg"))
    shap_date <- max(nowcast_df$date)
    shap_caption <- if (is.finite(lagged_value)) {
      paste0("The target was differenced: the nowcast in levels, ", fmt(nowcast_value),
             ", adds last quarter's level, ", fmt(lagged_value), ", to the intercept and the contributions. ",
             "That term is the back-transformation, not a predictor, and is stated here rather than drawn as a bar.")
    } else {
      paste0("Nowcast: ", fmt(nowcast_value), " = intercept + contributions.")
    }
    if (no_bars) shap_caption <- paste0(shap_caption, " No predictor contributes to this nowcast: the model's prediction is its intercept",
                                        if (is.finite(lagged_value)) " plus last quarter's level." else ".")
    if (any(bars$other)) shap_caption <- paste0(shap_caption, " The ", shap_top_k, " largest contributions are drawn; the others are summed in the \"Other\" bar.")
    # the "Other" bar, when there is one, sits last whatever its value
    bar_levels <- c(if (any(bars$other)) bars$label[bars$other], bars$label[!bars$other][order(bars$contribution[!bars$other])])
    bars$label <- factor(bars$label, levels = unique(bar_levels))
    bars$value_label <- if (no_bars) "" else sprintf("%+.2f", bars$contribution)
    bars$hjust <- ifelse(bars$contribution >= 0, -0.15, 1.15)
    Shapleyplot <- .shapley_chart(bars, col_actual, col_nowcast, col_other = unname(.corp_cols["dark_grey"]),
      title = wrap_title(paste0(country_name, ": Shapley decomposition of the ", target_label,
                                " nowcast (", format(shap_date, "%Y-%m"), ")")),
      subtitle = wrap(paste0("Model: ", best_model_label, ". Contribution of each predictor to the deviation of the nowcast ",
                             "from the intercept (the in-sample mean prediction, ", fmt(intercept_value), "), in units of ",
                             target_label, ".")),
      caption = wrap(shap_caption),
      x_lab = paste0("Contribution to the nowcast (units of ", target_label, ")"), base_size = base_size, theme_chart = theme_chart)

    if(isTRUE(display_plots)) print(Shapleyplot)

    # Save the plot
    if(isTRUE(save_plots))
      ggplot2::ggsave(paste0(fig_folder,"shapley_values_", file_label, ".png"),
             plot = Shapleyplot,
             width = plot_size[1], height = plot_size[2],
             dpi = 300, units = "in", device = "png", bg = "white")
    }

    ## The Shapley decompositions of the top-ranked models (0.0.9.7): a
    ## long table of every model in `shap_top` and, when
    ## there are two or more, a chart of the predictors' contributions side
    ## by side, the predictors with the largest contribution in any model
    ## drawn and the rest summed per model. NULL for a fit without them.
    shap_top <- nowcast_fit$shap_top
    SHAPLEY_TOP <- .shap_top_table(shap_top)
    ShapleyTopPlot <- NULL
    if (is.data.frame(SHAPLEY_TOP) && length(shap_top) >= 2L) {
      model_ids <- names(shap_top)
      model_labs <- gsub("^normalized_", "", model_ids)
      model_labs[1] <- paste0(model_labs[1], " (selected)")
      names(model_labs) <- model_ids
      tops <- .shap_top_bars(SHAPLEY_TOP[SHAPLEY_TOP$variable != "Lagged GDP", , drop = FALSE], shap_top_k, labels)
      no_top <- nrow(tops) == 0L
      if (no_top) tops <- data.frame(model = model_ids, variable = "(no predictor contributes)",
                                     label = "(no predictor contributes)", contribution = 0, other = FALSE,
                                     stringsAsFactors = FALSE)
      tops$model <- factor(tops$model, levels = model_ids)
      # the bars in the order of the selected model's contributions, the
      # "Other" bar last (first level, bottom)
      ordered_first <- tops$label[!tops$other & tops$model == model_ids[1]]
      ordered_first <- ordered_first[order(tops$contribution[!tops$other & tops$model == model_ids[1]])]
      top_levels <- unique(c(if (any(tops$other)) tops$label[tops$other][1], ordered_first, tops$label[!tops$other]))
      tops$label <- factor(tops$label, levels = top_levels)
      model_cols <- stats::setNames(unname(.corp_cols[c("plotdarkblue", "plotorange", "purple", "teal", "golden_yellow", "magenta")]),
                                    c("plotdarkblue", "plotorange", "purple", "teal", "golden_yellow", "magenta"))
      model_cols <- rep_len(unname(model_cols), length(model_ids))
      names(model_cols) <- model_ids
      shap_top_date <- max(nowcast_df$date)
      top_totals <- vapply(model_ids, function(id) {
        d <- as.data.frame(shap_top[[id]]); v <- d$contribution[d$variable_name == ""]; if (length(v)) v[length(v)] else NA_real_ }, numeric(1))
      top_intercepts <- vapply(model_ids, function(id) {
        d <- as.data.frame(shap_top[[id]]); v <- d$contribution[d$variable_name == "intercept"]; if (length(v)) v[1] else NA_real_ }, numeric(1))
      has_lagged <- any(SHAPLEY_TOP$variable == "Lagged GDP")
      top_caption <- paste0("Nowcast and intercept by model: ",
                            paste0(gsub("^normalized_", "", model_ids), " ", fmt(top_totals), " (", fmt(top_intercepts), ")", collapse = ", "), ".",
                            if (has_lagged) " The target was differenced: each nowcast in levels adds last quarter's level, stated here rather than drawn (see the single-model chart)." else "",
                            if (no_top) " No predictor contributes in any of these models." else "",
                            if (any(tops$other)) paste0(" The ", shap_top_k, " predictors with the largest contribution in any model are drawn; the others are summed in the \"Other\" bar.") else "")
      ShapleyTopPlot <- .shapley_top_chart(tops, model_cols, model_labs, model_ids,
        title = wrap_title(paste0(country_name, ": Shapley decomposition of the ", target_label,
                                  " nowcast by model (", format(shap_top_date, "%Y-%m"), ")")),
        subtitle = wrap(paste0("The top ", length(model_ids), " models by cross-validated ", metric_name,
                               ", the selected model first. Contribution of each predictor to the deviation of ",
                               "the model's nowcast from its intercept, in units of ", target_label, ".")),
        caption = wrap(top_caption),
        x_lab = paste0("Contribution to the nowcast (units of ", target_label, ")"), theme_chart = theme_chart)
      if (isTRUE(display_plots)) print(ShapleyTopPlot)
      if (isTRUE(save_plots))
        ggplot2::ggsave(paste0(fig_folder, "shapley_top_models_", file_label, ".png"),
                        plot = ShapleyTopPlot, width = plot_size[1], height = plot_size[2],
                        dpi = 300, units = "in", device = "png", bg = "white")
    }

    # Nowcast from all models estimated. macroNowcast() (with
    # compute_intervals = TRUE) already runs extract_all_results() and stores
    # the complete per-model/Ensemble prediction table as
    # `nowcast_all_models`; that stored table is the canonical estimation
    # result, so reuse it here instead of re-fitting every model during an
    # output/diagnostics step. Recompute only when the stored table is absent
    # or unusable: compute_intervals = FALSE, a fit saved by an older package
    # version, an internal interval failure in macroNowcast(), or a table
    # lacking the columns/models/confidence level required below.
    stored_all_models <- nowcast_fit$nowcast_all_models
    required_cols     <- c(".model_desc", "date", ".pred",
                           ".pred_lower", ".pred_upper", "conf_level")
    stored_usable <- is.data.frame(stored_all_models) &&
      all(required_cols %in% names(stored_all_models)) &&
      any(stored_all_models$conf_level == nowcast_fit$conf_level) &&
      all(nowcast_fit$table_all_ranked$data$wflow_id %in% stored_all_models$.model_desc)

    if (isTRUE(stored_usable)) {
      nowcast_data_all <- stored_all_models
    } else {
      message("`nowcast_fit$nowcast_all_models` is missing or unusable; ",
              "recomputing all-model results via extract_all_results(). ",
              "Fits from macroNowcast(compute_intervals = TRUE) store this ",
              "table, allowing outputNowcast() to skip the recomputation.")
      nowcast_data_all <- tryCatch(
        IMFNow::extract_all_results(nowcast_fit = nowcast_fit, model_names = nowcast_fit$table_all_ranked$data$wflow_id,
                                    conf_level = nowcast_fit$conf_level, weights = TRUE),
        error = function(e) {
          stop("extract_all_results() failed while recomputing the per-model table: ",
               conditionMessage(e),
               if (isTRUE(nowcast_fit$intervals_failed)) paste0(" (the interval step had already failed in macroNowcast(): ", nowcast_fit$intervals_error, ")") else "",
               ". Re-run macroNowcast() with the interval step working (see `intervals_failed`), ",
               "or with plan(sequential).", call. = FALSE)
        })
    }
    
    ## Put all loss functions into a matrix for the MCS package
    # function_name_string <- paste0(unique(nowcast_fit$table_all_ranked$data$.metric),"_vec")
    # rolling_wrapper <- function(truth, estimate, window_size, initial, function_name_string, metric) {
    #   
    #   results <- array(NA,c(length(truth),1))
    #   
    #   truth <- truth[(initial + 1):length(truth)]
    #   estimate <- estimate[(initial + 1):length(estimate)]
    #   
    #   
    #   for(i in (window_size):length(truth)){
    #     results[i+initial] <- do.call(function_name_string,list("truth" = truth[(i - window_size + 1):i],"estimate" =  estimate[(i - window_size + 1):i]))
    #   }
    #   
    #   if(metric %in% c("ccc","rsq")){
    #     results <- -results
    #   }
    #   return(as.vector(results))
    # }
    
    ## Loss matrix for the MCS: squared errors of out-of-sample predictions.
    ## `nowcast_fit$nowcast_oos` holds, for every conformal calibration date,
    ## the prediction of each model refitted on data strictly before that
    ## date (and the Ensemble's, where enough members are finite). Those are the
    ## losses the Model Confidence Set is defined on. The historical `.pred`
    ## values in `nowcast_data_all` are in-sample fitted values of the
    ## full-sample models (except AR) and are kept only as a fallback, with
    ## a message, because an in-sample MCS rewards overfitting.
    required_models <- nowcast_fit$table_all_ranked$data$wflow_id
    min_oos_rows    <- 10L
    oos_tab         <- nowcast_fit$nowcast_oos
    nowcast_loss_all <- NULL
    MCS_loss_basis   <- NULL

    MCS_models_dropped <- character(0)
    if (is.data.frame(oos_tab) && nrow(oos_tab) > 0 &&
        all(c("date", ".model_desc", ".pred_oos", "actual") %in% names(oos_tab))) {
      oos_sub <- oos_tab %>%
        dplyr::filter(.model_desc %in% c(required_models, "Ensemble"),
                      is.finite(.pred_oos), is.finite(actual))
      # A candidate (model or Ensemble) with fewer than `min_oos_rows` finite
      # out-of-sample predictions cannot enter the loss matrix; it is dropped
      # from the MCS with a message rather than forcing the whole set back to
      # in-sample losses.
      n_finite <- table(factor(oos_sub$.model_desc, levels = c(required_models, "Ensemble")))
      keep <- names(n_finite)[n_finite >= min_oos_rows]
      MCS_models_dropped <- setdiff(c(required_models, "Ensemble"), keep)
      if (length(keep) >= 2) {
        oos_loss <- oos_sub %>%
          dplyr::filter(.model_desc %in% keep) %>%
          dplyr::mutate(loss = (actual - .pred_oos)^2) %>%
          dplyr::select(date, .model_desc, loss) %>%
          tidyr::pivot_wider(names_from = .model_desc, values_from = loss) %>%
          dplyr::arrange(date) %>%
          tidyr::drop_na()
        if (nrow(oos_loss) >= min_oos_rows) {
          nowcast_loss_all <- oos_loss %>% dplyr::select(-date) %>% as.matrix()
          MCS_loss_basis   <- "out_of_sample"
          if (length(MCS_models_dropped) > 0) {
            message("Model Confidence Set: dropped from the out-of-sample loss matrix ",
                    "for lack of finite out-of-sample predictions (fewer than ",
                    min_oos_rows, "): ", paste(MCS_models_dropped, collapse = ", "), ".")
          }
        }
      }
    }

    if (is.null(nowcast_loss_all)) {
      if (length(required_models) > 1) {
        message("Out-of-sample predictions (`nowcast_fit$nowcast_oos`) are missing or ",
                "cover fewer than ", min_oos_rows, " complete dates; the Model ",
                "Confidence Set falls back to the in-sample fitted values of the ",
                "full-sample models. An in-sample MCS favours flexible learners and ",
                "is not evidence about predictive ability.")
      }
      nowcast_loss_all <- nowcast_data_all %>% dplyr::filter(conf_level == nowcast_fit$conf_level) %>%
                              dplyr::select(.model_desc,date,.pred) %>% tidyr::pivot_wider(names_from = .model_desc,values_from = .pred) %>%
                              dplyr::left_join(nowcast_results %>% dplyr::select(date, actual), by = "date") %>%
                              mutate(across(-matches("date|actual"), ~  (actual - .)^2)) %>% dplyr::select(-date, -actual) %>%
                                  tidyr::drop_na() %>% as.matrix()
      MCS_loss_basis <- "in_sample"
      MCS_models_dropped <- character(0)
    }
    MCS_n_obs <- nrow(nowcast_loss_all)

    ## Out-of-sample loss table: models, Ensemble and the univariate benchmarks
    ## (naive, MA(4), AR(1); `nowcast_fit$benchmarks`) on the dates where the
    ## Ensemble is finite, with RMSE, MAE, mean error and the RMSE relative to
    ## the naive carry-forward. Information next to the nowcast, not part of
    ## the Model Confidence Set.
    ## The calibration pool of the bands (`nowcast_fit$calibration_pool`):
    ## said once when a restriction is active, and returned, so that a band
    ## read next to last quarter's is read with its pool.
    cp <- nowcast_fit$calibration_pool
    calibration_pool <- NULL
    if (is.list(cp)) {
      n_in  <- if (is.data.frame(cp$dates)) sum(cp$dates$in_pool) else NA_integer_
      n_out <- if (is.data.frame(cp$dates)) sum(!cp$dates$in_pool) else NA_integer_
      calibration_pool <- list(exclude = cp$exclude, start = cp$start,
                               n_in_pool = as.integer(n_in), n_out_of_pool = as.integer(n_out))
      if (!is.null(cp$exclude) || !is.null(cp$start)) {
        message("Calibration pool of the prediction intervals: ",
                if (!is.null(cp$exclude)) paste0(format(cp$exclude[1]), " to ", format(cp$exclude[2]), " excluded") else "",
                if (!is.null(cp$exclude) && !is.null(cp$start)) ", " else "",
                if (!is.null(cp$start)) paste0("pool from ", format(cp$start)) else "",
                " (", n_in, " calibration dates in the pool, ", n_out, " out).")
      }
    }

    ## The AR-anchored nowcasts (`nowcast_fit$anchored`: the Ensemble and the
    ## best model each combined with the AR(1), see anchored_nowcast()) join
    ## the same table and exports, as kind "anchored".
    bench    <- nowcast_fit$benchmarks
    anchored <- nowcast_fit$anchored
    anchored_oos <- if (is.list(anchored) && is.data.frame(anchored$oos)) anchored$oos else NULL
    oos_loss_table <- .oos_loss_table(oos_tab, if (is.list(bench)) bench$oos else NULL, anchored_oos)

    ## The headline (0.0.9.2, see the section "The headline"): the first
    ## series of `headline` with a finite nowcast, reported and exported; and
    ## the out-of-sample chart of the anchored Ensemble and the selected model.
    headline_tab <- .headline_table(nowcast_fit, nowcast_data_all, headline_chain, nowcast_fit$conf_level)
    message(.headline_text(headline_tab, conf_pct))
    headline_record <- .headline_record(nowcast_fit, nowcast_fit$conf_level)
    headline_plot <- .headline_chart(headline_record, headline_tab, start_date, country_name, target_label,
                                     best_model_label, conf_pct,
                                     actual_levels = data.frame(date = data$date, value = data[[target_variable]]),
                                     base_size = base_size, plot_size = plot_size)
    if (!is.null(headline_plot)) {
      if (isTRUE(display_plots)) print(headline_plot)
      if (isTRUE(save_plots))
        ggplot2::ggsave(filename = paste0(fig_folder, "headline_", file_label, ".png"),
                        plot = headline_plot, width = plot_size[1], height = plot_size[2], dpi = 300, bg = "white")
    }
    oos_export <- oos_tab
    if (is.data.frame(oos_tab)) {
      # The benchmark and anchored rows are on the record's scale; they take
      # the record's level columns (`.pred_level`, `actual_level`, 0.0.8.1)
      # through the observed level at the previous date implied by the
      # record itself (actual_level - actual), which is the same at every
      # row of a date.
      add_rows <- function(tab, extra) {
        if (!is.data.frame(extra) || nrow(extra) == 0) return(tab)
        extra <- extra[, intersect(names(tab), names(extra)), drop = FALSE]
        if (all(c(".pred_level", "actual_level") %in% names(tab)) && !".pred_level" %in% names(extra)) {
          lag <- unique(tab[, c("date", "actual", "actual_level")])
          lag <- lag[!duplicated(lag$date), , drop = FALSE]
          lag_level <- (lag$actual_level - lag$actual)[match(extra$date, lag$date)]
          extra$.pred_level  <- extra$.pred_oos + lag_level
          extra$actual_level <- extra$actual + lag_level
        }
        for (v in setdiff(names(tab), names(extra))) extra[[v]] <- NA
        rbind(tab, extra[, names(tab), drop = FALSE])
      }
      if (is.list(bench) && is.data.frame(bench$oos)) oos_export <- add_rows(oos_export, bench$oos)
      if (!is.null(anchored_oos)) oos_export <- add_rows(oos_export, anchored_oos)
    }

    ## The stationarity treatment of the fit (`nowcast_fit$differencing`),
    ## said once, exported with the other tables and returned, because the
    ## KPSS decision can flip with the sample and the record's scale depends
    ## on it.
    differencing <- if (is.data.frame(nowcast_fit$differencing)) nowcast_fit$differencing else NULL
    if (is.data.frame(differencing)) {
      diffed <- differencing$variable[as.logical(differencing$differenced)]
      rule   <- unique(differencing$rule)
      message("Stationarity treatment (", paste(rule, collapse = "/"), "): ",
              if (length(diffed)) paste0(paste(diffed, collapse = ", "), " in first differences; ",
                                         "the other series in levels")
              else "every series in levels",
              ". The out-of-sample record is on the fitted scale; `.pred_level` and ",
              "`actual_level` give it in levels of the target.")
    }

    if(length(nowcast_fit$table_all_ranked$data$wflow_id)>1){
      # Seed the MCS block bootstrap with the run seed so its p-values are
      # bit-reproducible (MCSprocedure's `seed` calls set.seed internally;
      # available from MCS >= 0.2.0).
      MCS_results <- MCS::MCSprocedure(nowcast_loss_all, alpha = 1 - nowcast_fit$conf_level, B = 5000,verbose = FALSE,
                                       seed = nowcast_fit$seed)
      export_MCS <- MCS_results@show
      rownames(export_MCS) <- gsub("normalized_","",rownames(export_MCS))
      # Version-independent survivor set. Under MCS 0.1.3 @show listed only
      # the superior set; under MCS >= 0.2.0 it reports the full elimination
      # path (every starting model), so rownames(@show) no longer identify
      # the survivors. The (1 - alpha) MCS of Hansen et al. (2011) is the set
      # of models whose MCS p-value is >= alpha; apply that rule explicitly.
      #
      # NOTE: this deliberately differs from MCS 0.2.0's own Info$included
      # slot, which filters on the *per-elimination-step* p-value (> alpha)
      # rather than Hansen's MCS p-value (the running max of step p-values
      # along the elimination order). The per-step rule can exclude a model
      # whose MCS p-value survives — e.g. one eliminated at a step p-value
      # of 0.00 that inherits a running-max MCS p-value above alpha. The
      # running-max rule is the definition in Hansen et al. (2011, eq. for
      # \hat{M}_{1-alpha}), so MCS_survivors follows it.
      mcs_alpha <- 1 - nowcast_fit$conf_level
      mcs_pcol  <- grep("^MCS", colnames(export_MCS), value = TRUE)[1]
      if(!is.na(mcs_pcol)){
        MCS_survivors <- rownames(export_MCS)[export_MCS[, mcs_pcol] >= mcs_alpha]
      } else {
        MCS_survivors <- NULL
      }
    } else {
      export_MCS    <- NULL
      MCS_survivors <- NULL
      MCS_loss_basis <- NULL
      MCS_n_obs     <- NULL
      MCS_models_dropped <- NULL
    }
    
    ### Export all relevant info in CSV files

    if(isTRUE(export_csv)){
      write.csv(filtered_results,paste0(save_path,"/nowcast_best_model.csv"))
      write.csv(nowcast_fit$table_all_ranked$data,paste0(save_path,"/loss_all_models.csv"))
      write.csv(nowcast_data_all,paste0(save_path,"/nowcast_all_models.csv"))
      if (has_shap) write.csv(Shapley,paste0(save_path,"/shapley_best_model.csv"))
      if (is.data.frame(SHAPLEY_TOP)) write.csv(SHAPLEY_TOP, paste0(save_path, "/shapley_top_models.csv"), row.names = FALSE)
      if (!is.null(export_MCS)) {
        export_MCS_csv <- as.data.frame(export_MCS)
        export_MCS_csv$loss_basis <- MCS_loss_basis
        export_MCS_csv$n_obs <- MCS_n_obs
        write.csv(export_MCS_csv,paste0(save_path,"/model_confidence_sets.csv"))
      }
      if (is.data.frame(oos_export)) write.csv(oos_export, paste0(save_path,"/nowcast_out_of_sample.csv"))
      if (is.data.frame(differencing)) write.csv(differencing, paste0(save_path,"/differencing.csv"), row.names = FALSE)
      if (is.data.frame(oos_loss_table)) write.csv(oos_loss_table, paste0(save_path,"/loss_out_of_sample.csv"), row.names = FALSE)
      if (is.list(bench) && is.data.frame(bench$nowcast)) write.csv(bench$nowcast, paste0(save_path,"/nowcast_benchmarks.csv"), row.names = FALSE)
      if (is.list(anchored) && is.data.frame(anchored$nowcast)) write.csv(anchored$nowcast, paste0(save_path,"/nowcast_anchored.csv"), row.names = FALSE)
      write.csv(headline_tab, paste0(save_path,"/nowcast_headline.csv"), row.names = FALSE)
      if (is.data.frame(headline_record)) write.csv(headline_record, paste0(save_path,"/nowcast_headline_record.csv"), row.names = FALSE)
      guard_removed <- if (is.list(nowcast_fit$guard)) nowcast_fit$guard$removed else NULL
      if (is.data.frame(guard_removed) && nrow(guard_removed) > 0) write.csv(guard_removed, paste0(save_path,"/nowcast_guarded.csv"), row.names = FALSE)
      cv_guard <- if (is.list(nowcast_fit$diagnostics)) nowcast_fit$diagnostics$cv_guard else NULL
      if (is.data.frame(cv_guard) && any(cv_guard$dropped)) write.csv(cv_guard, paste0(save_path,"/ensemble_cv_guard.csv"), row.names = FALSE)
    }

    out = list(
      nowcast_results = filtered_results,
      norm_shapley = SHAPLEY,
      intercept = intercept_value,
      prediction_plot =  p,
      loss_plot = ploss,
      shapley_plot = Shapleyplot,
      norm_shapley_top = SHAPLEY_TOP,
      shapley_top_plot = ShapleyTopPlot,
      all_models_nowcast = nowcast_data_all %>% dplyr::filter(date >= start_date),
      MCS_results = export_MCS,
      MCS_survivors = MCS_survivors,
      MCS_loss_basis = MCS_loss_basis,
      MCS_n_obs = MCS_n_obs,
      MCS_models_dropped = MCS_models_dropped,
      oos_loss_table = oos_loss_table,
      benchmarks_nowcast = if (is.list(bench)) bench$nowcast else NULL,
      anchored_nowcast = if (is.list(anchored)) anchored$nowcast else NULL,
      headline = headline_tab,
      headline_plot = headline_plot,
      headline_record = headline_record,
      calibration_pool = calibration_pool,
      differencing = differencing
    )

    return(out)
}

# The label of a panel for outputNowcast(): `country_name` when given;
# otherwise the country name countrycode derives from `country_iso3`; when
# the code is unknown to it, `country_iso3` itself, so that a panel that is
# not a country, or a code the catalogue lacks, can be labelled directly.
.panel_label <- function(country_iso3, country_name = NULL) {
  if (!is.null(country_name)) {
    if (!is.character(country_name) || length(country_name) != 1L || is.na(country_name) || !nzchar(country_name)) {
      stop("`country_name` must be a single non-empty string.", call. = FALSE)
    }
    return(country_name)
  }
  if (!is.character(country_iso3) || length(country_iso3) != 1L || is.na(country_iso3) || !nzchar(country_iso3)) {
    stop("`country_iso3` must be a single string: an ISO3 code, or the label of the panel.", call. = FALSE)
  }
  nm <- suppressWarnings(countrycode::countrycode(country_iso3, origin = "iso3c", destination = "country.name"))
  if (is.na(nm)) country_iso3 else nm
}
