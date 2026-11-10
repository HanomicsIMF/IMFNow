#' Generate Nowcast Output
#'
#' This function produces nowcast output for a specified country using a fitted model. It generates plots and saves the results as CSV files.
#'
#' @param nowcast_fit A fitted model object that contains the nowcast formula and predictions.
#' @param country_iso3 A character string representing the ISO3 code of the country for which the nowcast is generated.
#' @param start_date A Date object representing the start date for the analysis. Defaults to "2018-01-01".
#' @param save_path A character string indicating the directory path where results and plots will be saved. Defaults to the current working directory.
#' @param export_csv A logical value indicating whether to save main outputs to csv files. Defaults to FALSE.
#' @param display_plots A logical value indicating whether to display plots. Defaults to FALSE.
#' @param save_plots A logical value indicating whether to save plots to the specified save path. Defaults to FALSE.
#'
#' @return A list containing the following elements:
#' \item{nowcast_results}{A data frame containing the nowcast results including actual, predicted, and confidence intervals.}
#' \item{norm_shapley}{A data frame of Shapley values showing the contribution of each variable to the prediction.}
#' \item{prediction_plot}{A ggplot object of the nowcast results.}
#' \item{loss_plot}{A ggplot object comparing the loss metrics of all models.}
#' \item{shapley_plot}{A ggplot object visualizing the Shapley decomposition.}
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
#' \item{oos_loss_table}{Data frame comparing every model, the Ensemble and
#'   the univariate benchmarks (naive carry-forward, four-quarter moving
#'   average, AR(1); see \code{\link{univariate_benchmarks}}) on the dates of
#'   the out-of-sample record where the Ensemble is finite: \code{model},
#'   \code{kind}, \code{n}, \code{rmse}, \code{mae}, \code{me} and
#'   \code{rmse_rel_naive}; sorted by RMSE. Exported as
#'   \code{loss_out_of_sample.csv}; the benchmark rows are also appended to
#'   \code{nowcast_out_of_sample.csv}. \code{NULL} when the fit has no
#'   out-of-sample record.}
#' \item{benchmarks_nowcast}{The benchmarks' level forecasts for the nowcast
#'   dates (\code{date}, \code{.model_desc}, \code{.pred}, \code{window_n});
#'   exported as \code{nowcast_benchmarks.csv}.}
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

outputNowcast <- function(nowcast_fit, country_iso3, start_date = as.Date("2018-01-01"), save_path = getwd(), export_csv = FALSE, display_plots = FALSE, save_plots = FALSE){

    country_name <- countrycode::countrycode(country_iso3,origin="iso3c",destination="country.name")
    target_variable <- as.character(nowcast_fit$formula_nowcast)[[2]]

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

    # Create plot
    p <- ggplot2::ggplot(filtered_results, aes(x = date)) +
      ggplot2::geom_line(aes(y = actual, color = "GDP Growth"), linewidth = 1) +
      ggplot2::geom_line(aes(y = nowcast, color = "Nowcast"),linewidth = 1) +
      ggplot2::geom_line(aes(y = lower, color = "Nowcast"), linetype = "dashed") +
      ggplot2::geom_line(aes(y = upper, color = "Nowcast"), linetype = "dashed") +
      ggplot2::scale_color_manual(name ="",values = c("GDP Growth" = as.character(.corp_cols["plotdarkblue"]), "Nowcast" = as.character(.corp_cols["plotorange"]))) +
      ggplot2::labs(title = paste0("Nowcasting Output - ", country_name,
                                   ": ", target_label, " (best model: ", best_model_label,
                                   if (!is.null(conf_pct)) paste0(", ", conf_pct, " prediction interval") else "", ")"),
           x = "Date", y = paste0(target_label, " / Nowcast")) +
      ggplot2::theme(legend.position = "bottom",
                legend.justification = c("right", "top")) +
      IMFNow::theme_IMF()

    if(isTRUE(display_plots)){p; Sys.sleep(30)}

    # Save plot
    if(isTRUE(save_plots))
        ggplot2::ggsave(filename = paste0( fig_folder, "nowcast_",  country_name, ".png"),
                        plot = p, width = 10, height = 6, dpi = 300, bg = "white")


    # Plot RMSE for all models
    loss_table <- nowcast_fit$table_all_ranked$data
    loss_table$wflow_id <- factor(loss_table$wflow_id , levels=loss_table$wflow_id)
    ploss <- ggplot2::ggplot(loss_table, aes(x=wflow_id))

    ploss <- ploss + geom_boxplot(aes(lower=mean-std_err,upper=mean+std_err,middle=mean,ymin=mean-3*std_err,ymax=mean+3*std_err,fill=wflow_id),stat="identity", show.legend = FALSE) +
      labs(caption = paste0("Cross-validated ", metric_name,
                            if (metric_lower_better) " (lower is better)" else " (higher is better)",
                            " for all models, ", country_name,
                            ": mean and one-standard-error band across block-bootstrap replications. Best model: ",
                            best_model_label),
           y = paste0("Cross-validated ", metric_name)) +
      IMFNow::theme_IMF() +
      xlab("")+
      theme(legend.title.position = "left",axis.text.x = element_text( angle=45,hjust = 1,  face="italic", size=7, color="black") ,
            plot.caption = element_text(size= 10, color = "black", face = "bold"))

    if(isTRUE(display_plots)){ploss; Sys.sleep(30)}

    # Save plot
    if(isTRUE(save_plots))
        ggplot2::ggsave(filename = paste0( fig_folder, "loss_comparison_", country_name, ".png"),
               plot = ploss, width = 10, height = 6, dpi = 300, bg = "white")

    ## Shapley values
    shapley_prediction <- nowcast_fit$shap
    Shapley <- as.data.frame(shapley_prediction)

    intercept_value <- Shapley %>%
      dplyr::filter(variable_name == "intercept") %>%
      dplyr::pull(contribution)
    intercept_value <- intercept_value[1]

    SHAPLEY <- Shapley %>%
      dplyr::filter(!variable_name %in% c("intercept", "")) %>%
      dplyr::select(contribution, variable_name) %>%
      dplyr::rename("variable" = variable_name) %>%
      dplyr::filter(contribution != 0)

    # Create the plot
    Shapleyplot <- ggplot2::ggplot(data = SHAPLEY, aes(x = reorder(variable, contribution), y = contribution)) +
      geom_bar(fill = .corp_cols["plotblue"], stat = "identity") +
      geom_text(aes(label = round(contribution, 1)), vjust = -0.3, size = 2) +
      coord_flip() +
      theme(axis.text.x = element_text(size = 7),
            axis.text.y = element_text(size = 7),
            plot.title = element_text(size = 10),
            plot.caption = element_text(size = 7),
            plot.subtitle = element_text(size = 10),
            plot.background = element_blank(),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_blank()) +
      IMFNow::theme_IMF() +
      labs(y = "", x = "") +
      labs(title = paste0(country_name, ": Shapley Decomposition for the ", target_label, " Nowcast"),
           subtitle = paste0("Model: ", best_model_label, ". Units of ", target_label,
                             " added or subtracted from an intercept (in-sample mean prediction) of ",
                             round(intercept_value, 2), "."))

    if(isTRUE(display_plots)){Shapleyplot; Sys.sleep(30)}

    # Save the plot
    if(isTRUE(save_plots))
      ggplot2::ggsave(paste0(fig_folder,"shapley_values_", country_name, ".png"),
             plot = Shapleyplot,
             width = 8, height = 5,
             dpi = 600, units = "in", device = "png", bg = "white")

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
    ## date (and the Ensemble's, where all models are finite). Those are the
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
    bench <- nowcast_fit$benchmarks
    oos_loss_table <- .oos_loss_table(oos_tab, if (is.list(bench)) bench$oos else NULL)
    oos_export <- if (is.data.frame(oos_tab) && is.list(bench) && is.data.frame(bench$oos)) {
      rbind(oos_tab, bench$oos[, names(oos_tab)])
    } else oos_tab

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
      write.csv(Shapley,paste0(save_path,"/shapley_best_model.csv"))
      if (!is.null(export_MCS)) {
        export_MCS_csv <- as.data.frame(export_MCS)
        export_MCS_csv$loss_basis <- MCS_loss_basis
        export_MCS_csv$n_obs <- MCS_n_obs
        write.csv(export_MCS_csv,paste0(save_path,"/model_confidence_sets.csv"))
      }
      if (is.data.frame(oos_export)) write.csv(oos_export, paste0(save_path,"/nowcast_out_of_sample.csv"))
      if (is.data.frame(oos_loss_table)) write.csv(oos_loss_table, paste0(save_path,"/loss_out_of_sample.csv"), row.names = FALSE)
      if (is.list(bench) && is.data.frame(bench$nowcast)) write.csv(bench$nowcast, paste0(save_path,"/nowcast_benchmarks.csv"), row.names = FALSE)
    }

    out = list(
      nowcast_results = filtered_results,
      norm_shapley = SHAPLEY,
      intercept = intercept_value,
      prediction_plot =  p,
      loss_plot = ploss,
      shapley_plot = Shapleyplot,
      all_models_nowcast = nowcast_data_all %>% dplyr::filter(date >= start_date),
      MCS_results = export_MCS,
      MCS_survivors = MCS_survivors,
      MCS_loss_basis = MCS_loss_basis,
      MCS_n_obs = MCS_n_obs,
      MCS_models_dropped = MCS_models_dropped,
      oos_loss_table = oos_loss_table,
      benchmarks_nowcast = if (is.list(bench)) bench$nowcast else NULL
    )

    return(out)
}
