# UNCERTAIN — not called from macroNowcast/outputNowcast pipeline, but provides
# standalone per-date SHAP analysis (different from outputNowcast's inline SHAP).
# May be used directly by end users. Retained for review.
#' Compute and Visualize Shapley Values for GDP Nowcast Model
#'
#' This function calculates Shapley values for a fitted GDP nowcast model using the DALEX framework.
#' It generates contribution plots for selected dates, showing how each variable influences the nowcast.
#' Optionally, plots can be displayed and saved to disk.
#'
#' @param nowcast_fit A fitted nowcast model object containing `final_fit`, `formula_nowcast`, and `data_nowcast`.
#' @param country_iso3 A character string: the ISO3 code of the country,
#'   from which the display name is derived with \pkg{countrycode}; a code
#'   it does not know (a region, a panel that is not a country) is used as
#'   the label itself. Since 0.0.9.9, as in [outputNowcast()]; an unknown
#'   code gave an `NA` title before.
#' @param sel_date A scalar or vector of dates (as character or Date objects) for which to compute Shapley values.
#' @param model_id ID of the model for which to obtain Shapley values (to be obtained from nowcast_fit$all_results$wflow_id). Default to NULL. In that case Shapley values are produced for the best model according to the selected metric.
#' @param save_path A character string specifying the directory path to save plots. Defaults to the current working directory.
#' @param save_plots Logical; if `TRUE`, saves the Shapley plots as PNG files in a subdirectory under `save_path`.
#' @param display_plots Logical; if `TRUE`, displays each Shapley plot in the R graphics window.
#' @param country_name An optional label for the panel, used in the titles
#'   and the file names in place of the name derived from `country_iso3`.
#' @param shap_B Integer. Number of Monte-Carlo permutations drawn by the
#'   sampling Shapley estimator per date. Larger values stabilise the
#'   per-predictor contributions at linear cost per explained date (the
#'   sampler is O(shap_B x J) model-prediction batches per date, with J the
#'   number of predictors); results are bit-reproducible for the run seed at
#'   any `shap_B`. Defaults to `100L`.
#'
#' @return A list of lists, each containing:
#' \describe{
#'   \item{values}{A data frame of Shapley contributions for each variable (excluding intercept and date).}
#'   \item{plot}{A ggplot2 object visualizing the Shapley decomposition for the selected date.}
#' }
#'
#' @details
#' The function uses `DALEXtra::explain_tidymodels()` to wrap the fitted model and `DALEX::predict_parts()` to compute
#' Shapley values for each selected date. It filters out irrelevant variables (e.g., intercept, date) and plots the
#' contributions using `ggplot2`. The intercept value is included in the subtitle of each plot.
#'
#' @examples
#' \dontrun{
#' shap_values(nowcast_fit = my_model,
#'             country_iso3 = "USA",
#'             sel_date = as.Date(c("2023-03-01", "2023-06-01")),
#'             save_path = "results/",
#'             save_plots = TRUE,
#'             display_plots = TRUE)
#' }
#'
#'
#' @export
#'
shap_values <- function(nowcast_fit, country_iso3, sel_date = NULL, model_id = NULL, save_path = getwd(), save_plots = FALSE, display_plots = FALSE, shap_B = 100L, country_name = NULL){

  if(is.null(sel_date))
    stop("Specify a scalar or vector of dates for which to obtain the Shapley values.")

  shap_B <- as.integer(shap_B)
  if (is.na(shap_B) || shap_B < 1) stop("`shap_B` must be a positive integer.")

  if(!(class(sel_date) %in% "Date"))
    stop("The object `sel_date` must be of class `Date`.")

  # Normalize dates to character for labels and Date for filtering
  sel_date_chr <- as.character(sel_date)

  # The label of the panel (see .panel_label() in outputNowcast.R): the
  # given name, else the country name of the code, else the code itself.
  country_name <- .panel_label(country_iso3, country_name)
  file_label   <- gsub("[/\\\\:*?\"<>|]", "_", country_name)
  depvar  <- as.character(nowcast_fit$formula_nowcast)[[2]]

  # Create directories to export plots and database in excel format if they do not exist already
  if(isTRUE(save_plots)){

    out_folder <- file.path(save_path, "shapley_outputs")
    fig_folder <- paste0(save_path,"/figs/")
    dir.create(out_folder, showWarnings = FALSE, recursive = TRUE)
    dir.create(fig_folder, showWarnings = FALSE, recursive = TRUE)

  }

  data_final <- nowcast_fit$data_nowcast %>% na.omit()

  if(!is.null(model_id)){
    best_results <- nowcast_fit$all_results %>%
                      extract_workflow_set_result(id = model_id) %>%
                        select_best(metric=nowcast_fit$metric)

    fit_model <-
      nowcast_fit$all_results %>%
      extract_workflow(id = model_id) %>% # use chosen type
      finalize_workflow(best_results) %>% #use best tuning parameters
      parsnip::fit(data_final)

  } else {

      fit_model <-nowcast_fit$final_fit
      model_id  <- nowcast_fit$best_model_name
  }

  # --- DALEX explainer ---
  expl <- DALEXtra::explain_tidymodels(
    fit_model,
    data = nowcast_fit$data_nowcast %>% dplyr::select(-!!sym(depvar)),
    y = nowcast_fit$data_nowcast[,depvar])

  # Sampling Shapley estimator (Strumbelj-Kononenko), seeded with the run
  # seed for bit-reproducibility (the sampler draws shap_B Monte-Carlo
  # permutations per date), then converted to the break_down layout the
  # code below expects.
  shap <- sapply(sel_date,function(u){ set.seed(nowcast_fit$seed);
                .shap_as_breakdown(DALEX::predict_parts(explainer = expl,
                new_observation = nowcast_fit$data_nowcast %>% dplyr::select(-!!sym(depvar)) %>% dplyr::filter(date %in% u),
                type = "shap", B = shap_B)) },
                simplify = FALSE)

  # If the dependent variable is not stationary add an additional contribution to the explainer
  if(nowcast_fit$nonstat_depvar == 1){
    nowcast_chosen_model <- extract_all_results(nowcast_fit, model_names = model_id, conf_level = nowcast_fit$conf_level) %>%
                                dplyr::filter(.model_desc == model_id) %>%
                                dplyr::select(date,.pred)

    shap <- sapply(1:length(sel_date), function(u){temp_contribution <- shap[[u]]$contribution;
                                          cum_contribution <- sum(temp_contribution[1:(length(temp_contribution)-1)]);
                                          shap[[u]]$contribution[length(shap[[u]]$contribution)] <- nowcast_chosen_model$.pred[nowcast_chosen_model$date == sel_date];
                                          temp_contribution[length(temp_contribution)+1] <- nowcast_chosen_model$.pred[nowcast_chosen_model$date == sel_date];
                                          temp_contribution <-  temp_contribution[length(temp_contribution)] -  temp_contribution[length(temp_contribution)-1];
                                          return(dplyr::add_row(shap[[u]], variable = paste("Lagged GDP = ",round(temp_contribution,3)), contribution = temp_contribution,variable_name = "Lagged GDP",
                                                          variable_value = as.character(temp_contribution), cumulative = cum_contribution + temp_contribution, sign = "1s", position = 0, label = "workflow", .before = nrow(shap[[u]])))
                                          }, simplify = FALSE)
  }

  # collectors for Excel
  all_contrib  <- vector("list", length(sel_date))

  list_shap <- vector("list", length(sel_date))

  for(j in 1:length(sel_date)){

    Shapley <- as.data.frame(shap[[j]])

    intercept_value <- Shapley %>%
      dplyr::filter(variable_name == "intercept") %>%
      dplyr::select(2, 3)

    intercept_value <- as.numeric(intercept_value[1, 1])

    SHAPLEY <- Shapley %>%
      dplyr::filter(!variable_name == "intercept") %>%
        dplyr::select(2, 3) %>%
          dplyr::filter(variable_name != "" & variable_name != "date") %>%
            dplyr::rename("variable" = 2, "contribution" = 1) %>%
              dplyr::filter(contribution != 0) %>%
                dplyr::mutate(date = sel_date[j]) %>%
                  dplyr::mutate(intercept = intercept_value) %>%
                    dplyr::relocate(date, intercept)

    # store for Excel
    all_contrib[[j]] <- SHAPLEY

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
      labs(title = paste0(country_name, ": Shapley Decomposition for the ", depvar, " Nowcast (", sel_date_chr[j], ")"),
           subtitle = paste0("Model: ", gsub("^normalized_", "", model_id), ". Units of ", depvar,
                             " added or subtracted from an intercept (in-sample mean prediction) of ",
                             round(intercept_value, 2), "."))

    if(isTRUE(display_plots)){Shapleyplot; Sys.sleep(30)}

    # Save the plot
    if(isTRUE(save_plots))
      ggsave(paste0(fig_folder,"shapley_values_", file_label, "_", sel_date[j],".png"),
             plot = Shapleyplot,
             width = 8, height = 5,
             dpi = 600, units = "in", device = "png", bg = "white")


    list_shap[[j]]$values <- SHAPLEY
    list_shap[[j]]$plot <- Shapleyplot

  }

  # ---- write single Excel file with all contributions + intercepts ----
  if (isTRUE(save_plots)) {
    combined <- dplyr::bind_rows(all_contrib)
    safe_country <- gsub("\\s+", "_", file_label)
    out_file <- file.path(out_folder, paste0("shapley_", safe_country, "_", format(Sys.Date(), "%Y%m%d"), ".csv"))
    write.csv(combined, out_file, row.names = FALSE)
    message("Saved: ", out_file)
  }


  return(list_shap)

}
