#' Nowcast several quarters with a lagged target
#'
#' Forecasts the rows of `data_test` with every model of a Modeltime table
#' when the lagged target is among the predictors (`lags_y > 0` in
#' [macroNowcast()]) and more than one quarter has no target value. On the
#' second and later nowcast rows the lag columns `l1<depvar>`,
#' `l2<depvar>`, ... point to quarters that have no value yet; each model
#' fills those cells with its own prediction of the earlier rows, one row at
#' a time, and then forecasts all the rows together with a split-conformal
#' interval, as [macroNowcast()] does for a single nowcast row.
#'
#' [macroNowcast()] and [extract_all_results()] do this themselves since
#' 0.0.9.9; the function is kept for direct use on a Modeltime table. Before
#' 0.0.9.9 it assumed one lag column per forecast step and failed beyond two
#' nowcast rows.
#'
#' @param mdltime_table A Modeltime table of fitted workflows.
#' @param data_train The fitted rows (complete cases), in date order.
#' @param data_test The nowcast rows (target `NA`), in date order, with the
#'   lag columns of the target as [macroNowcast()] builds them.
#' @param depvar The name of the target.
#' @param model_names Labels for the models, in the order of the table.
#' @param FORECAST_HORIZON Ignored since 0.0.9.9 (the nowcast rows are the
#'   rows of `data_test`); kept for compatibility.
#' @param conf_level The level of the conformal interval. Default 0.9.
#' @param seed The seed set before each model's conformal forecast. Default 1234.
#'
#' @return The forecast table of [modeltime::modeltime_forecast()] for the
#'   rows of `data_test`: `.model_id`, `.model_desc` (the model label),
#'   `.key` (`"prediction"`), `.index`, `.value`, `.conf_lo`, `.conf_hi`;
#'   one block per model.
#'
#' @examples
#' \dontrun{
#' recursive_nowcast(
#'   mdltime_table = my_modeltime_table,
#'   data_train = training_data,
#'   data_test = test_data,
#'   depvar = "gdp",
#'   model_names = c("Elast", "RF"),
#'   conf_level = 0.9
#' )
#' }
#'
#' @export
recursive_nowcast <- function(mdltime_table, data_train, data_test, depvar, model_names,
                              FORECAST_HORIZON = nrow(data_test), conf_level = 0.9, seed = 1234) {
  lag_cols <- grep(paste0("^l[0-9]+", depvar, "$"), names(data_test), value = TRUE)
  lags_y   <- length(lag_cols)
  data_all <- dplyr::bind_rows(data_train, data_test) %>% dplyr::arrange(date)

  out <- NULL
  for (l in seq_len(nrow(mdltime_table))) {
    fit <- mdltime_table$.model[[l]]
    data_l <- .fill_target_lags_model(fit, data_all, depvar, lags_y)
    set.seed(seed)
    calibrated <- mdltime_table[l, ] %>%
      modeltime::modeltime_calibrate(new_data = data_l, quiet = TRUE)
    fc <- calibrated %>%
      modeltime::modeltime_forecast(new_data = data_l, actual_data = data_train,
                                    conf_interval = conf_level, conf_method = "conformal_split") %>%
      dplyr::filter(.key == "prediction", .index %in% data_test$date)
    fc$.model_desc <- model_names[l]
    out <- rbind(out, fc)
  }
  out
}
