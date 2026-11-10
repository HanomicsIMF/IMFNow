#' Macro Nowcasting Function
#'
#' This function performs macroeconomic nowcasting using specified models on training data. It creates a workflow for tuning various models
#' based on a formula and evaluates their performance using a specified metric. The function also provides predictions along with
#' model selection based on the best performance.
#'
#' @param formula A formula specifying the model structure (e.g., `gdp ~ .`).
#' @param data A data frame containing the data. In the last row of the data the dependent variable should be missing for nowcast evaluation.
#' @param lags_y An integer specifying the number of lags of the dependent variable to include as predictors. Default is 0.
#' @param lags_x An integer specifying the number of lags of the independent variables to include as predictors. Default is 0.
#' @param models_list A list of models to be used in the nowcasting process. Default is `.default_models`.
#' @param metric_select A character string indicating the metric used to tune,
#'   rank and select the models. One of the seven metrics computed on every
#'   resample: `"rmse"` (default), `"mae"`, `"huber_loss"`,
#'   `"huber_loss_pseudo"`, `"rsq"`, `"ccc"` (concordance correlation
#'   coefficient) or `"macf"` (the package's absolute first-order residual
#'   autocorrelation metric). Other yardstick metrics are not currently
#'   accepted.
#' @param conf_level A numeric value specifying the confidence level for predictions. Default is 0.9.
#' @param cv_param A list of parameters for the cross-validation scheme. See `help(IMFNow::cv_plan_custom)` for details. Default to `reps = 99`, `block_size = NULL`.
#' @param grid_levels An integer indicating the number of grid levels for tuning. Default is 100.
#' @param seed An integer for setting the random seed for reproducibility. Default is 1234.
#' @param verbose A logical value indicating whether to print detailed output during processing. Default is FALSE.
#' @param tuning A logical value indicating whether to tune the models. If FALSE, a previously tuned `grid_results` object must be provided. Default is TRUE.
#' @param grid_results The tuning to reuse when `tuning = FALSE`: either a
#'   tuning spec (`$tuning_spec` of a previous fit, or [extract_tuning()] /
#'   [load_tuning()]) or the full `$all_results` workflow set of a previous
#'   fit. The two give the same refresh; the spec is kilobytes where the
#'   workflow set is hundreds of megabytes. With a spec, `difference` left at
#'   its default replays the spec's stored differencing decisions. Before the
#'   refresh, [check_tuning()] compares the tuning with `data` (and with
#'   `models_list` when one is passed): a different target, predictor set or
#'   model list stops with a condition of class `imfnow_tuning_incompatible`;
#'   a different sample window, a stale tuning or other package versions
#'   warn. Default is NULL.
#' @param conf_method Character string: \code{"jackknife"} (default) for expanding-window conformal calibration, or \code{"split"} for a single temporal block split.
#' @param individual_multiplicative Logical. When \code{TRUE}, per-model prediction
#'   intervals are studentised by the within-model top-\emph{K} hyperparameter
#'   pseudo-population before the conformal quantile is taken (PCS-UQ
#'   calibration). Useful at small sample sizes where raw per-model conformity
#'   scores saturate. Defaults to \code{FALSE}, in which case each per-model
#'   interval uses the additive quantile of that model's best-configuration
#'   expanding-window errors -- the same \code{tune::select_best()}
#'   configuration whose full-sample fit provides \code{.pred}. Passed to
#'   \code{\link{extract_all_results}}, whose details section documents the
#'   calibration and its caveats.
#' @param top_k Integer. Number of top hyperparameter configurations used by
#'   \code{\link{extract_all_results}} to form the within-model ensemble and
#'   multiplicative pseudo-population. Larger values increase calibration
#'   stability at linear cost in the conformity-score loop. Defaults to \code{10}.
#' @param compute_intervals Logical. When \code{FALSE}, skip the call to
#'   \code{\link{extract_all_results}} that builds ensemble-adjusted intervals
#'   and the per-model multi-level interval table. The returned \code{nowcast}
#'   still carries the modeltime conformal-split interval; only the
#'   ensemble adjustment and \code{nowcast_all_models} are skipped.
#'   Use this for accuracy/model-selection studies where coverage is not the
#'   subject of analysis. Defaults to \code{TRUE}.
#' @param compute_shap Logical. When \code{FALSE}, skip the DALEX/DALEXtra
#'   explainer and SHAP computation. Defaults to \code{TRUE}.
#' @param shap_B Integer. Number of Monte-Carlo permutations drawn by the
#'   sampling Shapley estimator (\code{DALEX::predict_parts(type = "shap")}).
#'   Larger values stabilise the per-predictor contributions across
#'   re-estimations at linear cost in the SHAP step; results are
#'   bit-reproducible for the run \code{seed} at any \code{shap_B}.
#'   Defaults to \code{100L}.
#' @param difference Controls the automatic stationarity treatment. `"auto"`
#'   (default) tests the target and every predictor with the KPSS test
#'   embedded in [forecast::auto.arima()] and first-differences a series when
#'   the selected order has `d > 0` (the target's nowcast is back-transformed
#'   to levels). `"none"` switches the test and the differencing off.
#'   A character vector of variable names differences exactly those series
#'   (target and/or predictors) and leaves the rest in levels, without
#'   running the test. A data frame as returned in `$differencing` by a
#'   previous fit replays that fit's decisions; use it for `tuning = FALSE`
#'   refreshes so that the refresh applies the same transformation as the
#'   tuning run. The decisions actually applied are returned in
#'   `$differencing`.
#' @param na_handling Character. Strategy for handling missing values in the
#'   \emph{predictor} columns (the trailing-NA convention applies to the
#'   dependent variable separately and is preserved under every mode). One of:
#'   \describe{
#'     \item{\code{"impute_linear"} (default)}{NAs in predictors are imputed
#'       via \code{\link[recipes]{step_impute_linear}} inside the tidymodels
#'       recipes (for every non-ARIMAX engine) and via
#'       \code{\link{impute_predictors_linear}} applied to the xreg matrix (for
#'       the ARIMAX route). This preserves prediction rows whose target is
#'       missing AND whose predictors are partially missing
#'       (publication-lag ragged edges). A row with two or more missing
#'       predictors, which the recipe step cannot impute (it regresses each
#'       predictor on all the others), is filled before the recipes by
#'       \code{\link{impute_predictors_linear}}: each gap from the predictors
#'       observed in that row, forward fill as the fallback (warning).}
#'     \item{\code{"drop_row"}}{Historical behaviour: any row with at least
#'       one missing predictor is dropped, including any prediction rows that
#'       would otherwise have been nowcasted. A warning names the dropped
#'       prediction rows.}
#'     \item{\code{"forward_fill"}}{Predictor NAs are filled with the most
#'       recent non-missing value via \code{\link[tidyr]{fill}}
#'       (\code{.direction = "down"}). Suitable for slow-moving indicators.}
#'     \item{\code{"drop_predictor"}}{Any predictor column containing at least
#'       one NA is removed before model fitting. A message names the dropped
#'       columns.}
#'     \item{\code{"require_complete"}}{The function errors if any predictor
#'       has a missing value in any row.}
#'   }
#' @return A list containing:
#' - `nowcast`: Predictions from the final fitted model.
#' - `table_all_ranked`: A table of all ranked models based on the selected metric.
#' - `best_model_name`: The name of the best performing model.
#' - `best_model_tuning_params`: The tuning parameters of the best model.
#' - `final_fit`: The final fitted model using all data.
#' - `shap`: SHAP values for the final model.
#' - `nowcast_all_models`: Per-model and Ensemble predictions with intervals at
#'   every confidence level (see [extract_all_results()]); `NULL` when
#'   `compute_intervals = FALSE` or the interval step failed.
#' - `nowcast_oos`: Out-of-sample predictions of every model and the Ensemble
#'   at each conformal calibration date (columns `date`, `.model_desc`,
#'   `.pred_oos`, `actual`, `window_n`), produced by refitting each model on
#'   data strictly before the date. This is the loss input that
#'   [outputNowcast()] uses for the Model Confidence Set. `NULL` when
#'   intervals were not computed. In first differences when the target was
#'   differenced.
#' - `benchmarks`: Univariate benchmarks of the target (see
#'   [univariate_benchmarks()]): `oos`, the naive, MA(4) and AR(1) one-step
#'   forecasts at every date of `nowcast_oos`, in its layout and on its scale
#'   (`NULL` when intervals were not computed), and `nowcast`, their level
#'   forecasts for the nowcast dates (`date`, `.model_desc`, `.pred`,
#'   `window_n`).
#' - `intervals_failed`: `TRUE` when the interval step failed (its error
#'   message in `intervals_error`); the failure is also raised as a warning
#'   and [outputNowcast()] reports it. `FALSE` otherwise, also when
#'   `compute_intervals = FALSE`.
#' - `all_results`: Results of the grid tuning process.
#' - `formula_nowcast`: The formula used to fit the regression model.
#' - `data_nowcast`: The data used to fit the regression model.
#' - `na_handling`: The missing-data strategy actually applied (echoes the
#'   resolved `na_handling` argument).
#' - `na_summary`: Data frame with per-predictor share of NAs over the full
#'   sample (`na_share`) and over the rows intended for nowcasting
#'   (`na_share_tail`).
#' - `differencing`: Data frame with one row per series (`variable`,
#'   `differenced`, `rule` in `"kpss"`, `"user"` or `"none"`, and `kpss_d`,
#'   the ARIMA differencing order selected under the test), recording the
#'   stationarity treatment applied. Can be passed back as `difference` to
#'   replay the same decisions.
#' - `tuning_spec`: The compact tuning object (see [tuning_spec]) to pass as
#'   `grid_results` to a later `tuning = FALSE` refresh. After a tuning run
#'   it is built from this run's results; after a refresh it is the spec the
#'   refresh used (built from `grid_results` when a full workflow set was
#'   passed), so the tuning carries forward unchanged.
#' @details The function preprocesses the data, sets up cross-validation splits, and builds a recipe for model tuning. It then
#' evaluates each model based on the specified metric and returns the best-performing model and its predictions.
#'
#' @examples
#' \dontrun{
#' # Example usage of the macroNowcast function
#' library(tidymodels)
#' macro_results <- macroNowcast(gdp ~ ., data = training_data, models_list = list(model1, model2))
#' }
#'
#' @export
#'
macroNowcast <- function(formula,
                         data,
                         lags_y = 0,
                         lags_x = 0,
                         models_list = .default_models,
                         metric_select = "rmse",
                         conf_level = 0.9,
                         cv_param  =  list(reps = 99, block_size = NULL),
                         grid_levels = 100,
                         seed = 1234,
                         verbose = FALSE,
                         tuning = TRUE,
                         grid_results = NULL,
                         conf_method = c("jackknife", "split"),
                         individual_multiplicative = FALSE,
                         top_k = 10L,
                         compute_intervals = TRUE,
                         compute_shap = TRUE,
                         shap_B = 100L,
                         difference = "auto",
                         na_handling = c("impute_linear", "drop_row",
                                         "forward_fill", "drop_predictor",
                                         "require_complete")){

  conf_method <- match.arg(conf_method)
  na_handling <- match.arg(na_handling)

  ### Define the new metric
  macf  <- yardstick::new_numeric_metric(macf, direction = "minimize")

  ### CHECK SOME BASELINE PARAMETERS
  if(!inherits(formula, "formula")){
    stop("formula should be of class formula, e.g. gdp ~ .")
  }

  # Convert data to data_frame
  data <- as.data.frame(data)

  ### Check that the database contains an object of class `Date`
  # Use inherits() to handle multi-class columns (e.g. POSIXct has c("POSIXct","POSIXt"))
  is_date_col <- sapply(data, inherits, "Date")
  if(sum(is_date_col) == 0){
    stop("Please provide one variable of class `Date` to run the code. \n
         Run `sapply(data,class)` to check the class of the variables in your database. \n
         If the variable containing a time stamp is defined as a `character`, use the function `as.Date` to convert it to Date. \n
         See `help(as.Date)`.")
  }

  ### Check that a tuning spec or an object of class `workflow_set` is provided when tuning is FALSE
  if(!isTRUE(tuning) & is.null(grid_results)){
    stop("If you do not want to tune the models, please provide in `grid_results` the tuning spec ",
         "(`$tuning_spec`) or the `all_results` object of class `workflow_set()` of a previous tuning.")
  }
  if (!is.null(grid_results) && !.is_tuning_spec(grid_results) && !inherits(grid_results, "workflow_set")) {
    stop("`grid_results` must be a tuning spec (class `imfnow_tuning_spec`) or a `workflow_set`.")
  }
  if (.is_tuning_spec(grid_results)) {
    .validate_tuning_spec(grid_results)
    # With a spec and `difference` left at its default, replay the stored
    # decisions so the refresh applies the tuning run's transformation.
    if (missing(difference) && is.data.frame(grid_results$differencing)) {
      message("Replaying the differencing decisions stored in the tuning spec ",
              "(pass `difference` explicitly to override).")
      difference <- grid_results$differencing
    }
  }
  # The tuning as supplied, kept for the returned `tuning_spec` (a refresh
  # from a full workflow set overwrites `grid_results` below).
  tuning_input <- grid_results

  ### Check that there are no columns containing only missing values, remove them
  ### and issue a warning
  all_na_cols <- names(data)[apply(data, 2, function(x) all(is.na(x)))]
  if(length(all_na_cols) > 0){
    warning("Variables with only missing values: ",
            paste(all_na_cols, collapse = ", "), ". Dropping from data.")
    data <- data[, !(names(data) %in% all_na_cols)]
  }

  # Find and rename the variable of class Date in the data frame
  is_date_col <- sapply(data, inherits, "Date")
  date_col_name <- names(data)[is_date_col][1]
  date_var <- data[[date_col_name]]
  data[[date_col_name]] <- NULL
  data <- data %>% mutate(date = date_var)

  ### Check the dependent variable for stationarity. If variable is nonstationary
  ### issue a warning and predict first differences
  depvar        <- as.character(formula)[[2]]

  # Window of the input data and its observed-target rows, recorded in the
  # tuning spec (the references of check_tuning()'s sample checks).
  input_window <- list(data_start = min(data$date), data_end = max(data$date),
                       n_obs = if (depvar %in% names(data)) sum(!is.na(data[[depvar]])) else NA_integer_)

  ### Handle missing values in the explanatory variables according to `na_handling`.
  ### Trailing rows with `depvar == NA` are the rows to be nowcasted; we must
  ### preserve them. The risk is row deletion when a predictor is also NA in
  ### those rows (a publication-lag ragged edge), which silently breaks the
  ### trailing-NA convention. We therefore:
  ###   1. Compute a per-predictor summary of NAs in the full sample and in the
  ###      trailing window (rows with depvar NA).
  ###   2. Issue a warning naming any prediction row that has predictor NAs.
  ###   3. Dispatch on `na_handling` to impute, fill, drop the row, drop the
  ###      predictor column, or error out.
  predictor_vars <- setdiff(names(data), c(depvar, "date"))
  rows_with_pred_NA <- if (length(predictor_vars) > 0L) {
    apply(data[, predictor_vars, drop = FALSE], 1L, function(x) any(is.na(x)))
  } else {
    rep(FALSE, nrow(data))
  }
  target_NA <- is.na(data[[depvar]])

  na_summary <- data.frame(
    variable      = predictor_vars,
    na_share      = vapply(data[, predictor_vars, drop = FALSE],
                           function(x) mean(is.na(x)), numeric(1)),
    na_share_tail = vapply(data[target_NA, predictor_vars, drop = FALSE],
                           function(x) mean(is.na(x)), numeric(1)),
    row.names     = NULL,
    stringsAsFactors = FALSE
  )

  lost_nowcast_rows <- which(rows_with_pred_NA & target_NA)
  if (length(lost_nowcast_rows) > 0L) {
    affected_dates <- paste(format(data$date[lost_nowcast_rows]), collapse = ", ")
    affected_cols <- unique(unlist(lapply(lost_nowcast_rows, function(i) {
      predictor_vars[is.na(unlist(data[i, predictor_vars]))]
    })))
    msg <- paste0(
      length(lost_nowcast_rows),
      " row(s) intended for nowcasting (", depvar, " is NA) have missing predictors. ",
      "Affected dates: ", affected_dates, ". ",
      "Predictors with NAs at those dates: ",
      paste(affected_cols, collapse = ", "), ". ",
      "Handling rule: na_handling = \"", na_handling, "\"."
    )
    if (na_handling == "require_complete") stop(msg)
    warning(msg)
  }

  data <- switch(
    na_handling,
    "impute_linear" = {
      # Imputation will be performed by recipes::step_impute_linear inside the
      # tidymodels recipes (Route B in macroNowcast) and, for the ARIMAX route,
      # by impute_predictors_linear() applied to the xreg matrix below.
      data
    },
    "forward_fill" = {
      data %>% tidyr::fill(dplyr::all_of(predictor_vars), .direction = "down")
    },
    "drop_predictor" = {
      bad_cols <- predictor_vars[vapply(data[, predictor_vars, drop = FALSE],
                                        function(x) anyNA(x), logical(1))]
      if (length(bad_cols) > 0L) {
        message("Dropping predictor columns with any NAs: ",
                paste(bad_cols, collapse = ", "), ".")
        data <- data[, !(names(data) %in% bad_cols), drop = FALSE]
      }
      data
    },
    "drop_row" = {
      # Preserve historical behaviour: drop any row where a predictor is NA
      # (including any prediction rows that would otherwise be nowcasted).
      data %>%
        dplyr::filter(dplyr::if_all(-c(!!rlang::sym(depvar), date),
                                    ~ !is.na(.)))
    },
    "require_complete" = data  # already errored above if any NA
  )

  ### Compatibility of a stored tuning with this data (tuning = FALSE): same
  ### target, same predictor set and, when `models_list` is given, the same
  ### models; stops with a condition of class `imfnow_tuning_incompatible`
  ### on a hard failure and warns on the soft checks (see check_tuning()).
  if (!is.null(grid_results)) {
    spec_check <- if (.is_tuning_spec(grid_results)) grid_results else {
      tryCatch(suppressWarnings(extract_tuning(grid_results, metric_select = metric_select)),
               error = function(e) NULL)
    }
    if (is.null(spec_check)) {
      message("Tuning compatibility check skipped: no spec could be built from `grid_results`.")
    } else {
      .enforce_tuning_check(spec_check, data,
                            models_list = if (missing(models_list)) NULL else models_list,
                            target = depvar)
    }
  }

  ### Stationarity treatment of the target and the predictors (KPSS test by
  ### default; see `difference` for the override and the replay options).
  stationarity   <- .stationarity_pass(data, depvar, difference = difference)
  data           <- stationarity$data
  data_orig      <- stationarity$data_orig
  nonstat_depvar <- stationarity$nonstat_depvar
  differencing   <- stationarity$differencing
  indepvars      <- names(data)[!(names(data) %in% c(depvar,"date"))]

  if(sum(is.na(data[1,]))>0){
    data <- data[-1,]
  }

  ## Function to create lags of variables
  lag_roll_transformer <- function(data, col_vars, lags){
    lag_names <- as.vector(outer(1:lags, col_vars, function(l, v) paste0("l", l, v)))
    data %>%
      timetk::tk_augment_lags(.value = col_vars, .lags = 1:lags, .names = lag_names)
  }

  ## Create lags of the dependent variable
  if(lags_y > 0){

      data <- data %>%
              lag_roll_transformer(depvar,lags_y)

  }

  ## Create lags of the independent variables
  if(lags_x > 0){

    data <- data %>%
      lag_roll_transformer(indepvars,lags_x)

  }

  # Remove NAs in the lagged variables
  if(max(lags_y,lags_x)>0){
        data <- data[-c(1:max(lags_y,lags_x)),]
  }

  data_fit <- data %>% tidyr::drop_na()

  ## Rows with two or more missing predictors (a ragged edge wider than one
  ## series). recipes::step_impute_linear() regresses each predictor on all
  ## the others and returns NA when another one is missing in the same row,
  ## so the nowcast of such a row came back NA. These rows are filled here
  ## first, each gap from the predictors observed in that row, by
  ## impute_predictors_linear() fitted on the training rows (forward fill
  ## when no regression is possible, with a warning naming the cells). Rows
  ## with a single gap are left to the recipe's own imputation, unchanged.
  predictor_cols <- setdiff(names(data), c(depvar, "date"))
  if (na_handling == "impute_linear" && length(predictor_cols) > 0L) {
    n_missing <- rowSums(is.na(data[, predictor_cols, drop = FALSE]))
    multi_rows <- which(n_missing >= 2L)
    if (length(multi_rows) > 0L) {
      filled <- impute_predictors_linear(
        data[, c("date", predictor_cols), drop = FALSE], predictor_cols,
        training_rows = which(data$date %in% data_fit$date))
      data[multi_rows, predictor_cols] <- filled[multi_rows, predictor_cols]
      message("Filled ", sum(n_missing[multi_rows]), " predictor gap(s) in ", length(multi_rows),
              " row(s) with two or more missing predictors (",
              paste(format(data$date[multi_rows]), collapse = ", "),
              ") from the predictors observed in those rows.")
    }
  }

  ## This loop enters the tuning of the models, unless tuning is false
  if(is.null(grid_results)){

    # Seed the block-bootstrap draw so the CV plan (and everything downstream)
    # is reproducible for a given `seed`; previously it depended on the
    # session's RNG state at call time.
    set.seed(seed)
    cv_splits  <- IMFNow::cv_plan_custom(data_fit, reps = cv_param$reps, block_size = cv_param$block_size, depvar = depvar)

    ## Pre-processing recipes (see .nowcast_recipes() below) ---
    recipes_fit   <- .nowcast_recipes(formula, data_fit, na_handling)
    normal_recipe <- recipes_fit$normal
    ts_recipe     <- recipes_fit$ts

    ## Build full set with two recipes.  The filter/rename logic ensures:
    ##   - ML models use the normalized recipe (date = ID)
    ##   - AR and NNETAR use the ts recipe (date = predictor, xreg included)
    ts_model_names <- c("AR", "NNETAR")
    has_ts <- any(ts_model_names %in% names(models_list))

    full_wf_set <- workflowsets::workflow_set(
      preproc = if (has_ts) list(normalized = normal_recipe, ts = ts_recipe)
                else        list(normalized = normal_recipe),
      models  = models_list
    )

    if (has_ts) {
      # Keep: normalized_* for ML models, ts_* for time-series models only
      ts_ids <- paste0("ts_", ts_model_names[ts_model_names %in% names(models_list)])
      ml_ids <- setdiff(
        grep("^normalized_", full_wf_set$wflow_id, value = TRUE),
        paste0("normalized_", ts_model_names)
      )
      full_wf_set <- full_wf_set %>%
        dplyr::filter(wflow_id %in% c(ml_ids, ts_ids)) %>%
        dplyr::mutate(wflow_id = sub("^ts_", "normalized_", wflow_id))
    }

    # modify the search grid for the cubist model
    if(sum(grepl("Cubist",names(models_list)))>0){

      cubist_params <- models_list[[grep("Cubist",names(models_list))]] %>%
                          hardhat::extract_parameter_set_dials() %>%
                              update(neighbors = dials::neighbors(range=c(2,9)))

      full_wf_set <- full_wf_set %>%
                        workflowsets::option_add(param_info = cubist_params, id = "normalized_Cubist")

    }

    if(sum(grepl("KNN",names(models_list)))>0){

      knn_params <- models_list[[grep("KNN",names(models_list))]] %>%
                        hardhat::extract_parameter_set_dials() %>%
                        update(neighbors = dials::neighbors(range = c(2,9)))

      full_wf_set <- full_wf_set %>%
        workflowsets::option_add(param_info = knn_params, id = "normalized_KNN")

    }

    # Always add a small penalty to MLP to avoid overfitting
    if(sum(grepl("MLP",names(models_list)))>0){

      mlp_params <- models_list[[grep("MLP",names(models_list))]] %>%
                      hardhat::extract_parameter_set_dials() %>%
                          update(penalty = dials::penalty(range = c(-0.7,0)))

      full_wf_set <- full_wf_set %>%
                          workflowsets::option_add(param_info = mlp_params, id = "normalized_MLP")

    }

    # When lags_y > 0, lag columns are already explicit predictors.
    # Fix NNETAR's non_seasonal_ar = 0 to avoid duplicating the AR structure.
    if(sum(grepl("NNETAR",names(models_list)))>0 && lags_y > 0){

      nnetar_params <- models_list[[grep("NNETAR",names(models_list))]] %>%
                        hardhat::extract_parameter_set_dials() %>%
                        update(non_seasonal_ar = modeltime::non_seasonal_ar(range = c(0L, 0L)))

      full_wf_set <- full_wf_set %>%
                        workflowsets::option_add(param_info = nnetar_params, id = "normalized_NNETAR")

    }

    # Run resampling ---
    grid_ctrl <- tune::control_grid(save_pred = TRUE, save_workflow = TRUE,
                                    parallel_over = "everything")

    grid_results<-full_wf_set %>%
      workflowsets::workflow_map(
        "tune_grid",
        seed=seed,
        resamples=cv_splits,
        grid=grid_levels,
        control=grid_ctrl,
        metrics = yardstick::metric_set(yardstick::ccc, yardstick::rmse, yardstick::rsq, yardstick::mae, yardstick::huber_loss, yardstick::huber_loss_pseudo, macf),
        verbose = verbose
        ) #FALSE

  } else {

    # --- tuning = FALSE: re-evaluate pre-tuned models on new data via CV ------
    # For each model, extract its best hyperparameters from the previous tuning,
    # build a finalized workflow, and run CV on the current data with grid = 1.
    # This allows model *selection* to adapt to each dataset while skipping
    # the expensive hyperparameter grid search.

    # Seed the block-bootstrap draw so the CV plan (and everything downstream)
    # is reproducible for a given `seed`; previously it depended on the
    # session's RNG state at call time.
    set.seed(seed)
    cv_splits  <- IMFNow::cv_plan_custom(data_fit, reps = cv_param$reps, block_size = cv_param$block_size, depvar = depvar)

    from_spec <- .is_tuning_spec(grid_results)
    if (from_spec) {
      spec <- grid_results
      model_names <- names(spec$models)
      if (!identical(metric_select, spec$metric_select)) {
        message("Selecting configurations on `", metric_select, "` from the spec's metrics ",
                "tables (the spec was built with `", spec$metric_select, "`).")
      }
    } else {
      model_names <- grid_results$wflow_id
    }

    ## Pre-processing recipes (must be rebuilt on current data_fit; same
    ## construction as the tuning branch) ---
    recipes_fit   <- .nowcast_recipes(formula, data_fit, na_handling)
    normal_recipe <- recipes_fit$normal
    ts_recipe     <- recipes_fit$ts

    ts_model_names_refit <- c("normalized_AR", "normalized_NNETAR")

    # Build a workflow_set with finalized (fixed) hyperparameters
    finalized_wf_list <- list()
    for (m in model_names) {
      if (from_spec) {
        best_params <- if (identical(metric_select, spec$metric_select)) {
          spec$models[[m]]$best
        } else {
          .best_from_metrics(spec$models[[m]]$metrics, metric_select)
        }
      } else {
        best_params <- tryCatch({
          grid_results %>%
            workflowsets::extract_workflow_set_result(m) %>%
            tune::select_best(metric = metric_select)
        }, error = function(e) NULL)
      }

      if (is.null(best_params)) next

      wf <- tryCatch({
        if (from_spec) {
          spec$models[[m]]$workflow %>%
            tune::finalize_workflow(best_params)
        } else {
          grid_results %>%
            workflowsets::extract_workflow(m) %>%
            tune::finalize_workflow(best_params)
        }
      }, error = function(e) NULL)

      if (is.null(wf)) next

      # Update the recipe to use current data: ts_recipe for AR/NNETAR,
      # normal_recipe for all other models (consistent with tuning=TRUE path)
      if (m %in% ts_model_names_refit) {
        wf <- workflows::update_recipe(wf, ts_recipe)
      } else {
        wf <- workflows::update_recipe(wf, normal_recipe)
      }

      finalized_wf_list[[m]] <- wf
    }

    # Fit each finalized workflow via tune_grid with grid = 1 (no tuning, just CV)
    cv_results_list <- list()
    for (m in names(finalized_wf_list)) {
      wf <- finalized_wf_list[[m]]
      cv_res <- tryCatch(
        tune::fit_resamples(
          wf,
          resamples = cv_splits,
          metrics   = yardstick::metric_set(yardstick::ccc, yardstick::rmse, yardstick::rsq, yardstick::mae, yardstick::huber_loss, yardstick::huber_loss_pseudo, macf),
          control   = tune::control_resamples(save_pred = TRUE, save_workflow = TRUE)
        ),
        error = function(e) NULL
      )
      if (!is.null(cv_res)) cv_results_list[[m]] <- cv_res
    }

    if (length(cv_results_list) == 0) {
      stop("No model of `grid_results` could be re-evaluated on the data.")
    }

    # Rebuild a workflow_set for downstream compatibility: from the
    # resampling results when the tuning came as a spec, otherwise by
    # replacing results in a copy of grid_results
    if (from_spec) {
      grid_results <- do.call(workflowsets::as_workflow_set, cv_results_list)
    } else {
      grid_results <- grid_results %>%
        dplyr::filter(wflow_id %in% names(cv_results_list))
    }

    for (i in seq_len(nrow(grid_results))) {
      m <- grid_results$wflow_id[i]
      grid_results$result[[i]] <- cv_results_list[[m]]
      grid_results$info[[i]]$workflow[[1]] <- finalized_wf_list[[m]]
    }

  }

  # Results ---
  results<-grid_results %>%
    workflowsets::rank_results(select_best = T, rank_metric = metric_select) %>%
    dplyr::filter(.metric==metric_select) %>%
    dplyr::select(model,.config, mean, rank, wflow_id)

  ## PLOT RESULTS OF RACE APPROACH
  tab_all_ranked <- workflowsets::autoplot(
    grid_results,
    rank_metric = metric_select,
    metric = metric_select,
    select_best = TRUE
  )

  best_id <- results %>% dplyr::slice(1) %>% dplyr::pull(wflow_id) #identify best model type

  best_results<-grid_results %>%
    workflowsets::extract_workflow_set_result(best_id) %>% #use best model type
    tune::select_best(metric=metric_select) #select best tuning parameters for the best model

  # Fit the final best model using all the data ---
  set.seed(seed)
  final_fit<-
    grid_results %>%
    workflowsets::extract_workflow(best_id) %>% # use best model type
    tune::finalize_workflow(best_results) %>% #use best tuning parameters
    parsnip::fit(data_fit) #Fit the final best model to the full dataset)

  model_table_fit <- modeltime::modeltime_table(final_fit)

  if(best_id == "normalized_AR"){

    # Extract exogenous regressors for ARIMAX
    xreg_cols_ar <- setdiff(names(data_fit), c("date", depvar))
    xreg_fit_ar  <- if (length(xreg_cols_ar) > 0) as.matrix(data_fit[, xreg_cols_ar]) else NULL

    # Fit ARIMAX; fall back to univariate ARIMA if xreg causes issues
    refit_best_model <- tryCatch(
      forecast::auto.arima(data_fit[,depvar], xreg = xreg_fit_ar,
                           seasonal = FALSE, D = 0, ic = "bic"),
      error = function(e) {
        forecast::auto.arima(data_fit[,depvar], seasonal = FALSE, D = 0, ic = "bic")
      }
    )
    # Check if the fitted model actually used xreg
    has_xreg_ar <- !is.null(xreg_fit_ar) && !is.null(refit_best_model$xreg)
    if (!has_xreg_ar) xreg_fit_ar <- NULL

    best_order <- forecast::arimaorder(refit_best_model)

    arima_forecast_fun <- function(x, xreg_train, xreg_new, h, level) {
            # forecast::Arima() stores the regressor matrix in the fitted
            # object; with stats::arima(), forecast() re-evaluated the `xreg`
            # expression of the call in its own frame, failed, and the
            # tryCatch below silently fell back to a univariate ARIMA.
            xr_train <- if (has_xreg_ar) xreg_train else NULL
            xr_new   <- if (has_xreg_ar) xreg_new   else NULL
            fit <- forecast::Arima(x, order = best_order, xreg = xr_train, method = "CSS")
            forecast::forecast(fit, h = h, level = level, xreg = xr_new)
    }

    # Rolling forecasts with expanding window — use data_fit dates for alignment.
    # The ARIMAX route does not pass `data` through a tidymodels recipe, so any
    # NA in the trailing exogenous-regressor rows would propagate into the
    # auto.arima call. Under na_handling = "impute_linear" we therefore impute
    # the xreg matrix here using impute_predictors_linear(), fit on the
    # complete-case training rows (which are exactly the rows of data_fit).
    if (has_xreg_ar) {
      if (na_handling == "impute_linear" &&
          any(is.na(data[, xreg_cols_ar, drop = FALSE]))) {
        train_rows <- which(data$date %in% data_fit$date)
        data_xreg_imputed <- IMFNow::impute_predictors_linear(
          data           = data[, c("date", xreg_cols_ar), drop = FALSE],
          predictor_vars = xreg_cols_ar,
          training_rows  = train_rows
        )
        xreg_all_ar <- as.matrix(data_xreg_imputed[, xreg_cols_ar, drop = FALSE])
      } else {
        xreg_all_ar <- as.matrix(data[, xreg_cols_ar])
      }
    } else {
      xreg_all_ar <- NULL
    }
    roll_start <- 10
    roll_seq   <- seq(roll_start, nrow(data_fit), 1)

    rolling_forecast <- sapply(roll_seq, function(u){
        tryCatch({
          rows <- max(1,(u-24 + 1)):u
          eval_y <- data_fit[rows, depvar]
          eval_xreg <- if (has_xreg_ar) xreg_fit_ar[rows, , drop = FALSE] else NULL
          h_val <- ifelse(u != nrow(data_fit), 1, nrow(data) - nrow(data_fit))
          if (has_xreg_ar && h_val > 0) {
            fcast_rows <- (u + 1):min(u + h_val, nrow(data))
            xreg_new <- xreg_all_ar[fcast_rows, , drop = FALSE]
          } else {
            xreg_new <- NULL
          }
          arima_forecast_fun(x = eval_y, xreg_train = eval_xreg,
                             xreg_new = xreg_new, h = h_val, level = conf_level)
        }, error = function(e) {
          rows <- max(1,(u-24 + 1)):u
          h_val <- ifelse(u != nrow(data_fit), 1, nrow(data) - nrow(data_fit))
          fit <- forecast::Arima(data_fit[rows, depvar], order = best_order, method = "CSS")
          forecast::forecast(fit, h = h_val, level = conf_level)
        })},
        simplify = FALSE)

    # Build prediction dates from data_fit (in-sample) + data (out-of-sample)
    # Each rolling forecast for u < nrow(data_fit) predicts row u+1 of data_fit
    # The last forecast (u == nrow(data_fit)) predicts the OOS rows of data
    n_oos <- nrow(data) - nrow(data_fit)
    pred_dates <- c(data_fit$date[(roll_start + 1):nrow(data_fit)],
                    tail(data$date, n_oos))

    prediction_data <- data.frame(
      .index = pred_dates,
      do.call(rbind, lapply(rolling_forecast, function(x) cbind(x$mean, x$lower, x$upper)))
    )
    names(prediction_data) <- c(".index",".value",".conf_lo",".conf_hi")

    set.seed(seed)
    calibration_table_fit <- model_table_fit %>%
            modeltime::modeltime_calibrate(new_data = data, quiet = TRUE)

    final_fit_conf <- calibration_table_fit %>%
            modeltime::modeltime_forecast(new_data = data, actual_data = data_fit, conf_interval = conf_level,
                                    conf_method = "conformal_split")

    # Replace by date-matched join instead of positional assignment
    match_idx <- match(prediction_data$.index,
                       final_fit_conf$.index[final_fit_conf$.key == "prediction"])
    pred_rows <- which(final_fit_conf$.key == "prediction")[match_idx]
    pred_rows <- pred_rows[!is.na(pred_rows)]
    if (length(pred_rows) > 0) {
      matched_pred <- prediction_data[!is.na(match_idx), ]
      final_fit_conf[pred_rows, c(".value",".conf_lo",".conf_hi")] <- matched_pred[, c(".value",".conf_lo",".conf_hi")]
    }

  } else {

    if(lags_y > 0 & (nrow(data) - nrow(data_fit))>1){

        final_fit_conf <- IMFNow::recursive_nowcast(mdltime_table = model_table_fit, data_train = data_fit, data_test = data %>% dplyr::filter(is.na(!!rlang::sym(depvar))), depvar = depvar,
                                                    best_id, FORECAST_HORIZON = nrow(data) - nrow(data_fit), conf_level = conf_level, seed = seed)

    } else {

      set.seed(seed)
      calibration_table_fit <- model_table_fit %>%
           modeltime::modeltime_calibrate(new_data = data, quiet = TRUE)

      final_fit_conf <- calibration_table_fit %>%
        modeltime::modeltime_forecast(new_data =  data, actual_data = data_fit, conf_interval = conf_level,
                                      conf_method = "conformal_split")

    }
  }

  pred.nowcast <- final_fit_conf %>% dplyr::filter(.key == "prediction") %>%
                    dplyr::rename(date = .index, .pred =  .value ,  .pred_lower = .conf_lo, .pred_upper = .conf_hi) %>%
                      dplyr::select(c(date,.pred,.pred_lower,.pred_upper))

  if(nonstat_depvar == 1){

    data_orig_target <- data_orig[,c("date",depvar)]  %>%
                 dplyr::mutate(!!rlang::sym(paste0("l1",depvar)) := dplyr::lag(!!rlang::sym(depvar),order_by = date)) %>%
                 dplyr::select(-!!rlang::sym(depvar))

    pred.nowcast <- pred.nowcast %>% dplyr::inner_join(data_orig_target, by = "date")
    for(ll in 1:nrow(pred.nowcast)){
      if(is.na(pred.nowcast[ll, paste0("l1",depvar)]) && ll > 1){
        pred.nowcast[ll, paste0("l1",depvar)] <- pred.nowcast[ll - 1, paste0("l1",depvar)] + pred.nowcast$.pred[ll]
      }
    }

    pred.nowcast <- pred.nowcast %>%
                      dplyr::mutate(.pred = .pred + !!rlang::sym(paste0("l1",depvar))) %>%
                        dplyr::mutate(.pred_lower = .pred_lower + !!rlang::sym(paste0("l1",depvar))) %>%
                            dplyr::mutate(.pred_upper = .pred_upper + !!rlang::sym(paste0("l1",depvar))) %>%
                              dplyr::select(c(date,.pred,.pred_lower,.pred_upper))

  }

  # --- Replace best-model intervals with ensemble conformal-split intervals ---
  # Keep the best model's point prediction but use the ensemble conformal
  # half-width (Qu et al., 2025) to account for model selection uncertainty.
  # Preserve the original model-conditional intervals for comparison.
  pred.nowcast.unadj <- pred.nowcast
  all_models_nowcast <- NULL
  nowcast_oos <- NULL
  intervals_failed <- FALSE
  intervals_error  <- NULL
  if (isTRUE(compute_intervals)) {
    tryCatch({
      temp_fit <- list(
        metric            = metric_select,
        data_nowcast      = data,
        all_results       = grid_results,
        formula_nowcast   = formula,
        best_model_name   = best_id,
        final_fit         = final_fit,
        seed              = seed,
        lags_y            = lags_y,
        table_all_ranked  = tab_all_ranked,
        nonstat_depvar    = nonstat_depvar,
        data_nowcast_orig = data_orig
      )
      all_models_nowcast <- extract_all_results(temp_fit, conf_level = conf_level,
                                                conf_method = conf_method,
                                                individual_multiplicative = individual_multiplicative,
                                                top_k = top_k)
      nowcast_oos <- attr(all_models_nowcast, "oos_predictions")
      # Use the per-model CI from the best model at the user-specified conf_level
      best_row <- all_models_nowcast %>%
        dplyr::filter(.model_desc == best_id, .data$conf_level == .env$conf_level)
      if (nrow(best_row) > 0) {
        pred.nowcast$.pred_lower <- best_row$.pred_lower
        pred.nowcast$.pred_upper <- best_row$.pred_upper
      }
    }, error = function(e) {
      intervals_failed <<- TRUE
      intervals_error  <<- conditionMessage(e)
      warning("The interval step (extract_all_results) failed: ", conditionMessage(e),
              ". `nowcast` keeps the best model's conformal-split interval; ",
              "`nowcast_all_models` and `nowcast_oos` are NULL and `intervals_failed` is TRUE. ",
              "A future.globals.maxSize error means the export to the parallel workers is ",
              "too large: raise options(future.globals.maxSize = ) or run with plan(sequential).",
              call. = FALSE)
    })
  }

  # Univariate benchmarks (naive, MA(4), AR(1)) from the target's own history:
  # for every date of the out-of-sample record, on its scale, and for the
  # nowcast dates in levels (see univariate_benchmarks()).
  benchmarks <- tryCatch(
    .nowcast_benchmarks(data_orig, depvar, nowcast_oos,
                        nowcast_dates = data$date[is.na(data[[depvar]])],
                        nonstat_depvar = nonstat_depvar),
    error = function(e) {
      warning("Univariate benchmarks could not be computed: ", conditionMessage(e), call. = FALSE)
      NULL
    })

  shap <- NULL
  if (isTRUE(compute_shap)) {
    shap_B <- as.integer(shap_B)
    if (is.na(shap_B) || shap_B < 1) stop("`shap_B` must be a positive integer.")

    expl <- DALEXtra::explain_tidymodels(
      final_fit,
      data = data_fit %>% dplyr::select(-!!rlang::sym(depvar)),
      y = data_fit[,depvar])

    # Sampling Shapley estimator (Strumbelj-Kononenko), not the default
    # order-dependent break_down decomposition. The sampler draws shap_B
    # Monte-Carlo permutations, so seed it with the run seed for
    # bit-reproducibility, then convert to the break_down layout expected
    # by downstream consumers.
    set.seed(seed)
    shap <- DALEX::predict_parts(explainer = expl,
                                 new_observation = data %>% dplyr::select(-!!rlang::sym(depvar)) %>% utils::tail(1),
                                 type = "shap", B = shap_B)
    shap <- .shap_as_breakdown(shap)

    if(nonstat_depvar == 1){
      nowcast_chosen_model <- pred.nowcast %>%
                                  dplyr::select(date,.pred)

      sel_date <- pred.nowcast$date[nrow(pred.nowcast)]

      temp_contribution <- shap$contribution
      cum_contribution  <- sum(temp_contribution[1:(length(temp_contribution)-1)])
      shap$contribution[length(shap$contribution)] <- nowcast_chosen_model$.pred[nowcast_chosen_model$date == sel_date];
      shap$cumulative[length(shap$cumulative)] <- nowcast_chosen_model$.pred[nowcast_chosen_model$date == sel_date];
      temp_contribution[length(temp_contribution)+1] <- nowcast_chosen_model$.pred[nowcast_chosen_model$date == sel_date];
      temp_contribution <-temp_contribution[length(temp_contribution)] -  temp_contribution[length(temp_contribution)-1];
      shap <- dplyr::add_row(shap, variable = paste("Lagged GDP = ",round(temp_contribution,3)), contribution = temp_contribution,variable_name = "Lagged GDP",
                            variable_value = as.character(temp_contribution), cumulative = cum_contribution + temp_contribution, sign = "1", position = 0, label = "workflow", .before = nrow(shap))
    }
  }

  # Compact tuning object for later refreshes: the spec the refresh used, or
  # one built from the tuning results (this run's, or the full workflow set
  # supplied as `grid_results`).
  tuning_spec <- tryCatch({
    if (.is_tuning_spec(tuning_input)) {
      tuning_input
    } else {
      .build_tuning_spec(
        ws = if (is.null(tuning_input)) grid_results else tuning_input,
        metric_select = metric_select, top_k = top_k,
        target = depvar, predictors = indepvars, formula = formula,
        lags_y = as.integer(lags_y), lags_x = as.integer(lags_x),
        cv_param = cv_param, seed = seed,
        grid_levels = if (is.null(tuning_input)) as.integer(grid_levels) else NULL,
        na_handling = na_handling, differencing = differencing,
        sample = c(list(start = min(data_fit$date), end = max(data_fit$date), n = nrow(data_fit)),
                   input_window),
        best_model = best_id)
    }
  }, error = function(e) {
    warning("The tuning spec could not be built: ", conditionMessage(e))
    NULL
  })

  out = list(
    nowcast = pred.nowcast,
    nowcast_unadj = pred.nowcast.unadj,
    nowcast_all_models = all_models_nowcast,
    nowcast_oos = nowcast_oos,
    benchmarks = benchmarks,
    intervals_failed = intervals_failed,
    intervals_error = intervals_error,
    table_all_ranked = tab_all_ranked,
    best_model_name =  best_id,
    best_model_tuning_params = best_results,
    final_fit = final_fit,
    shap = shap,
    all_results = grid_results,
    formula_nowcast = formula,
    data_nowcast = data,
    conf_level = conf_level,
    data_nowcast_orig = data_orig,
    metric = metric_select,
    cv_param = cv_param,
    lags_y  = lags_y,
    lags_x  = lags_x,
    nonstat_depvar = nonstat_depvar,
    na_handling = na_handling,
    na_summary = na_summary,
    differencing = differencing,
    seed = seed,
    tuning_spec = tuning_spec
  )

  return(out)

}

#' Pre-processing recipes of macroNowcast() (internal)
#'
#' Standard recipe for the ML models: `date` is an ID (not a predictor),
#' features are near-zero-variance filtered and normalised; time-series recipe
#' for AR/NNETAR: `date` stays a predictor (required by the modeltime engines)
#' and the exogenous regressors enter as xreg. Under
#' `na_handling = "impute_linear"` (the default) a `step_impute_linear` comes
#' first so that trailing predictor NAs are filled at `bake()` time by a
#' linear model fitted on the training rows; under every other mode the data
#' were cleaned upstream and no step is needed.
#'
#' Built in this helper rather than inline so that the selector quosures of
#' the steps capture this small frame and not the `macroNowcast()` frame
#' (resamples, data, tuning results): a workflow carrying such a recipe would
#' otherwise serialise gigabytes.
#' @keywords internal
#' @noRd
.nowcast_recipes <- function(formula, data_fit, na_handling) {
  normal_recipe <-
    recipes::recipe(formula = formula, data = data_fit) %>%
    recipes::update_role(date, new_role = "ID")
  if (na_handling == "impute_linear") {
    normal_recipe <- normal_recipe %>%
      recipes::step_impute_linear(recipes::all_predictors())
  }
  normal_recipe <- normal_recipe %>%
    recipes::step_nzv(recipes::all_predictors()) %>%
    recipes::step_normalize(recipes::all_predictors(), -recipes::all_nominal())

  ts_recipe <- recipes::recipe(formula = formula, data = data_fit)
  if (na_handling == "impute_linear") {
    ts_recipe <- ts_recipe %>%
      recipes::step_impute_linear(recipes::all_predictors(), -date)
  }
  list(normal = normal_recipe, ts = ts_recipe)
}
