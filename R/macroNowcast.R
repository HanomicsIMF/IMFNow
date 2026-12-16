#' Macro Nowcasting Function
#'
#' This function performs macroeconomic nowcasting using specified models on training data. It creates a workflow for tuning various models
#' based on a formula and evaluates their performance using a specified metric. The function also provides predictions along with
#' model selection based on the best performance.
#'
#' @param formula A formula specifying the model structure (e.g., `gdp ~ .`).
#' @param data A data frame containing the data. In the last row of the data the dependent variable should be missing for nowcast evaluation.
#'   The models are fitted on the complete rows; see the section on sample
#'   size for how many quarters the workflow needs.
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
#'   `models_list` when one is passed; a subset of the tuned models is
#'   accepted and only those are refreshed): a different target, predictor set or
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
#' @param shap_models Integer. The number of top-ranked models whose nowcast
#'   is decomposed (default \code{3L}; \code{1L} decomposes the selected
#'   model only, the behaviour before 0.0.9.9). The selected model's
#'   decomposition is \code{shap}; the decompositions of the top
#'   \code{shap_models} models by cross-validated rank, the selected
#'   model's first, are \code{shap_top}, one per model in the same layout.
#'   Each further model costs one full-sample fit (reused from the interval
#'   step when it ran) and \code{shap_B} permutations; a model whose
#'   decomposition fails is left out of \code{shap_top} with a warning and
#'   a row in \code{diagnostics$shap_models}. See the section "Shapley
#'   decompositions".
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
#'       (publication-lag ragged edges). A nowcast row with two or more
#'       missing predictors, which the recipe step cannot impute (it
#'       regresses each predictor on all the others), is filled before the
#'       recipes by \code{\link{impute_predictors_linear}}: each gap from the
#'       predictors observed in that row, kept within the predictor's range
#'       over the fitted sample, forward fill as the fallback (warning); a
#'       warning when more than half of a nowcast row's predictors are
#'       missing. A historical row (observed target) with a missing
#'       predictor is never filled: it is left out of the fitted sample and
#'       of the out-of-sample record, and a message names such rows. (Before
#'       0.0.9.9 historical rows could be filled as well,
#'       and the filled rows entered the per-model fits and the record of
#'       \code{\link{extract_all_results}}; see \code{NEWS}.)}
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
#' @param calib_exclude,calib_start The calibration pool of the conformal
#'   intervals, passed to [extract_all_results()] (see its section
#'   "Calibration pool"): \code{calib_exclude}, a range \code{c(first, last)}
#'   of dates whose out-of-sample errors are dropped from the pool every band
#'   is calibrated on (for example \code{c("2020-01-01", "2021-12-31")}, the
#'   pandemic quarters); \code{calib_start}, a date before which they are
#'   dropped. The two combine; \code{NULL} (the default for both) keeps every
#'   date. The restriction applies to the per-model bands, the Ensemble's and
#'   the AR-anchored nowcast's; it changes no point prediction, no
#'   out-of-sample record and not the weights of the anchored nowcast.
#' @param ensemble The combiner of the Ensemble, passed to
#'   [extract_all_results()] (see its section "Combiner and plausibility
#'   guard"): \code{"inverse_loss"} (default), the mean of the models'
#'   predictions weighted by the inverse of their cross-validated loss, or
#'   \code{"median"}, their median, everywhere the Ensemble is formed (the
#'   prediction table, the out-of-sample record, the conformity scores, and
#'   through the record the AR-anchored nowcast).
#' @param guard_k The per-date plausibility guard, passed to
#'   [extract_all_results()]: a positive number (default 3) or
#'   \code{NULL} for no guard. At each date a model's prediction further than
#'   \code{guard_k} times the target's range over the training window from
#'   the median of the models' predictions is set aside: \code{NA} in the
#'   out-of-sample record, out of the Ensemble and of every score pool. The
#'   predictions set aside are listed in \code{$guard$removed}.
#' @param cv_guard_k The cross-validation guard, passed to
#'   [extract_all_results()]: a positive number (default 3) or \code{NULL} for
#'   no guard. A model whose cross-validated loss exceeds \code{cv_guard_k}
#'   times the median of the suite leaves the Ensemble for the run (its own
#'   rows, record and band are kept); the table of the ratios is
#'   \code{$diagnostics$cv_guard}, the dropped models are named in a message.
#' @param ensemble_min_share The floor on the Ensemble's membership, passed to
#'   [extract_all_results()]: the Ensemble exists at a date when at least
#'   this share of the suite, and at least two models, predicted there, and
#'   is their combination (default 0.5; \code{NULL} requires every member,
#'   the rule before 0.0.9.9). The dates where a member was missing are
#'   listed in \code{$diagnostics$ensemble_members}.
#' @return A list containing:
#' - `nowcast`: Predictions from the final fitted model, with its interval, over
#'   the fitted sample and the nowcast rows (a historical row left out of the
#'   fitted sample for a missing predictor has no row here, nor in the
#'   per-model table).
#' - `table_all_ranked`: A table of all ranked models based on the selected metric.
#' - `best_model_name`: The name of the best performing model.
#' - `best_model_tuning_params`: The tuning parameters of the best model.
#' - `final_fit`: The final fitted model using all data.
#' - `shap`: SHAP values for the final model.
#' - `shap_top`: A named list of the Shapley decompositions of the top
#'   `shap_models` models by cross-validated rank (the selected model's,
#'   identical to `shap`, first), each in the layout of `shap`; `NULL` with
#'   `compute_shap = FALSE`. See the section "Shapley decompositions".
#' - `nowcast_all_models`: Per-model and Ensemble predictions with intervals at
#'   every confidence level (see [extract_all_results()]); `NULL` when
#'   `compute_intervals = FALSE` or the interval step failed.
#' - `nowcast_oos`: Out-of-sample predictions of every model and the Ensemble
#'   at each conformal calibration date (columns `date`, `.model_desc`,
#'   `.pred_oos`, `actual`, `window_n`, and `n_members`, the Ensemble's
#'   members at the date on its rows), produced by refitting each model on
#'   data strictly before the date. This is the loss input that
#'   [outputNowcast()] uses for the Model Confidence Set. `NULL` when
#'   intervals were not computed. In first differences when the target was
#'   differenced; `.pred_level` and `actual_level` give the same record in
#'   levels of the target (the difference plus the observed level at the
#'   previous date), equal to `.pred_oos` and `actual` when it was not. A
#'   message says when the models' records start on different dates.
#' - `benchmarks`: Univariate benchmarks of the target (see
#'   [univariate_benchmarks()]): `oos`, the naive, MA(4) and AR(1) one-step
#'   forecasts at every date of `nowcast_oos`, in its layout and on its scale
#'   (`NULL` when intervals were not computed), and `nowcast`, their level
#'   forecasts for the nowcast dates (`date`, `.model_desc`, `.pred`,
#'   `window_n`).
#' - `anchored`: The AR-anchored nowcasts (see [anchored_nowcast()]): the
#'   Ensemble (`.model_desc` `"Anchored_Ensemble"`) and the best model
#'   (`"Anchored_Best"`; its name in `best_model`) each combined with the
#'   AR(1) benchmark, with the weight on the AR(1) chosen leave-future-out
#'   on the out-of-sample record. `oos` is the anchored series over that
#'   record, in the layout and on the scale of `nowcast_oos` plus `w_ar` (the
#'   weight at each date) and `n_prior` (the prior errors it was chosen on;
#'   `NA` values until eight exist). `nowcast` holds the anchored nowcasts in
#'   levels for the nowcast dates at every confidence level of
#'   `nowcast_all_models`: `date`, `.model_desc`, `.pred`, `.pred_lower`,
#'   `.pred_upper`, `conf_level`, `w_ar` (the weight chosen on the whole
#'   record) and `n_scores` (the absolute combination errors the band is
#'   calibrated on, by the additive conformal rule of the other intervals).
#'   `NULL` when intervals were not computed. Nothing is refitted.
#' - `calibration_pool`: The calibration pool applied to the bands:
#'   `exclude` and `start` (the arguments as dates, `NULL` when not given)
#'   and `dates`, a data frame with every calibration date and whether it is
#'   `in_pool` (`NULL` when intervals were not computed).
#' - `ensemble`: The combiner of the Ensemble (`"inverse_loss"` or `"median"`).
#' - `ensemble_min_share`: The floor on its membership (`NULL` when every
#'   member is required).
#' - `guard`: The guards: `k` (the per-date plausibility guard's constant,
#'   `NULL` when off), `removed`, the predictions its rule reached (`date`,
#'   `.model_desc`, `.pred` and `center` in the fitted units, `threshold`,
#'   `stage` `"calibration"` or `"table"`, and `set_aside`, `FALSE` for the
#'   rows the majority rule left alone; see [extract_all_results()]; zero
#'   rows when none, `NULL` when intervals were not computed), and `cv_k`
#'   (the cross-validation guard's constant, `NULL` when off).
#' - `intervals_failed`: `TRUE` when the interval step failed (its error
#'   message in `intervals_error`); the failure is also raised as a warning
#'   and [outputNowcast()] reports it. `FALSE` otherwise, also when
#'   `compute_intervals = FALSE`.
#' - `diagnostics`: What went wrong on the way, each item also raised once
#'   as a warning: `dropped_models`, the models that left the suite before
#'   selection (`model`, `stage` `"tuning"` when the tuning failed in every
#'   resample or `"refresh"` when a `tuning = FALSE` re-evaluation failed,
#'   and the error `message`); `failed_fits`, the refits that failed in the
#'   calibration windows (`date`, `.model_desc`, `stage`, `message`; those
#'   windows are `NA` in `nowcast_oos` and enter no interval); and
#'   `empty_records`, the models whose out-of-sample record is entirely
#'   `NA`; and `refit_check`, one row per model comparing the in-sample
#'   error of the fitted model over the fitted sample with its
#'   cross-validated error (`.model_desc`, `metric`, `cv`, `insample`,
#'   `ratio`, `sd_fitted`, `constant`, `k`, `flagged`; see the section
#'   "Refit consistency check" of [extract_all_results()]); and `cv_guard`,
#'   one row per model of the cross-validation guard (`wflow_id`, `mean`,
#'   `ratio` to the suite's median, `dropped`; `NULL` when intervals were
#'   not computed); and `ensemble_members`, the dates of the out-of-sample
#'   record where the Ensemble lacked a member of the suite (`date`,
#'   `n_members`, `missing`); and `near_ties`, one row per model of the
#'   suite in the order of the metric (`wflow_id`, `mean`, `std_err`, `gap`
#'   to the selected model's mean, `gap_se` in units of the selected
#'   model's standard error, `tied` when at most one standard error away,
#'   `rank`): the selection is a near-tie when a second row is `tied`, and
#'   a message says so at the fit (see the section "Selection and
#'   near-ties"); and `shap_models`, one row per model whose nowcast was
#'   decomposed (`wflow_id`, `rank`, `decomposed`, `message`; see the
#'   section "Shapley decompositions"). All empty, or unflagged, when nothing failed. Before
#'   0.0.9.9 these failures were silent, and a model whose tuning failed
#'   stopped the call.
#' - `all_results`: Results of the grid tuning process.
#' - `formula_nowcast`: The formula used to fit the regression model.
#' - `data_nowcast`: The data used to fit the regression model (every row,
#'   the nowcast rows filled where `na_handling` fills them).
#' - `data_fit`: The fitted sample: the complete rows of `data_nowcast`, the
#'   rows every model is fitted on and the calibration windows are taken
#'   from, in [extract_all_results()] as well.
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
#' The fitted sample is the complete rows of the data after differencing and
#' lags. A predictor observed later than the target shortens it from the
#' start; a message names the first fitted date and the predictors missing
#' before it. The random forest's block bootstrap is capped at the training
#' rows of each refit (see [fit_rangerts_ts()]), so its out-of-sample record
#' starts with the others'.
#'
#' With `lags_y > 0` the lagged target is a predictor, and on the second and
#' later nowcast rows (several consecutive quarters without the target) it
#' points to a quarter that has no value yet. Each model fills those cells
#' with its own prediction of the earlier nowcast row, row by row, and then
#' forecasts the nowcast rows together, with the same conformal interval as
#' for a single row; the interval step of [extract_all_results()] does the
#' same model by model. The out-of-sample record is not affected, since its
#' windows end on observed quarters.
#'
#' @section Sample size:
#' The models are fitted on the complete rows of `data` after differencing
#' and lags, so one predictor that starts late or stops early shortens the
#' sample of every model (the message at the start of the call names it).
#' The mechanics set a low floor: the block bootstrap of
#' [cv_plan_custom()] holds out four quarters per resample with a block of
#' at most a quarter of the sample, the out-of-sample record starts after
#' `max(10, number of models + 2)` fitted quarters (the eleventh with the
#' eight default models), and a model needs five calibration dates for an
#' interval. In practice the rule of thumb is about forty complete
#' quarters: below that the cross-validation ranks the models on few,
#' heavily overlapping blocks and calibrates the intervals on few dates,
#' and the selection between models rests on differences within their
#' standard errors. The paper's examples and the panel runs use forty to
#' eighty quarters.
#'
#' @section Selection and near-ties:
#' The selected model is the one with the best mean cross-validated
#' `metric_select` over the resamples (`best_model_name`, rank 1 of
#' `table_all_ranked`). Its margin is usually small: the second-ranked model
#' is often within one standard error of the first, and the selected model
#' is often not the out-of-sample best of its suite. Selection rules that
#' use the out-of-sample record to break the ties were evaluated
#' leave-future-out and none did better than the plain rank, while the
#' Ensemble and the anchored Ensemble did. The remedy
#' for the selection risk is therefore the headline of [outputNowcast()],
#' the anchored Ensemble, which does not depend on the selection (since
#' 0.0.9.9), not another selection rule. The selection itself is unchanged;
#' since 0.0.9.9 the fit reports the near-ties: `$diagnostics$near_ties`
#' lists every model of the suite in the order of the metric with its gap
#' to the selected model in units of the selected model's standard error and
#' `tied` for a gap of at most one, and a message at the fit names the tied
#' models when there are any. Read the selected model's nowcast and its SHAP
#' decomposition as those of one of the tied models when the message
#' appears.
#'
#' @section Shapley decompositions:
#' The nowcast of the selected model is decomposed into the predictors'
#' contributions by the sampling Shapley estimator of Strumbelj and
#' Kononenko (\code{DALEX::predict_parts(type = "shap")}, \code{shap_B}
#' permutations, seeded with \code{seed}): \code{shap}, in the break-down
#' layout (\code{variable_name}, \code{contribution}, the intercept and the
#' prediction as rows; a \code{"Lagged GDP"} row for a differenced target,
#' last quarter's level added back by the back-transformation, with the
#' prediction row then in levels). Since 0.0.9.9 the same
#' decomposition is made for the top \code{shap_models} models by
#' cross-validated rank (default 3; the selected model first), in
#' \code{shap_top}, because the selection is often a near-tie (see
#' "Selection and near-ties") and the question "which
#' predictors carry the nowcast" then has as many answers as there are
#' near-tied models; \code{outputNowcast()} tabulates and charts them side
#' by side. The other models are the table's full-sample fits (the same
#' fits, under the same seed, as \code{nowcast_all_models}; refitted as the
#' table would when the interval step did not run); their level nowcast for
#' the \code{"Lagged GDP"} row is the table's. A model whose decomposition
#' fails (an engine the explainer cannot call) is left out with a warning
#' and a row in \code{diagnostics$shap_models}; the selected model's
#' decomposition does not depend on the others. \code{shap_values()}
#' decomposes any model of the suite at any date.
#'
#' @section Sparsity of the Elastic Net and PLS:
#' Both default models can set predictors aside, and the cross-validation
#' selects such configurations when no predictor carries signal in the
#' resamples; the fitted path is then flat (the training mean, or a step on
#' a dummy) and the Shapley table shows zeros. This is the selection
#' saying that the sample mean is the best available nowcast, not a
#' failure. The ranges, as set by \pkg{parsnip} and \pkg{dials} and
#' confirmed on the vendored versions: the Elastic Net (`glmnet`) is tuned
#' over `penalty` from 1e-10 to 1 on a log scale, with the predictors
#' normalized and the target as supplied, and `mixture` from 0.05 (nearly
#' ridge) to 1 (lasso); near 1, the number of predictors the path keeps
#' falls with the penalty relative to the predictors' covariances with the
#' target, and the top of the range keeps one or none on a target of
#' ordinary scale. The PLS (`mixOmics`, sparse PLS through \pkg{plsmod})
#' is tuned over `num_comp` from 1 to 4 components, whatever the number of
#' predictors, and `predictor_prop` in (0, 1], the share of predictors each
#' component keeps: `ceiling(predictor_prop * p)` of the `p` predictors,
#' never fewer than one, so a PLS nowcast always rests on at least one
#' predictor. Neither grid is changed by the package.
#'
#' @section Parallel tuning and memory:
#' The package sets no parallel plan; the tuning runs on the plan the user
#' sets with [future::plan()] (sequential by default). The tuning is
#' `tune::tune_grid()` with `parallel_over = "everything"` and the
#' predictions and workflows saved (`save_pred`, `save_workflow`), so each
#' worker holds the data, the workflow set and the results of every resample
#' and configuration it evaluates: with `grid_levels = 100` and `reps = 99`
#' that is of the order of a gigabyte per worker on a panel of fifty
#' quarters, and several times more with many predictors. Size the number of
#' workers to the memory of the machine rather than to its cores, or reduce
#' `grid_levels` and `cv_param$reps`. A `future.globals.maxSize` error means
#' the export to the workers is too large; raise
#' `options(future.globals.maxSize = )` or run sequentially. `future`
#' 1.40.0 or later is required: from that version a worker that dies
#' (killed for memory, typically) is relaunched instead of ending the call.
#' The tuning spec of a fit ([tuning_spec]) keeps a `tuning = FALSE` refresh
#' light, but not the tuning run itself.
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
                         shap_models = 3L,
                         difference = "auto",
                         na_handling = c("impute_linear", "drop_row",
                                         "forward_fill", "drop_predictor",
                                         "require_complete"),
                         calib_exclude = NULL,
                         calib_start = NULL,
                         ensemble = c("inverse_loss", "median"),
                         guard_k = 3,
                         cv_guard_k = 3,
                         ensemble_min_share = 0.5){

  conf_method <- match.arg(conf_method)
  na_handling <- match.arg(na_handling)
  calib_pool  <- .calib_pool_spec(calib_exclude, calib_start)   # validated before any fitting
  ensemble    <- match.arg(ensemble)
  guard_k     <- .guard_k_spec(guard_k)
  cv_guard_k  <- .guard_k_spec(cv_guard_k, "cv_guard_k")
  ensemble_min_share <- .ensemble_min_share_spec(ensemble_min_share)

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
  data_levels    <- data   # the target in levels, for the univariate benchmarks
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

  # The rows the predictors cost at the start: said once, with the names of
  # the predictors observed later than the target (see .sample_start_note()).
  sample_start_note <- .sample_start_note(data, data_fit, depvar)
  if (!is.null(sample_start_note)) message(sample_start_note)

  ## Rows with two or more missing predictors (a ragged edge wider than one
  ## series). recipes::step_impute_linear() regresses each predictor on all
  ## the others and returns NA when another one is missing in the same row,
  ## so the nowcast of such a row came back NA. These rows are filled here
  ## first, each gap from the predictors observed in that row, by
  ## impute_predictors_linear() fitted on the training rows (forward fill
  ## when no regression is possible, with a warning naming the cells). Rows
  ## with a single gap are left to the recipe's own imputation, unchanged.
  ## The target's own lag columns are left out: on the nowcast rows they are
  ## filled from the target's history and the model's predictions of the
  ## earlier nowcast rows (see .fill_target_lags()), not imputed.
  ## Only the nowcast rows (target NA) are filled. A historical row with a
  ## gap stays as it is: it is outside `data_fit`, so it trains no model and
  ## enters no calibration window, which `extract_all_results()` honours by
  ## taking `data_fit` from the fit (0.0.8.4). Until 0.0.8.3 the historical
  ## rows with two or more gaps were filled too, and the filled rows, complete
  ## from then on, were training rows of every per-model fit and refit and
  ## calibration dates of the record; at pandemic extremes the regression
  ## fill extrapolated by orders of magnitude.
  predictor_cols <- setdiff(names(data), c(depvar, "date", .target_lag_cols(depvar, lags_y)))
  if (na_handling == "impute_linear" && length(predictor_cols) > 0L) {
    n_missing <- rowSums(is.na(data[, predictor_cols, drop = FALSE]))
    multi_rows <- which(n_missing >= 2L & is.na(data[[depvar]]))
    if (length(multi_rows) > 0L) {
      filled <- impute_predictors_linear(
        data[, c("date", predictor_cols), drop = FALSE], predictor_cols,
        training_rows = which(data$date %in% data_fit$date), bounds = TRUE)
      data[multi_rows, predictor_cols] <- filled[multi_rows, predictor_cols]
      message("Filled ", sum(n_missing[multi_rows]), " predictor gap(s) in ", length(multi_rows),
              " nowcast row(s) with two or more missing predictors (",
              paste(format(data$date[multi_rows]), collapse = ", "),
              ") from the predictors observed in those rows, within the range of each ",
              "predictor over the fitted sample.")
      bounded <- attr(filled, "imputation_bounded")
      if (is.data.frame(bounded) && nrow(bounded) > 0L) {
        message("  ", nrow(bounded), " of them regressed outside that range and set to its nearer end: ",
                paste(unique(bounded$column), collapse = ", "), ".")
      }
      mostly <- multi_rows[n_missing[multi_rows] > length(predictor_cols) / 2]
      if (length(mostly) > 0L) {
        warning("More than half of the predictors are missing in the nowcast row(s) ",
                paste(format(data$date[mostly]), collapse = ", "),
                " (", paste(n_missing[mostly], length(predictor_cols), sep = " of ", collapse = ", "),
                "); their nowcast rests on filled values and should be read as such.", call. = FALSE)
      }
    }
  }
  sample_gap_note <- .sample_gap_note(data, data_fit, depvar)
  if (!is.null(sample_gap_note)) message(sample_gap_note)

  ## Models that leave the suite before selection (a tuning that failed in
  ## every resample, a refresh fit that errored): one row each, reported in
  ## one warning and in `$diagnostics$dropped_models`.
  dropped_models <- NULL
  note_dropped <- function(model, stage, message) {
    dropped_models <<- rbind(dropped_models,
                             data.frame(model = model, stage = stage, message = message,
                                        stringsAsFactors = FALSE))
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

    # BART: dials lets the terminal-node prior coefficient (dbarts `base`, the
    # probability that a node at depth 0 splits) range over (0, 1]. Values
    # near 0 make every tree a single node and BART a constant predictor, a
    # configuration the cross-validation readily selects on noisy targets
    # (0.0.7.1 and earlier: see NEWS), and 1 is rejected by dbarts. The search
    # is confined to [0.5, 0.95], dbarts' own default being 0.95.
    if(sum(grepl("BART",names(models_list)))>0){

      bart_params <- models_list[[grep("BART",names(models_list))]] %>%
                        hardhat::extract_parameter_set_dials() %>%
                        update(prior_terminal_node_coef = dials::prior_terminal_node_coef(range = c(0.5, 0.95)))

      full_wf_set <- full_wf_set %>%
                        workflowsets::option_add(param_info = bart_params, id = "normalized_BART")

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

    # A model whose tuning failed in every resample has a try-error or an
    # empty list as its result; rank_results() would stop on it with
    # "There were k workflows that had no results" (or, when it is the first
    # model, "\"rmse\" was not in the metric set"). Drop it, say so, and go
    # on with the others.
    # A model whose every fit failed inside the resamples has a tuning result
    # with notes and no metric; collect_metrics() stops on it ("All models
    # failed"), so it is detected here and dropped the same way.
    failed <- vapply(grid_results$result, .tuning_result_failed, logical(1))
    if (any(failed)) {
      for (i in which(failed)) {
        note_dropped(grid_results$wflow_id[i], "tuning", .result_error_message(grid_results$result[[i]]))
      }
      if (all(failed)) {
        stop("Tuning failed for every model: ",
             paste0(dropped_models$model, " (", dropped_models$message, ")", collapse = "; "),
             call. = FALSE)
      }
      warning("Tuning failed for ", sum(failed), " model(s), dropped from the suite: ",
              paste0(grid_results$wflow_id[failed], " (",
                     vapply(grid_results$result[failed], .result_error_message, character(1)), ")",
                     collapse = "; "),
              ". Run with verbose = TRUE for the tuning log; see $diagnostics$dropped_models.",
              call. = FALSE)
      grid_results <- grid_results %>% dplyr::filter(!(wflow_id %in% dropped_models$model))
    }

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
      if (!missing(models_list)) {
        # a subset of the tuned models can be refreshed; the compatibility
        # check above has already refused a model without a tuned configuration
        asked <- names(models_list)
        asked <- ifelse(grepl("^normalized_", asked), asked, paste0("normalized_", asked))
        if (!setequal(model_names, asked)) {
          message("Refreshing ", length(intersect(model_names, asked)), " of the ", length(model_names),
                  " tuned models (", paste(sub("^normalized_", "", setdiff(model_names, asked)), collapse = ", "), " not requested).")
          model_names <- model_names[model_names %in% asked]
        }
      }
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

      if (is.null(best_params)) {
        note_dropped(m, "refresh", "no best configuration could be selected from the tuning results")
        next
      }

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

      if (is.null(wf)) {
        note_dropped(m, "refresh", "the tuned workflow could not be finalised on the data")
        next
      }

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
        error = function(e) e
      )
      if (inherits(cv_res, "error")) {
        note_dropped(m, "refresh", conditionMessage(cv_res))
      } else {
        cv_results_list[[m]] <- cv_res
      }
    }

    if (length(cv_results_list) == 0) {
      stop("No model of `grid_results` could be re-evaluated on the data: ",
           paste0(dropped_models$model, " (", dropped_models$message, ")", collapse = "; "),
           call. = FALSE)
    }
    if (!is.null(dropped_models)) {
      warning(nrow(dropped_models), " model(s) dropped from the refresh: ",
              paste0(dropped_models$model, " (", dropped_models$message, ")", collapse = "; "),
              ". See $diagnostics$dropped_models.", call. = FALSE)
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
  tab_all_ranked <- .ranking_plot(grid_results, metric_select)   # drawn from its data alone (0.0.9.9)

  best_id <- results %>% dplyr::slice(1) %>% dplyr::pull(wflow_id) #identify best model type

  # The cross-validation near-ties of the selection (0.0.9.4): the models within one standard error of the selected model's mean
  # cross-validated loss, reported in $diagnostics$near_ties and in a
  # message; the selection itself is unchanged (see R/near_ties.R).
  near_ties <- .near_ties(tab_all_ranked$data, metric_select)
  near_ties_note <- .near_ties_note(near_ties, metric_select)
  if (!is.null(near_ties_note)) message(near_ties_note)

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

  # With lags_y > 0 and several nowcast rows, the lag cells of the later
  # nowcast rows point to rows the model has yet to predict: fill them with
  # the best model's own predictions, row by row (see .fill_target_lags()),
  # so that the forecast below runs on complete rows whatever the number of
  # nowcast rows. One nowcast row, or lags_y = 0: `data` unchanged.
  data_best <- .fill_target_lags_model(final_fit, data, depvar, lags_y)
  # The table is predicted over the fitted sample and the nowcast rows only
  # (see .table_rows()): a historical row left out of the sample for a gap
  # is predicted by no model.
  data_best <- .table_rows(data_best, data_fit, depvar)

  if(best_id == "normalized_AR"){

    # Rolling ARIMAX forecasts of the best model over the fitted sample and
    # the nowcast rows (see .ar_rolling_table()). The ARIMAX route does not
    # pass `data` through a tidymodels recipe, so any NA in the trailing
    # regressor rows would reach the forecast: under na_handling =
    # "impute_linear" the regressor matrix is imputed here with
    # impute_predictors_linear() fitted on the complete-case training rows
    # (the rows of data_fit).
    xreg_cols_ar <- setdiff(names(data_fit), c("date", depvar))
    xreg_all_ar  <- NULL
    if (length(xreg_cols_ar) > 0) {
      if (na_handling == "impute_linear" &&
          any(is.na(data_best[, xreg_cols_ar, drop = FALSE]))) {
        train_rows <- which(data_best$date %in% data_fit$date)
        data_xreg_imputed <- IMFNow::impute_predictors_linear(
          data           = data_best[, c("date", xreg_cols_ar), drop = FALSE],
          predictor_vars = xreg_cols_ar,
          training_rows  = train_rows,
          bounds         = TRUE
        )
        xreg_all_ar <- as.matrix(data_xreg_imputed[, xreg_cols_ar, drop = FALSE])
      } else {
        xreg_all_ar <- as.matrix(data_best[, xreg_cols_ar, drop = FALSE])
      }
    }
    prediction_data <- .ar_rolling_table(data_best, data_fit, depvar,
                                         xreg_all = xreg_all_ar, conf_level = conf_level)

    set.seed(seed)
    calibration_table_fit <- model_table_fit %>%
            modeltime::modeltime_calibrate(new_data = data_best, quiet = TRUE)

    final_fit_conf <- calibration_table_fit %>%
            modeltime::modeltime_forecast(new_data = data_best, actual_data = data_fit, conf_interval = conf_level,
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

    set.seed(seed)
    calibration_table_fit <- model_table_fit %>%
         modeltime::modeltime_calibrate(new_data = data_best, quiet = TRUE)

    final_fit_conf <- calibration_table_fit %>%
      modeltime::modeltime_forecast(new_data = data_best, actual_data = data_fit, conf_interval = conf_level,
                                    conf_method = "conformal_split")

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
        data_fit          = data_fit,
        all_results       = grid_results,
        formula_nowcast   = .detach_formula(formula),
        best_model_name   = best_id,
        final_fit         = final_fit,
        seed              = seed,
        lags_y            = lags_y,
        table_all_ranked  = tab_all_ranked,
        nonstat_depvar    = nonstat_depvar,
        data_nowcast_orig = data_orig
      )
      all_models_nowcast <- extract_all_results(temp_fit, conf_level = conf_level,
                                                keep_fits = TRUE,   # for the Shapley decompositions, stripped below
                                                conf_method = conf_method,
                                                individual_multiplicative = individual_multiplicative,
                                                top_k = top_k,
                                                calib_exclude = calib_pool$exclude,
                                                calib_start = calib_pool$start,
                                                ensemble = ensemble,
                                                guard_k = guard_k,
                                                cv_guard_k = cv_guard_k,
                                                ensemble_min_share = ensemble_min_share)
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

  # A note when the models' records start on different dates (see
  # .record_start_note()). The record's level columns are added below, once
  # the benchmark and anchored tables exist, so that the three share a layout.
  if (is.data.frame(nowcast_oos) && nrow(nowcast_oos) > 0) {
    record_start_note <- .record_start_note(nowcast_oos)
    if (!is.null(record_start_note)) message(record_start_note)
  }

  # Diagnostics: the models dropped before selection, the refits that failed
  # in the calibration windows, and the models whose out-of-sample record is
  # empty (every window failed). One warning each; the details stay in
  # `$diagnostics`.
  failed_fits <- attr(all_models_nowcast, "failed_fits")
  if (is.null(failed_fits)) {
    failed_fits <- data.frame(date = as.Date(character(0)), .model_desc = character(0),
                              stage = character(0), message = character(0), stringsAsFactors = FALSE)
  }
  empty_records <- character(0)
  if (is.data.frame(nowcast_oos) && nrow(nowcast_oos) > 0) {
    rec <- nowcast_oos[nowcast_oos$.model_desc != "Ensemble", ]
    all_na <- tapply(is.na(rec$.pred_oos), rec$.model_desc, all)
    empty_records <- names(all_na)[all_na]
    missing_models <- setdiff(grid_results$wflow_id, unique(rec$.model_desc))
    empty_records <- sort(unique(c(empty_records, missing_models)))
  }
  if (nrow(failed_fits) > 0) {
    per_model <- split(failed_fits, failed_fits$.model_desc)
    warning("Refits failed in the calibration windows for ",
            paste0(names(per_model), " (", vapply(per_model, nrow, integer(1)), "; first: '",
                   vapply(per_model, function(d) d$message[1], character(1)), "')", collapse = "; "),
            ". Those windows are NA in `nowcast_oos` and enter no interval; see $diagnostics$failed_fits.",
            call. = FALSE)
  }
  if (length(empty_records) > 0) {
    warning("The out-of-sample record is empty for ", paste(empty_records, collapse = ", "),
            ": every calibration window failed, so the model has no interval and the Ensemble ",
            "has no record (it needs every model). See $diagnostics$failed_fits.", call. = FALSE)
  }
  refit_check <- attr(all_models_nowcast, "refit_check")
  if (is.null(refit_check)) refit_check <- .empty_refit_check()
  if (any(refit_check$flagged)) {
    bad <- refit_check[refit_check$flagged, , drop = FALSE]
    warning("The fit of ", paste0(bad$.model_desc, " (in-sample ", bad$metric, " ",
                                  formatC(bad$insample, digits = 3, format = "g"),
                                  " against ", formatC(bad$cv, digits = 3, format = "g"),
                                  " cross-validated", ifelse(bad$constant, ", constant fitted values", ""), ")",
                                  collapse = "; "),
            " is not the model the tuning validated: its in-sample error exceeds ",
            refit_check$k[1], " times its cross-validated error, or its fitted values are constant. ",
            "Its nowcast and its Ensemble membership should be read with that in mind; see $diagnostics$refit_check.",
            call. = FALSE)
  }
  diagnostics <- list(
    dropped_models = if (is.null(dropped_models)) {
      data.frame(model = character(0), stage = character(0), message = character(0), stringsAsFactors = FALSE)
    } else dropped_models,
    failed_fits = failed_fits,
    empty_records = empty_records,
    refit_check = refit_check,
    cv_guard = attr(all_models_nowcast, "cv_guard"),
    ensemble_members = attr(all_models_nowcast, "ensemble_members"),
    near_ties = near_ties
  )

  # Univariate benchmarks (naive, MA(4), AR(1)) from the target's own history:
  # for every date of the out-of-sample record, on its scale, and for the
  # nowcast dates in levels (see univariate_benchmarks()). The history is the
  # target as supplied, whether or not it was differenced afterwards
  # (`data_orig` is NULL when it was not).
  benchmarks <- tryCatch(
    .nowcast_benchmarks(data_levels, depvar, nowcast_oos,
                        nowcast_dates = data$date[is.na(data[[depvar]])],
                        nonstat_depvar = nonstat_depvar),
    error = function(e) {
      warning("Univariate benchmarks could not be computed: ", conditionMessage(e), call. = FALSE)
      NULL
    })

  # AR-anchored nowcasts (see anchored_nowcast()): the Ensemble and the best
  # model each combined with the AR(1) benchmark, the weight chosen
  # leave-future-out on the out-of-sample record, with a conformal band from
  # the combination errors. Nothing is refitted; NULL without a record.
  anchored <- tryCatch(
    .nowcast_anchored(nowcast_oos,
                      bench_oos = if (is.list(benchmarks)) benchmarks$oos else NULL,
                      all_models_nowcast = all_models_nowcast,
                      bench_nowcast = if (is.list(benchmarks)) benchmarks$nowcast else NULL,
                      best_id = best_id,
                      nowcast_dates = data$date[is.na(data[[depvar]])],
                      pool = attr(all_models_nowcast, "calibration_pool")),
    error = function(e) {
      warning("The AR-anchored nowcast could not be computed: ", conditionMessage(e), call. = FALSE)
      NULL
    })

  # The record on the scale of the target's levels (`.pred_level`,
  # `actual_level`; see .record_levels()): the difference plus the observed
  # level at the previous date when the target was differenced, the record
  # itself otherwise. The benchmark and anchored tables, on the record's
  # scale, take the same columns.
  if (is.data.frame(nowcast_oos) && nrow(nowcast_oos) > 0) {
    nowcast_oos <- .record_levels(nowcast_oos, data_levels, depvar, nonstat_depvar)
    if (is.list(benchmarks) && is.data.frame(benchmarks$oos)) {
      benchmarks$oos <- .record_levels(benchmarks$oos, data_levels, depvar, nonstat_depvar)
    }
    if (is.list(anchored) && is.data.frame(anchored$oos)) {
      anchored$oos <- .record_levels(anchored$oos, data_levels, depvar, nonstat_depvar)
    }
  }

  # The Shapley decompositions (sampling estimator of Strumbelj and
  # Kononenko, see .shap_decompose()): the selected model's as since
  # 0.0.6, in `shap`; the top-ranked models' (0.0.9.7) in
  # `shap_top`, the selected model's first. The other models reuse the
  # full-sample fits of the table when the interval step made them, else
  # are refitted as the table would; their level nowcast for the "Lagged
  # GDP" row of a differenced target is the table's. Each of them fails on
  # its own, recorded in $diagnostics$shap_models.
  shap <- NULL
  shap_top <- NULL
  shap_record <- .empty_shap_record()
  if (isTRUE(compute_shap)) {
    shap_B <- as.integer(shap_B)
    if (is.na(shap_B) || shap_B < 1) stop("`shap_B` must be a positive integer.")
    shap_models <- .shap_models_spec(shap_models)
    new_row  <- data_best %>% utils::tail(1)
    sel_date <- pred.nowcast$date[nrow(pred.nowcast)]

    shap <- .shap_decompose(final_fit, data_fit, new_row, depvar, seed, shap_B)
    if (nonstat_depvar == 1) {
      shap <- .shap_lagged_row(shap, pred.nowcast$.pred[pred.nowcast$date == sel_date][1])
    }

    ids   <- .shap_top_ids(tab_all_ranked$data, best_id, shap_models)
    ranks <- stats::setNames(tab_all_ranked$data$rank, as.character(tab_all_ranked$data$wflow_id))
    fits  <- attr(all_models_nowcast, "model_fits")
    if (!is.list(fits)) fits <- list()
    level_preds <- NULL
    if (is.data.frame(all_models_nowcast) && all(c("date", ".model_desc", ".pred", "conf_level") %in% names(all_models_nowcast))) {
      lp <- all_models_nowcast[all_models_nowcast$date == sel_date & all_models_nowcast$conf_level == conf_level, , drop = FALSE]
      level_preds <- stats::setNames(lp$.pred, as.character(lp$.model_desc))
    }
    # without the table and with one nowcast row, the level is the previous
    # quarter's observed level plus the model's differenced prediction
    lag_level <- NA_real_
    if (nonstat_depvar == 1 && is.null(level_preds) && sum(is.na(data[[depvar]])) == 1L) {
      idx <- match(sel_date, data_levels$date)
      if (!is.na(idx) && idx > 1L) lag_level <- data_levels[[depvar]][idx - 1L]
    }
    shap_top <- .shap_top_models(ids, shap, grid_results, metric_select, data_fit, new_row, depvar,
                                 seed, shap_B, fits = fits, nonstat_depvar = nonstat_depvar,
                                 level_preds = level_preds, ranks = ranks, lag_level = lag_level)
    shap_record <- attr(shap_top, "record")
    attr(shap_top, "record") <- NULL
    rm(fits)   # the full-sample fits were for the decompositions only
    if (any(!shap_record$decomposed)) {
      bad <- shap_record[!shap_record$decomposed, , drop = FALSE]
      warning("The Shapley decomposition failed for ", paste0(bad$wflow_id, " ('", bad$message, "')", collapse = ", "),
              "; `shap_top` has the others. See $diagnostics$shap_models.", call. = FALSE)
    }
  }
  diagnostics$shap_models <- shap_record
  # The table's full-sample fits were for the decompositions above only.
  if (!is.null(all_models_nowcast)) attr(all_models_nowcast, "model_fits") <- NULL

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
    anchored = anchored,
    calibration_pool = list(exclude = calib_pool$exclude, start = calib_pool$start,
                            dates = attr(all_models_nowcast, "calibration_pool")),
    ensemble = ensemble,
    ensemble_min_share = ensemble_min_share,
    guard = list(k = guard_k, removed = attr(all_models_nowcast, "guarded"), cv_k = cv_guard_k),
    intervals_failed = intervals_failed,
    intervals_error = intervals_error,
    diagnostics = diagnostics,
    table_all_ranked = tab_all_ranked,
    best_model_name =  best_id,
    best_model_tuning_params = best_results,
    final_fit = final_fit,
    shap = shap,
    shap_top = shap_top,
    all_results = grid_results,
    formula_nowcast = .detach_formula(formula),
    data_nowcast = data,
    data_fit = data_fit,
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
  # A formula carries its environment and the recipe keeps the formula: a
  # formula written in a session would drag that session (its data, earlier
  # fits) into every saved workflow. `.` resolves against `data_fit`, so the
  # environment can be a fresh one.
  environment(formula) <- new.env(parent = globalenv())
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
