# IMFNow 0.0.9.9

The first public release since 0.0.7.1. It adds a new headline nowcast,
safeguards for the Ensemble, explanations of the top-ranked models, and a
series of robustness fixes. Several defaults change, and with them the
numbers of a run: read "Changes to defaults" first. Each change lists the
argument that restores the earlier behaviour where there is one.

## Changes to defaults

* The headline nowcast of `outputNowcast()` is the AR-anchored Ensemble
  (`headline = "anchored_ensemble"`), with the Ensemble and then the
  selected model as fallbacks. `headline = "best"` restores the selected
  model as the headline. The prediction chart, `nowcast_results` and
  `nowcast_best_model.csv` remain the selected model's.
* The Ensemble's guards are on (`guard_k = 3`, `cv_guard_k = 3` in
  `macroNowcast()` and `extract_all_results()`); see "Ensemble" below.
  `guard_k = NULL, cv_guard_k = NULL` turns them off.
* The Ensemble at a date is formed from the models that predicted there,
  when at least half of the suite and at least two models did
  (`ensemble_min_share = 0.5`). Before, a date existed in the Ensemble only
  when every model predicted. `ensemble_min_share = NULL` restores that rule.
* The ARIMAX (`AR`) is no longer in `.default_models`, which has eight
  members; it is in `.extended_models`.
  `macroNowcast(models_list = c(.default_models, .extended_models["AR"]))`
  runs the earlier suite.
* BART's terminal-node prior coefficient (dbarts `base`) is tuned over
  [0.5, 0.95] instead of (0, 1]: values near zero make every tree a single
  node and BART a constant predictor.
* Under `na_handling = "impute_linear"` only the nowcast rows are filled,
  each value kept within the predictor's range over the fitted sample. A
  historical row with a missing predictor stays out of the fitted sample
  and is no longer filled, so that imputed rows never train or calibrate
  the models.
* The loss chart shows each model's cross-validated loss as a ratio to the
  selected model's, on a log axis, so that one poor model no longer
  flattens the differences between the others. `loss_scale = "metric"`
  restores the earlier chart.
* The Shapley chart draws the `shap_top_k` largest contributions (default
  10) and sums the rest into one "Other" bar.

## New features

### Headline, benchmarks and intervals

* AR-anchored nowcast: the Ensemble and the selected model each combined
  with the AR(1) benchmark of the target, with the weight chosen on the
  out-of-sample record before each date, and a conformal band
  (`anchored_nowcast()`, `anchor_weight()`; `$anchored` in the result of
  `macroNowcast()`; `nowcast_anchored.csv`).
* `outputNowcast()` returns the headline as `headline` (series, value,
  band, AR weight), prints it, and exports it as `nowcast_headline.csv`. A
  second chart, `headline_plot`, shows the out-of-sample record of the
  anchored Ensemble and of the selected model against the outturns, so
  that the two are compared on equal terms.
* `univariate_benchmarks()` forecasts each date at its horizon from the last
  observed value (an iterated AR(1)), with a new `horizon` column.
* `calib_exclude` (a range of dates, for example the pandemic quarters) and
  `calib_start` remove the errors of those dates from the pool every
  conformal band is calibrated on.

### Ensemble

* `ensemble = "median"` forms the Ensemble as the median of the members'
  predictions instead of the weighted mean.
* Per-date plausibility guard (`guard_k`): a prediction further than
  `guard_k` target ranges from the median of that date's predictions
  leaves the Ensemble at that date. Reported in the attribute `"guarded"`.
* Cross-validation guard (`cv_guard_k`): a model whose cross-validated loss
  exceeds `cv_guard_k` times the median of the suite leaves the Ensemble
  for the whole run, keeping its own rows. Reported in
  `$diagnostics$cv_guard`, and exported as `ensemble_cv_guard.csv` when a
  model was dropped. The selected model is never dropped.
* The weights of the Ensemble are documented in `?extract_all_results`,
  section "Combiner and plausibility guard".

### Explanations and diagnostics

* `shap_models` (default 3): the nowcasts of the top three models by
  cross-validated rank are decomposed into the predictors' contributions
  (`shap_top`), because the selected model is often one of several that the
  cross-validation cannot separate. `outputNowcast()` tabulates them
  (`norm_shapley_top`, `shapley_top_models.csv`) and charts them side by
  side (`shapley_top_plot`).
* `$diagnostics$near_ties` lists the models within one standard error of
  the selected model, and a message names them.
* `nowcast_sensitivity()`: how much the best-model nowcast moves when each
  predictor in turn is missing, under linear imputation and under forward
  fill, without refitting.
* `$diagnostics` collects what went wrong in a run: `dropped_models`,
  `failed_fits`, `empty_records`, and `refit_check`, which flags a model
  whose in-sample error is far above its cross-validated error or whose
  fitted values are constant. The threshold is the `refit_check_k`
  argument of `extract_all_results()` (default 3); `macroNowcast()` uses
  the default.
* The tuning spec records the versions of the model engines, and
  `check_tuning()` names any that differ at a refresh on another machine.

### Workflow and charts

* A refresh (`tuning = FALSE`) may use a subset of the tuned models.
* `lags_y > 0` works with several nowcast rows.
* `outputNowcast()` accepts any label in `country_iso3` (a region, a
  sector), and `country_name` sets the name used in titles and file names.
* Charts: `labels` gives display names for the predictors, `plot_size` sizes
  the saved figures (300 dpi), and `base_size` sets the type size (also in
  `theme_IMF()`). The prediction chart draws the band as a ribbon and marks
  the nowcast dates.

## Bug fixes

* The univariate benchmarks (naive, MA(4), AR(1)) were empty when the
  target was kept in levels.
* DFM: with `dfms` versions that store no state space, the nowcast was a
  factor forecast rather than the Kalman-smoother nowcast; the state space
  is now rebuilt. `predict_dfm()` matches the in-sample rows of `new_data`
  row by row, so a row outside the fitted sample no longer turns the
  prediction into a constant.
* A model whose tuning fails in every resample is dropped with a warning
  instead of stopping the run, and failed refits of the calibration windows
  are caught and reported.
* The ARIMAX refits use only the regressors that vary over the training
  rows, and its univariate fallback works.
* The random forest's block bootstrap is capped at one less than the
  training rows of each fit: a longer block gave no predictions in the
  early calibration windows.
* When the data exported to parallel workers exceeds a finite
  `future.globals.maxSize`, the calibration windows run sequentially with a
  warning instead of failing.
* Saved results are much smaller: the stored charts and the model formula
  no longer carry the fitting environment, so a `saveRDS()` of a fit or of
  the output of `outputNowcast()` is no longer many times its size in
  memory.
* `extract_all_results()` attaches the full-sample fits to its table only
  when asked (`keep_fits = TRUE`).

## Dependencies

* `future (>= 1.40.0)` is required.

# IMFNow 0.0.7.1

First public release. The package provides the tuning, selection, fitting,
calibration and explanation routines of the IMF nowcasting workflow
(`macroNowcast()`, `outputNowcast()`, `extract_all_results()`), the stored
tuning object and its compatibility check (`extract_tuning()`,
`save_tuning()`, `load_tuning()`, `check_tuning()`), the univariate
benchmarks, and the bundled example data.

* `data_example`: Uganda (Uganda Bureau of Statistics GDP, Bank of Uganda
  disseminated indicators including its REER, the World Uncertainty Index
  and three satellite aggregates) and Brazil (every predictor from FRED), a
  frozen snapshot of publicly available sources; sources, transformations
  and retrieval date in `?data_example`.
* `Remotes: hyanworkspace/rangerts` in DESCRIPTION, so that a plain
  `install_github()` resolves the one dependency that is not on CRAN.
