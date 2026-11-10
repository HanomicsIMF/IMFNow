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
