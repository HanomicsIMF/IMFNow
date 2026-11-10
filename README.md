# IMFNow

This is the R package `IMFNow` written by Hany Abdel-Latif, Samuele Centorrino, and Max Sebastian Dovi,
and maintained by Hany Abdel-Latif (habdel-latif@imf.org), which aims at reproducing and benchmarking the nowcasting practices at the International Monetary Fund.

## Installation

```r
install.packages("devtools")
devtools::install_github("HanomicsIMF/IMFNow", dependencies = TRUE)
```

The one dependency that is not on CRAN, `rangerts` (the time-series random
forest engine), is declared in the package's `Remotes` field and installed by
the call above. If your installer does not honour `Remotes`, install it first:

```r
devtools::install_github("hyanworkspace/rangerts", dependencies = TRUE)
```

Or install from a source tarball of a release:

```r
install.packages("IMFNow_0.0.7.1.tar.gz", repos = NULL, dependencies = TRUE)
```

If you wish to build the vignettes, add the option `build_vignettes = TRUE` to
the `devtools::install_github()` call, although this may substantially increase
the installation time.

## Quick Start

```r
library(IMFNow)

# Load the bundled example dataset: quarterly panels for Uganda and Brazil
# built from public sources only (see ?data_example)
data("data_example", package = "IMFNow")
uga_data <- data_example[["UGA"]]

# Run the main nowcasting function
# The last row's dependent variable (gdp) should be NA — this is the period to nowcast.
nowcast_fit <- IMFNow::macroNowcast(
  formula       = gdp ~ .,
  data          = uga_data,
  models_list   = .default_models,
  metric_select = "rmse",
  conf_level    = 0.95,
  grid_levels   = 25,
  seed          = 1234,
  verbose       = FALSE
)

# Generate diagnostics and plots
nowcast_diagnostics <- IMFNow::outputNowcast(
  nowcast_fit  = nowcast_fit,
  country_iso3 = "UGA",
  start_date   = as.Date("2018-01-01")
)

# Key outputs:
nowcast_fit$nowcast               # predicted values + confidence intervals
nowcast_fit$best_model_name       # name of the best-performing model
nowcast_diagnostics$prediction_plot   # ggplot of nowcast vs actual
nowcast_diagnostics$loss_plot         # model comparison
nowcast_diagnostics$shapley_plot      # variable contributions
```

### Expected Inputs

| Argument | Description |
|---|---|
| `formula` | An R formula, e.g. `gdp ~ .` where the LHS is the target and `.` means all other columns |
| `data`    | A data frame with a `Date` column. The last row's target should be `NA` (the period to nowcast) |
| `models_list` | A named list of `parsnip` model specs. The default `.default_models` is loaded with the package |

### Expected Outputs

`macroNowcast()` returns a list with:

- `nowcast` — data frame of predictions (`.pred`, `.pred_lower`, `.pred_upper`)
- `best_model_name` — string identifying the winning model
- `table_all_ranked` — ggplot + data for all model rankings
- `final_fit` — the fitted workflow of the best model
- `shap` — SHAP values for variable importance
- `all_results` — full `workflow_set` results (for re-use with `tuning = FALSE`)
- `nowcast_all_models` — predictions and intervals of every model and the Ensemble at 80/90/95/99%
- `nowcast_oos` — out-of-sample predictions of every model at each conformal calibration date (the MCS loss inputs)
- `differencing` — which series were first-differenced, and why

`outputNowcast()` returns a list with:

- `nowcast_results` — data frame of actual vs predicted
- `prediction_plot`, `loss_plot`, `shapley_plot` — ggplot2 objects
- `all_models_nowcast` — predictions from all models
- `MCS_results`, `MCS_survivors` — Model Confidence Set on out-of-sample squared errors (`MCS_loss_basis` says which losses were used)

## Vignettes

Three vignettes come with the package:

```r
vignette("getting-started", package = "IMFNow")
vignette("models-and-setup", package = "IMFNow")
vignette("interpreting-results", package = "IMFNow")
```

If you wish to extract the R code used to produce the vignette

```r
library("knitr")
vigSrc <- list.files(pattern = "Rmd$",
                    system.file("doc", package = "IMFNow"),
                    full.names = TRUE)
purl(vigSrc)
```

or directly copy/paste the .R file from GitHub to your local machine.

## Questions and bug reports

Please send questions and bug reports to Hany Abdel-Latif (habdel-latif@imf.org).

## Acknowledgments

We thank Michele Fornino and Andrew Tiffin for sharing early code that helped shape the development of this package.
