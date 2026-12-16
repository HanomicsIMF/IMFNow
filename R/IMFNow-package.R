#' @keywords internal
"_PACKAGE"

## Package-level imports -------------------------------------------------------
## These ensure that all functions from key dependencies are available
## in the package namespace, preventing "could not find function" errors
## on machines where packages are not attached via Depends alone.
##
## Packages with no conflicting exports use @import (full namespace import).
## Packages with conflicting exports use @importFrom (selective import).

## --- Full imports (no conflicts) ---
#' @import dplyr
#' @import tidyr
#' @import tidyverse
#' @import tidymodels
#' @import finetune
#' @import workflows
#' @import workflowsets
#' @import timetk
#' @import hardhat
#' @import parsnip
#' @import baguette
#' @import plsmod
#' @import modeltime
#' @import rangerts
#' @import MCS
#' @import countrycode
#' @import DALEXtra
#' @rawNamespace import(xgboost, except = slice)
#' @import kknn
#' @import probably
#' @import glmnet
#' @import usemodels
#' @import recipes
#' @import ggplot2
#' @import dfms
#' @import tune
#' @import yardstick
#' @importFrom dbarts dbarts bart2
#' @importFrom kernlab ksvm

## --- Selective imports (packages with conflicting exports) ---
#' @importFrom dials neighbors penalty new_quant_param
#' @importFrom rules cubist_fit committees max_rules
#' @importFrom magrittr %>%
#' @importFrom rlang sym enquo expr call2 caller_env !! :=
#' @importFrom DALEX predict_parts
#' @importFrom forecast auto.arima arimaorder forecast
#' @importFrom stats as.formula predict update acf complete.cases frequency
#'   na.omit quantile reorder sd setNames
#' @importFrom utils tail head data packageVersion write.csv read.csv
#'   getFromNamespace
#' @importFrom purrr map_chr map_dfr
#' @importFrom tibble tibble as_tibble_col
NULL

## Declare non-standard-evaluation symbols to silence R CMD check's
## "no visible binding for global variable" notes. These are column
## names referenced inside dplyr/tidyr/ggplot2 pipelines and tidymodels
## result objects; they are not actual global variables.
utils::globalVariables(c(".pred_oos",
  # the aesthetics of the charts of 0.0.9.2 and 0.0.9.6 (headline, loss)
  "label", "vjust", "x", "xmin", "xmax", "value_label", "hjust",
  ## tidymodels / tune / workflowsets result columns
  ".conf_hi", ".conf_lo", ".config", ".env", ".estimator", ".index",
  ".key", ".metric", ".model_desc", ".pred", ".pred_lower",
  ".pred_upper", ".value",
  "wflow_id", "std_err", "model",
  ## outputNowcast() plot data (ggplot2 aesthetics)
  "series", "best",
  ## Data columns used in NSE pipelines
  "Date", "actual", "code", "conf_level", "contribution", "descriptor",
  "flagged", "gdp", "intercept", "lower", "na_share", "nowcast",
  "short_name", "upper", "value", "variable", "variable_name"
))
