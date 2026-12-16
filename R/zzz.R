# .onLoad <- function(libname, pkgname)
# {
#   library.dynam("IMFNow", pkgname, libname)
# }

IMFNowStartupMessage <- function()
{
  msg <- c(paste0(
    "'IMFNow' version ", packageVersion("IMFNow")),
    "\n Type 'citation(\"IMFNow\")' for citing this R package in publications.")
  return(msg)
}

.onAttach <- function(lib, pkg)
{
  msg <- IMFNowStartupMessage()
  if(!interactive())
    msg[1] <- paste("Package 'IMFNow' version", packageVersion("IMFNow"))
  packageStartupMessage(msg)
  invisible()
}

## Pre-declare package-level model specifications so `<<-` in .onLoad
## can find and update the existing namespace bindings (rather than
## falling through to the global environment). Exporting is safe:
## loadNamespace() runs .onLoad before processing exports, so the
## exported bindings carry the populated lists, not NULL.

#' Default Model Suite for macroNowcast
#'
#' A named list of eight `parsnip` model specifications used as the default
#' `models_list` in [macroNowcast()]: Elastic Net (`Elast`), Partial Least
#' Squares (`PLS`), a time-series random forest with block bootstrap (`RF`),
#' XGBoost (`XGboost`), Bayesian Additive Regression Trees (`BART`), Cubist
#' rule-based regression (`Cubist`), Neural Network Autoregression (`NNETAR`),
#' and a Dynamic Factor Model (`DFM`). The ARIMAX (`AR`), a ninth member in
#' 0.0.7.1, is in [.extended_models] since 0.0.9.9: it was rarely
#' competitive out of sample, and its refits on the pandemic windows could
#' produce predictions of hundreds to thousands of points; the univariate
#' reference is the AR(1) benchmark and the
#' AR-anchored nowcast, which stay. `macroNowcast(models_list =
#' c(.default_models, .extended_models["AR"]))` adds it back.
#' The list is built when the package is loaded. It is an ordinary R list:
#' subset it (e.g. `.default_models[c("Elast", "RF")]`), extend it with your
#' own `parsnip` specifications, or replace it entirely.
#'
#' @format A named list of `parsnip` model specifications.
#' @seealso [macroNowcast()], [.extended_models]
#' @export
.default_models  <- NULL

#' Extended Model Suite for macroNowcast
#'
#' A named list of sixteen `parsnip` model specifications: all models in
#' [.default_models] plus the ARIMAX (`AR`, an `auto_arima` on the target
#' with every predictor as an external regressor; in the default suite of
#' 0.0.7.1), three SVM variants (`SVM_lin`, `SVM_poly`, `SVM_rbf`),
#' k-nearest neighbors (`KNN`), a decision tree (`Decision_Tree`), bagged
#' trees (`Bagged_Trees`), and a multilayer perceptron (`MLP`). Use via
#' `macroNowcast(models_list = .extended_models)`, or pick members by name
#' (`.extended_models["AR"]`).
#' The list is built when the package is loaded.
#'
#' @format A named list of `parsnip` model specifications.
#' @seealso [macroNowcast()], [.default_models]
#' @export
.extended_models <- NULL

.onLoad <- function(lib, pkg)
{

  # Register the custom tidymodels engines.
  make_rand_forest_ts()
  make_dfm_reg()

  # Model specifications ----
  # Define set of machine learning models.
  # Selection rationale: each model offers a distinct inductive bias suited
  # to short time-series regression (n ~ 50). Models considered and left out:
  # SVM (lin/poly/rbf) — redundant with Elastic Net or dominated by tree
  #   ensembles; expensive to tune with 3–4 hyperparameters.
  # KNN — no temporal structure; curse of dimensionality at small n.
  # Decision Tree — high variance; strictly dominated by RF/XGBoost.
  # Bagged Trees — dominated by RF (bagging + feature subsampling > bagging).
  # MLP (nnet) — replaced by NNETAR which adds autoregressive structure.
  .default_models <<- list(

    # 1. Regularization methods ------------------------------------------------
    Elast = linear_reg(penalty = tune(),       # λ  (range chosen at tune‑time)
                       mixture = tune()) %>%   # α  (0 = ridge, 1 = lasso)
      set_mode("regression") %>%
      set_engine("glmnet"),

    # 2. Dimension‑reduction regressions ---------------------------------------
    PLS = parsnip::pls(num_comp = tune(),
              predictor_prop = tune()) %>%
                set_engine("mixOmics") %>%
                set_mode("regression"),

    # 3. Tree‑based ensembles --------------------------------------------------
    RF = rand_forest_ts(
      mtry = tune(),      # #predictors per split
      trees = 1000,       # fixed for speed
      block_size = tune()
    ) %>%
      set_mode("regression") %>%
      set_engine("rangerts"),

    XGboost = boost_tree(
      trees          = 1000,
      tree_depth     = tune(),
      mtry           = tune(),
      learn_rate     = 0.05,
      loss_reduction = 1,
      sample_size    = 0.5,
      min_n = 2
      ) %>%
      set_mode("regression") %>%
      set_engine("xgboost"),

    # 4. Bayesian nonparametric ------------------------------------------------
    BART = parsnip::bart(
                  trees = tune(),
                  prior_terminal_node_coef = tune(),
                  prior_terminal_node_expo = tune()
                ) %>%
                  set_engine("dbarts", sigest = 1, seed = 1234, nskip = 1000) %>%
                  set_mode("regression"),

    # 5. Rule‑based regression -------------------------------------------------
    Cubist = cubist_rules(
                committees = tune(),
                neighbors = tune(),
                max_rules = tune()
                ) %>%
      set_mode("regression") %>%
      set_engine("Cubist"),

    # 6. Neural network autoregression (NNETAR) --------------------------------
    # Feed-forward NN with AR lags as inputs; ensemble of num_networks nets
    # averaged for stability. Conservative bounds: p ≤ 5, hidden_units ≤ 10.
    NNETAR = modeltime::nnetar_reg(
                  non_seasonal_ar = tune(),   # AR order p (dials default: 0–5)
                  hidden_units    = tune(),   # hidden layer size (dials default: 1–10)
                  num_networks    = 20,       # ensemble size (fixed)
                  penalty         = 0.1,      # weight decay for regularization
                  epochs          = 100       # training iterations (fixed)
                ) %>%
      set_mode("regression") %>%
      set_engine("nnetar"),

    # 7. Dynamic factor model --------------------------------------------------
    DFM = dfm_reg(
                  factors = tune(),
                  lags = tune()
                  ) %>%
      set_mode("regression") %>%
      set_engine("dfms",
                 tol      = 1e-05,
                 max.iter = 2500
      )

  )

  # Extended model set: .default_models plus the models removed from the
  # default suite. Available for users who wish to run the full battery,
  # e.g. macroNowcast(models_list = .extended_models).
  .extended_models <<- c(.default_models, list(

    # The ARIMAX (auto_arima on the target, every predictor as an external
    # regressor): in the default suite until 0.0.9.6, moved here in 0.0.9.7
    # (rarely competitive out of sample, explosive refits on the pandemic
    # windows).
    # The ARIMAX code paths (the rolling table, the calibration refits) stay
    # for the runs that name it.
    AR = arima_reg() %>%
      set_mode("regression") %>%
      set_engine("auto_arima",
                 seasonal = FALSE,
                 D        = 0,
                 ic       = "bic"
                 ),

    SVM_lin = svm_linear(
      cost = tune(),
      margin = tune()) %>%
      set_engine("kernlab") %>%
      set_mode("regression"),

    SVM_poly = svm_poly(
      cost = tune(),
      degree = tune(),
      scale_factor = tune(),
      margin = tune()) %>%
      set_engine("kernlab") %>%
      set_mode("regression"),

    SVM_rbf = svm_rbf(
      cost = tune(),
      rbf_sigma = tune(),
      margin = tune()
    ) %>%
      set_engine("kernlab") %>%
      set_mode("regression"),

    KNN = nearest_neighbor(
                  neighbors = tune(),
                  weight_func = "epanechnikov",
                  dist_power = tune()
                  ) %>%
      set_mode("regression") %>%
      set_engine("kknn"),

    Decision_Tree = decision_tree(cost_complexity = tune(), tree_depth = tune()) %>%
      set_mode("regression") %>%
      set_engine("rpart"),

    Bagged_Trees = bag_tree(cost_complexity = tune(), tree_depth = tune()) %>%
      set_mode("regression") %>%
      set_engine("rpart"),

    MLP = mlp(
          hidden_units = tune(),
          penalty = tune(),
          epochs = tune()
        ) %>%
      set_engine("nnet") %>%
      set_mode("regression")

  ))

}
