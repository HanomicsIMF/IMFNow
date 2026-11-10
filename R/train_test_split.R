#' Train-Test Split for Time Series Data
#'
#' Splits a data frame into training and test sets respecting temporal order.
#' The split can be defined by a proportion of observations allocated to training,
#' a fixed number of test periods, or an explicit date cutoff.
#'
#' @param data A data frame containing the data. Must include a column of class `Date`.
#' @param split A numeric value or a `Date` object defining the split point:
#'   - If a number between 0 and 1, interpreted as the proportion of observations
#'     allocated to the training set (e.g., `0.8` for an 80/20 split).
#'   - If an integer greater than or equal to 1, interpreted as the number of
#'     observations to hold out in the test set.
#'   - If a `Date`, all observations up to and including that date go to training;
#'     observations after that date go to test.
#' @param depvar An optional character string with the name of the dependent variable.
#'   When provided, the function checks that the test set contains at least one
#'   non-missing value of the dependent variable for evaluation purposes.
#'
#' @return A list containing:
#' \item{train}{A data frame with the training observations (earlier dates).}
#' \item{test}{A data frame with the test observations (later dates).}
#' \item{split_date}{The `Date` value at which the split occurs (last date in training).}
#' \item{n_train}{Number of training observations.}
#' \item{n_test}{Number of test observations.}
#'
#' @details
#' The function sorts the data by date before splitting, so the input does not
#' need to be pre-sorted. For time series forecasting and nowcasting, a temporal
#' split avoids information leakage from future observations into the training set.
#'
#' @examples
#' \dontrun{
#'   # --- Load example data ---
#'   data("data_example")
#'   bra <- data_example$BRA
#'
#'   # --- 1. Split: hold out the last 4 quarters for testing ---
#'   splits <- train_test_split(bra, split = 4, depvar = "gdp")
#'   splits$n_train
#'   splits$n_test
#'
#'   # --- 2. Prepare data for macroNowcast ---
#'   # Save the actual GDP values from the test set for later evaluation
#'   actual_gdp <- splits$test$gdp
#'
#'   # Mask the target in the test set so macroNowcast treats those
#'   # periods as out-of-sample forecasts
#'   test_masked     <- splits$test
#'   test_masked$gdp <- NA
#'
#'   # Combine training data with the masked test data
#'   nowcast_data <- rbind(splits$train, test_masked)
#'
#'   # --- 3. Fit the model on training data ---
#'   library(tidymodels)
#'   fit <- macroNowcast(
#'     formula     = gdp ~ .,
#'     data        = nowcast_data,
#'     lags_y      = 1,
#'     models_list = list(
#'       XGBoost = boost_tree(mode = "regression",
#'                            trees = tune(), learn_rate = tune()) %>%
#'                   set_engine("xgboost"),
#'       LASSO   = linear_reg(penalty = tune(), mixture = 1) %>%
#'                   set_engine("glmnet")
#'     ),
#'     cv_param = list(reps = 50),
#'     seed     = 42
#'   )
#'
#'   # --- 4. Evaluate on the held-out test set ---
#'   # Extract predictions for the test dates
#'   eval_df <- fit$nowcast %>%
#'     dplyr::filter(date %in% splits$test$date) %>%
#'     dplyr::mutate(actual = actual_gdp)
#'
#'   print(eval_df)
#'
#'   # Out-of-sample accuracy
#'   yardstick::rmse_vec(eval_df$actual, eval_df$.pred)
#'   yardstick::mae_vec(eval_df$actual, eval_df$.pred)
#'   yardstick::rsq_vec(eval_df$actual, eval_df$.pred)
#'
#'   # --- 5. Plot actual vs. forecast ---
#'   ggplot2::ggplot(eval_df, ggplot2::aes(x = date)) +
#'     ggplot2::geom_line(ggplot2::aes(y = actual, colour = "Actual")) +
#'     ggplot2::geom_line(ggplot2::aes(y = .pred,  colour = "Forecast")) +
#'     ggplot2::geom_ribbon(ggplot2::aes(ymin = .pred_lower,
#'                                       ymax = .pred_upper),
#'                          alpha = 0.2) +
#'     ggplot2::labs(title = "Out-of-sample evaluation",
#'                   x = "Date", y = "GDP Growth") +
#'     IMFNow::theme_IMF()
#' }
#'
#' @export
train_test_split <- function(data, split = 0.8, depvar = NULL) {

  data <- as.data.frame(data)

  ## Identify the date column
  date_cols <- which(sapply(data, inherits, "Date"))
  if (length(date_cols) == 0) {
    stop("The data must contain at least one column of class `Date`.\n",
         "Use `as.Date()` to convert a character column. See `help(as.Date)`.")
  }

  date_col_name <- names(data)[date_cols[1]]
  data <- data[order(data[[date_col_name]]), ]
  n <- nrow(data)

  ## Determine the split index

  if (inherits(split, "Date")) {

    split_idx <- max(which(data[[date_col_name]] <= split))
    if (is.infinite(split_idx) || split_idx < 1) {
      stop("The split date is before all observations in the data.")
    }
    if (split_idx >= n) {
      stop("The split date is after all observations. No test data would remain.")
    }

  } else if (is.numeric(split)) {

    if (split > 0 && split < 1) {
      split_idx <- floor(n * split)
    } else if (split >= 1) {
      split <- as.integer(split)
      if (split >= n) {
        stop("The number of test observations (", split, ") must be less than the total (", n, ").")
      }
      split_idx <- n - split
    } else {
      stop("`split` must be a positive number or a Date.")
    }

  } else {
    stop("`split` must be a numeric value (proportion or count) or a Date.")
  }

  if (split_idx < 2) {
    stop("Training set must contain at least 2 observations.")
  }

  data_train <- data[1:split_idx, ]
  data_test  <- data[(split_idx + 1):n, ]

  ## Warn if the dependent variable is entirely missing in the test set
  if (!is.null(depvar)) {
    if (!(depvar %in% names(data))) {
      warning("Variable `", depvar, "` not found in the data.")
    } else if (all(is.na(data_test[[depvar]]))) {
      warning("The dependent variable `", depvar,
              "` is entirely missing in the test set. ",
              "Out-of-sample evaluation will not be possible.")
    }
  }

  list(
    train      = data_train,
    test       = data_test,
    split_date = data_train[[date_col_name]][split_idx],
    n_train    = split_idx,
    n_test     = n - split_idx
  )
}
