#' Predict from a Fitted Dynamic Factor Model (DFM)
#'
#' Generates predictions of the dependent variable from a fitted DFM object for
#' in-sample rows and for new rows, on the original scale of the data.
#'
#' @param dfm_object_fit A fitted DFM object returned by \code{dfm_fit}, containing model parameters and preprocessing metadata.
#' @param new_data A data frame with the same predictor columns as the data used for fitting.
#'
#' @return A numeric vector of predicted values for the dependent variable, matching the number of rows in \code{new_data}.
#'
#' @details
#' Rows of \code{new_data} that reproduce the training predictor rows (the
#' leading rows, compared value by value) are in-sample rows and receive the
#' fitted common component of the training fit. Every other row is a new
#' observation: a ragged-edge row whose predictors are (at least partly)
#' observed while the target is not. For those rows the Kalman filter and
#' smoother of the fitted model (\code{dfms::SKFS}, with the estimated system
#' matrices held fixed) are run over the training matrix extended by the new
#' rows with the target set to missing, and the prediction is the smoothed
#' common component of the target at those rows. The nowcast therefore
#' conditions on the same-period information in the predictors through the
#' measurement update, as a dynamic factor model nowcast should, without
#' re-estimating any parameter. An h-step factor forecast would ignore the
#' predictor values of the nowcast rows, and re-estimating the model by EM on
#' the augmented matrix is slow inside tuning loops.
#'
#' When a new row has no finite predictor value at all, when the fitted object
#' carries no stored state space (\code{save.full.state = FALSE}), or when the
#' smoother fails, the h-step factor forecast of the training fit is used for
#' the new rows instead and a warning is issued once per session. Objects
#' without the \code{"imfnow"} attribute (not fitted through this package)
#' always use the factor-forecast path.
#'
#' @examples
#' \dontrun{
#'   data <- data.frame(y = rnorm(100), x1 = rnorm(100), x2 = rnorm(100))
#'   fit <- dfm_fit(y ~ ., data, r = 2, p = 1)
#'   new_data <- rbind(data, data[1:5, ])
#'   preds <- predict_dfm(fit, new_data)
#' }
#'
#' @export
predict_dfm <- function(dfm_object_fit, new_data){

  # Handle both parsnip-wrapped objects ($fit) and raw dfm objects
  if (!is.null(dfm_object_fit$fit) && inherits(dfm_object_fit$fit, "dfm")) {
    dfm_obj <- dfm_object_fit$fit
    depvar  <- dfm_object_fit$preproc$y_var
  } else {
    dfm_obj <- dfm_object_fit
    depvar  <- NULL
  }

  stats_vars <- as.data.frame(attr(dfm_obj[["X_imp"]], "stats"))

  if (is.null(depvar) || !(depvar %in% stats_vars$Variable)) {
    # Fallback: use the first variable (y is placed first by dfm_fit)
    depvar <- stats_vars$Variable[1]
  }

  unscale_dep <- function(pred_mat) {
    pred_mat <- as.matrix(pred_mat)
    vals <- pred_mat * (array(1, c(nrow(pred_mat), 1)) %*% t(stats_vars$SD)) +
      array(1, c(nrow(pred_mat), 1)) %*% t(stats_vars$Mean)
    colnames(vals) <- stats_vars$Variable
    as.numeric(vals[, depvar])
  }

  n_train <- nrow(dfm_obj$X_imp)
  n_new   <- nrow(new_data)
  in_sample_pred <- unscale_dep(dfm_obj[["F_qml"]] %*% t(dfm_obj[["C"]]))

  # Legacy path (objects without the training record, or no new rows that
  # can be conditioned on): h-step factor forecast of the training fit.
  factor_forecast <- function(h) {
    unscale_dep(predict(dfm_obj, h = h)$X_fcst)
  }

  meta <- attr(dfm_obj, "imfnow")
  if (is.null(meta) || !all(meta$x_names %in% names(new_data))) {
    horizon <- n_new - n_train
    if (horizon > 0) {
      return(c(in_sample_pred, factor_forecast(horizon)))
    } else if (horizon < 0) {
      return(factor_forecast(n_new))
    }
    return(in_sample_pred)
  }

  x_names <- meta$x_names
  X_train <- meta$X_train
  if (!is.null(meta$y_name) && meta$y_name %in% colnames(X_train)) depvar <- meta$y_name
  new_x   <- as.matrix(new_data[, x_names, drop = FALSE])
  storage.mode(new_x) <- "double"

  # Identify in-sample rows: the leading rows of new_data that reproduce the
  # training predictor rows value by value (this is the case when modeltime
  # forecasts over the full data set; the historical rows then come first).
  n_lead <- min(n_new, n_train)
  lead_match <- FALSE
  if (n_lead > 0) {
    train_x <- X_train[seq_len(n_lead), x_names, drop = FALSE]
    lead_match <- isTRUE(all.equal(unname(new_x[seq_len(n_lead), , drop = FALSE]),
                                   unname(train_x), tolerance = 1e-8,
                                   check.attributes = FALSE))
  }
  if (lead_match && n_lead == n_train) {
    is_new <- c(rep(FALSE, n_train), rep(TRUE, n_new - n_train))
  } else if (lead_match) {
    # Subset of the training rows only
    return(in_sample_pred[seq_len(n_new)])
  } else {
    is_new <- rep(TRUE, n_new)
  }

  out <- numeric(n_new)
  if (any(!is_new)) out[!is_new] <- in_sample_pred[seq_len(sum(!is_new))]
  if (!any(is_new)) return(out)

  new_rows <- new_x[is_new, , drop = FALSE]
  h <- nrow(new_rows)

  if (!any(is.finite(new_rows))) {
    out[is_new] <- factor_forecast(h)
    return(out)
  }

  # Ragged-edge nowcast: run the Kalman filter and smoother of the fitted
  # model (its estimated system matrices, held fixed) over the training
  # matrix extended by the new rows with the target missing, and read the
  # smoothed common component of the target at those rows. Conditioning on
  # the same-period predictors happens through the measurement update of the
  # new rows; no parameter is re-estimated, so this is cheap and stable
  # inside tuning loops (re-estimating by EM on the augmented matrix is
  # slow and can crash inside dfms's EM routine).
  ss <- dfm_obj$ss_full
  nowcast <- NULL
  if (!is.null(ss) && !is.null(ss$A) && !is.null(ss$C) && !is.null(ss$F_0) && !is.null(ss$P_0)) {
    nowcast <- tryCatch({
      vars <- as.character(stats_vars$Variable)
      X_aug <- rbind(X_train[, vars, drop = FALSE],
                     cbind(matrix(NA_real_, nrow = h, ncol = 1, dimnames = list(NULL, depvar)),
                           new_rows)[, vars, drop = FALSE])
      X_std <- sweep(sweep(X_aug, 2, stats_vars$Mean, "-"), 2, stats_vars$SD, "/")
      kfs <- dfms::SKFS(X_std, ss$A, ss$C, ss$Q, ss$R, ss$F_0, ss$P_0, FALSE)
      pred_std <- kfs$F_smooth %*% t(ss$C)
      col <- match(depvar, vars)
      vals <- as.numeric(pred_std[(nrow(X_aug) - h + 1):nrow(X_aug), col]) *
        stats_vars$SD[col] + stats_vars$Mean[col]
      if (length(vals) != h || !all(is.finite(vals))) stop("non-finite DFM nowcast")
      vals
    }, error = function(e) NULL)
  }

  if (is.null(nowcast)) {
    rlang::warn(paste0("DFM Kalman-smoother nowcast on the ragged-edge rows failed or the ",
                       "fitted object has no stored state space; using the h-step factor ",
                       "forecast for the new rows instead."),
                .frequency = "once", .frequency_id = "imfnow_dfm_smoother_fallback")
    nowcast <- factor_forecast(h)
  }

  out[is_new] <- nowcast
  out
}
