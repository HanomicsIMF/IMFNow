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
#' Rows of \code{new_data} that reproduce a training predictor row (compared
#' value by value, wherever the row sits in \code{new_data}) are
#' in-sample rows and receive the fitted common component of the training
#' fit at that row. Every other row is a new observation: a ragged-edge row whose predictors are (at least partly)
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
#' The state space is the one \code{dfms::DFM()} stores (\code{ss_full},
#' dfms 1.0 and later); with an older \code{dfms} (0.3.0 stores none) or
#' \code{save.full.state = FALSE} it is rebuilt in companion form from the
#' fitted \code{A}, \code{C}, \code{Q} and \code{R}, with a zero initial
#' state and the unconditional factor covariance (before 0.0.9.9 such
#' objects fell back to the factor forecast on every nowcast row). When a new
#' row has no finite predictor value at all, when neither the state space nor
#' the matrices are there, or when the smoother fails, the h-step factor
#' forecast of the training fit is used for the new rows instead, which
#' ignores the predictors observed in those rows, and a warning saying why is
#' issued once per session. Objects
#' without the \code{"imfnow"} attribute (not fitted through this package)
#' always use the factor-forecast path.
#'
#' Across \code{dfms} versions the engine reproduces: on the Uganda example
#' data, \code{dfms} 0.3.0 and 1.0.1 return the same \code{A}, \code{C},
#' \code{Q}, \code{R}, factors and log-likelihood for every configuration
#' tried and, through this function, the same in-sample predictions and the
#' same nowcast, to the last digit.
#' Before 0.0.9.9, DFM records could differ between two installations with
#' different \code{dfms} versions (1.0.0 on one, 0.3.0 on the other), because
#' the Kalman-smoother nowcast ran on the first and the factor forecast on
#' the second; the tuning spec now stamps the \code{dfms} version so that
#' \code{\link{check_tuning}} reports such a difference.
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

  # Identify in-sample rows: every row of new_data that reproduces a training
  # predictor row value by value gets that row's in-sample prediction,
  # wherever it sits in new_data; the other rows are new. Until 0.0.8.4 only
  # the leading rows of new_data were compared with the training rows, as a
  # block: a row of the data that was not a training row (a historical row
  # with a missing predictor, left out of the fitted sample) broke the block
  # match, every row counted as new, and the prediction over the data came
  # back a constant.
  row_key <- function(m) apply(signif(unname(m), 8), 1, paste, collapse = "|")
  idx <- match(row_key(new_x), row_key(X_train[, x_names, drop = FALSE]))
  is_new <- is.na(idx)

  out <- numeric(n_new)
  if (any(!is_new)) out[!is_new] <- in_sample_pred[idx[!is_new]]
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
  ss <- .dfm_state_space(dfm_obj)
  nowcast <- NULL
  kalman_error <- NULL
  if (!is.null(ss)) {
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
    }, error = function(e) { kalman_error <<- conditionMessage(e); NULL })
  }

  if (is.null(nowcast)) {
    # The reason is in the warning (0.0.8.6): until 0.0.8.5 it said "failed
    # or no stored state space", which hid that the dfms version in use
    # (0.3.0) stores no state space.
    reason <- if (is.null(ss)) {
      "the fitted object carries neither a stored state space nor the matrices (A, C, Q, R) to rebuild one"
    } else {
      paste0("the Kalman smoother step failed (", kalman_error, ")")
    }
    rlang::warn(paste0("DFM nowcast on the ragged-edge rows: ", reason,
                       "; using the h-step factor forecast for the new rows instead, which ",
                       "ignores the predictors observed in those rows."),
                .frequency = "once",
                .frequency_id = paste0("imfnow_dfm_smoother_fallback_", if (is.null(ss)) "no_ss" else "error"))
    nowcast <- factor_forecast(h)
  }

  out[is_new] <- nowcast
  out
}

#' The state space of a fitted DFM in companion form (internal)
#'
#' `dfms::DFM()` stores the full state space of the fitted model in
#' `ss_full` since dfms 1.0 (`save.full.state = TRUE`, the default): the
#' companion-form matrices `A`, `C`, `Q`, `R` and the initial state `F_0`
#' and covariance `P_0` after the EM steps. Older versions (0.3.0 in the
#' author's session of December 2026) store no `ss_full`, so the
#' Kalman-smoother nowcast of [predict_dfm()] fell back to the h-step factor
#' forecast on every nowcast row without saying why. The state space is
#' rebuilt here from the matrices every version stores: the VAR
#' coefficients `A` (r by rp), the loadings `C` (n by r), the factor
#' innovation covariance `Q` (r by r) and the idiosyncratic covariance `R`,
#' in the companion form `dfms` itself uses (`init_cond()`), with a zero
#' initial state and the unconditional covariance of the factor VAR
#' (Lyapunov equation) as `P_0`. After a training sample of the usual
#' length the initial condition has no visible effect on the smoothed state
#' at the end of the sample, where the nowcast is read.
#'
#' @param dfm_obj A fitted `dfm` object.
#' @return A list `A`, `C`, `Q`, `R`, `F_0`, `P_0`, with the element
#'   `rebuilt` `TRUE` when it was rebuilt; `NULL` when neither the stored
#'   state space nor the matrices are there.
#' @keywords internal
#' @noRd
.dfm_state_space <- function(dfm_obj) {
  ss <- dfm_obj$ss_full
  if (is.list(ss) && !is.null(ss$A) && !is.null(ss$C) && !is.null(ss$Q) && !is.null(ss$R) &&
      !is.null(ss$F_0) && !is.null(ss$P_0)) {
    ss$rebuilt <- FALSE
    return(ss)
  }
  A <- dfm_obj$A; C <- dfm_obj$C; Q <- dfm_obj$Q; R <- dfm_obj$R
  if (is.null(A) || is.null(C) || is.null(Q) || is.null(R)) return(NULL)
  A <- unname(as.matrix(A)); C <- unname(as.matrix(C)); Q <- unname(as.matrix(Q))
  r <- nrow(A); rp <- ncol(A); n <- nrow(C)
  if (r < 1L || rp < r || rp %% r != 0L || ncol(C) != r || !all(dim(Q) == r)) return(NULL)
  A_full <- rbind(A, if (rp > r) cbind(diag(rp - r), matrix(0, rp - r, r)))
  C_full <- cbind(C, matrix(0, n, rp - r))
  Q_full <- matrix(0, rp, rp); Q_full[seq_len(r), seq_len(r)] <- Q
  R_full <- if (is.matrix(R)) unname(R) else diag(as.numeric(R), n)
  if (!all(dim(R_full) == n)) return(NULL)
  P_0 <- tryCatch({
    M <- diag(rp^2) - kronecker(A_full, A_full)
    diag(M) <- diag(M) + 1e-8
    P <- matrix(solve(M, as.numeric(Q_full)), rp, rp)
    P <- (P + t(P)) / 2
    if (!all(is.finite(P))) stop("non-finite")
    P
  }, error = function(e) diag(rp))
  list(A = A_full, C = C_full, Q = Q_full, R = R_full, F_0 = rep(0, rp), P_0 = P_0, rebuilt = TRUE)
}
