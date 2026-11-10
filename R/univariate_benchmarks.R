#' Univariate benchmark forecasts of the target
#'
#' One-step forecasts of the target from its own observed history before each
#' date, the yardsticks a nowcast should be compared with: the naive
#' carry-forward (last observed value), the four-quarter moving average
#' (mean of the last four observed values) and the AR(1) forecast
#' (`stats::arima(order = c(1, 0, 0))` with intercept, one step ahead), each
#' fitted on the observations strictly before the date in question.
#' `macroNowcast()` computes them in levels of the target for every date of
#' the out-of-sample record and for the nowcast dates, and returns them in
#' `$benchmarks`; `outputNowcast()` places them next to the models in the
#' out-of-sample loss table and the exports.
#'
#' @param y Numeric vector: the target in levels, with `NA` where unobserved.
#' @param dates `Date` vector aligned with `y`.
#' @param at `Date` vector of the dates to forecast (each from the history
#'   strictly before it).
#'
#' @return A data frame with one row per date in `at`: `date`, `Naive`, `MA4`,
#'   `AR1` (the three forecasts, `NA` when the history is too short or the AR
#'   fit fails) and `window_n` (number of observed values before the date).
#'
#' @examples
#' y <- c(2.1, 2.4, 1.9, 2.8, 3.0, NA)
#' d <- seq(as.Date("2024-01-01"), by = "quarter", length.out = 6)
#' univariate_benchmarks(y, d, at = d[5:6])
#' @export
univariate_benchmarks <- function(y, dates, at) {
  stopifnot(length(y) == length(dates))
  rows <- lapply(at, function(t) {
    h <- y[dates < t & !is.na(y)]
    n <- length(h)
    naive <- if (n >= 1L) h[n] else NA_real_
    ma4   <- if (n >= 1L) mean(utils::tail(h, 4L)) else NA_real_
    ar1   <- if (n >= 3L) {
      tryCatch(as.numeric(stats::predict(stats::arima(h, order = c(1L, 0L, 0L)), n.ahead = 1L)$pred),
               error = function(e) NA_real_)
    } else NA_real_
    data.frame(date = t, Naive = naive, MA4 = ma4, AR1 = ar1, window_n = n)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(date = as.Date(character(0)), Naive = numeric(0), MA4 = numeric(0),
                      AR1 = numeric(0), window_n = integer(0))
  }
  rownames(out) <- NULL
  out
}

# The benchmarks of a macroNowcast() run: `oos`, in the layout and on the scale
# of `nowcast_oos` (first differences when the target was differenced), and
# `nowcast`, the level forecasts for the nowcast dates. Internal.
.nowcast_benchmarks <- function(data_orig, depvar, nowcast_oos, nowcast_dates, nonstat_depvar) {
  y <- data_orig[[depvar]]
  d <- data_orig$date
  oos <- NULL
  if (is.data.frame(nowcast_oos) && nrow(nowcast_oos) > 0) {
    ref <- unique(nowcast_oos[, c("date", "actual")])
    ref <- ref[!duplicated(ref$date), , drop = FALSE]
    b <- univariate_benchmarks(y, d, at = ref$date)
    if (isTRUE(nonstat_depvar == 1)) {
      # The record is in first differences: a level forecast f_t becomes
      # f_t - y_{t-1} (y_{t-1} the last observed level, the naive forecast).
      base <- b$Naive
      b$Naive <- b$Naive - base; b$MA4 <- b$MA4 - base; b$AR1 <- b$AR1 - base
    }
    oos <- do.call(rbind, lapply(c("Naive", "MA4", "AR1"), function(m) {
      data.frame(date = b$date, .model_desc = m, .pred_oos = b[[m]],
                 actual = ref$actual[match(b$date, ref$date)],
                 window_n = as.integer(b$window_n), stringsAsFactors = FALSE)
    }))
    rownames(oos) <- NULL
  }
  nc <- NULL
  if (length(nowcast_dates) > 0) {
    b <- univariate_benchmarks(y, d, at = nowcast_dates)
    nc <- do.call(rbind, lapply(c("Naive", "MA4", "AR1"), function(m) {
      data.frame(date = b$date, .model_desc = m, .pred = b[[m]],
                 window_n = as.integer(b$window_n), stringsAsFactors = FALSE)
    }))
    rownames(nc) <- NULL
  }
  list(oos = oos, nowcast = nc)
}

# Out-of-sample loss table of outputNowcast(): models, Ensemble and benchmarks
# on the dates where the Ensemble is finite (every model available), with
# RMSE, MAE and mean error and the RMSE relative to the naive benchmark.
.oos_loss_table <- function(oos_tab, bench_oos) {
  if (!is.data.frame(oos_tab) || nrow(oos_tab) == 0) return(NULL)
  tab <- oos_tab[, c("date", ".model_desc", ".pred_oos", "actual")]
  kind <- stats::setNames(ifelse(tab$.model_desc == "Ensemble", "ensemble", "model"), tab$.model_desc)
  if (is.data.frame(bench_oos) && nrow(bench_oos) > 0) {
    tab <- rbind(tab, bench_oos[, c("date", ".model_desc", ".pred_oos", "actual")])
    kind <- c(kind, stats::setNames(rep("benchmark", 3), c("Naive", "MA4", "AR1")))
  }
  ens <- tab[tab$.model_desc == "Ensemble" & is.finite(tab$.pred_oos), "date"]
  common <- if (length(ens) > 0) unique(ens) else unique(tab$date[is.finite(tab$actual)])
  tab <- tab[tab$date %in% common & is.finite(tab$actual), , drop = FALSE]
  models <- unique(tab$.model_desc)
  rows <- lapply(models, function(m) {
    e <- tab$.pred_oos[tab$.model_desc == m] - tab$actual[tab$.model_desc == m]
    e <- e[is.finite(e)]
    data.frame(model = m, kind = unname(kind[m]), n = length(e),
               rmse = if (length(e)) sqrt(mean(e^2)) else NA_real_,
               mae  = if (length(e)) mean(abs(e)) else NA_real_,
               me   = if (length(e)) mean(e) else NA_real_,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  naive_rmse <- out$rmse[out$model == "Naive"]
  out$rmse_rel_naive <- if (length(naive_rmse) == 1 && is.finite(naive_rmse) && naive_rmse > 0) out$rmse / naive_rmse else NA_real_
  out <- out[order(out$rmse), , drop = FALSE]
  rownames(out) <- NULL
  out
}
