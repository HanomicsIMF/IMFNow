#' AR-anchored nowcast: a nowcast combined with the AR(1) forecast of the target
#'
#' The AR-anchored nowcast is the weighted average of a nowcast of the suite
#' (the Ensemble or the best model) and the one-step AR(1) forecast of the
#' target from its own history (the `AR1` benchmark of
#' [univariate_benchmarks()]):
#' \deqn{\hat y^C_t = w_t \, \hat y^{A}_t + (1 - w_t) \, \hat y^{S}_t ,}
#' with the weight `w_t` on the AR(1) chosen on a grid (0, 0.1, ..., 1) as the
#' value that minimises the sum of squared combination errors over the dates
#' of the out-of-sample record strictly before `t` at which the actual value,
#' the nowcast and the AR(1) forecast are all finite. No weight is chosen,
#' and the anchored value is `NA`, until `min_prior` such dates exist; ties
#' go to the smaller weight. The weight therefore adapts, date by date, to how
#' much the suite has been adding over the target's own persistence, and
#' nothing is refitted: the inputs are the out-of-sample record that the
#' conformal calibration already produces and the AR(1) benchmark.
#'
#' `anchored_nowcast()` computes the leave-future-out combination over a
#' record; `anchor_weight()` returns the single weight chosen on a whole
#' record, the one `macroNowcast()` applies at the nowcast dates. The
#' combination is linear, so it can be formed on the differenced record of a
#' differenced target and in levels at the nowcast dates with the same
#' weight: the errors are identical on both scales.
#'
#' `macroNowcast()` builds it for the Ensemble and for the best model, with a
#' conformal band from the absolute combination errors over the record (the
#' additive rule of the other intervals), and returns it in `$anchored`;
#' `outputNowcast()` places it next to the models in the out-of-sample loss
#' table and the exports.
#'
#' @param actual Numeric vector: the realised target at `dates`.
#' @param nowcast Numeric vector: the suite's out-of-sample nowcast at `dates`
#'   (`NA` where it does not exist).
#' @param ar Numeric vector: the AR(1) one-step forecast at `dates`, on the
#'   same scale as `nowcast`.
#' @param dates `Date` vector aligned with the three series; the record is
#'   ordered by it.
#' @param grid Numeric vector of candidate weights on the AR(1) forecast.
#' @param min_prior Integer: minimum number of prior dates with all three
#'   values finite before a weight is chosen.
#'
#' @return `anchored_nowcast()`: a data frame with one row per date, in date
#'   order: `date`, `.pred` (the anchored value, `NA` where no weight could be
#'   chosen or a component is missing), `w_ar` (the weight on the AR(1)) and
#'   `n_prior` (the number of prior dates the weight was chosen on).
#'   `anchor_weight()`: a single weight, `NA` when fewer than `min_prior`
#'   dates qualify.
#'
#' @examples
#' d <- seq(as.Date("2018-01-01"), by = "quarter", length.out = 16)
#' set.seed(1)
#' y  <- as.numeric(3 + arima.sim(list(ar = 0.6), 16))
#' ar <- c(NA, 3 + 0.6 * (y[-16] - 3))      # the AR(1) forecast, known coefficients
#' nc <- y + rnorm(16, 0, 2)                # a noisy nowcast
#' anchored_nowcast(y, nc, ar, d)
#' anchor_weight(y, nc, ar)
#' @export
anchored_nowcast <- function(actual, nowcast, ar, dates,
                             grid = seq(0, 1, by = 0.1), min_prior = 8L) {
  n <- length(actual)
  stopifnot(length(nowcast) == n, length(ar) == n, length(dates) == n)
  ord <- order(dates)
  actual <- as.numeric(actual)[ord]; nowcast <- as.numeric(nowcast)[ord]
  ar <- as.numeric(ar)[ord]; dates <- dates[ord]
  ok <- is.finite(actual) & is.finite(nowcast) & is.finite(ar)
  w_used <- rep(NA_real_, n); pred <- rep(NA_real_, n); n_prior <- integer(n)
  for (i in seq_len(n)) {
    prior <- which(ok & seq_len(n) < i)
    n_prior[i] <- length(prior)
    if (length(prior) < min_prior || is.na(nowcast[i]) || is.na(ar[i])) next
    w <- .anchor_weight_impl(actual[prior], nowcast[prior], ar[prior], grid)
    w_used[i] <- w
    pred[i] <- w * ar[i] + (1 - w) * nowcast[i]
  }
  data.frame(date = dates, .pred = pred, w_ar = w_used, n_prior = n_prior)
}

#' @rdname anchored_nowcast
#' @export
anchor_weight <- function(actual, nowcast, ar, grid = seq(0, 1, by = 0.1), min_prior = 8L) {
  stopifnot(length(nowcast) == length(actual), length(ar) == length(actual))
  ok <- is.finite(actual) & is.finite(nowcast) & is.finite(ar)
  if (sum(ok) < min_prior) return(NA_real_)
  .anchor_weight_impl(actual[ok], nowcast[ok], ar[ok], grid)
}

# The grid value minimising the sum of squared combination errors (first
# minimum, so ties go to the smaller weight). Inputs already finite.
.anchor_weight_impl <- function(y, s, a, grid) {
  sse <- vapply(grid, function(w) sum((w * a + (1 - w) * s - y)^2), numeric(1))
  grid[which.min(sse)]
}

# The additive conformal half-width of the package's interval rule: the
# ceiling(level * (n + 1))-th smallest absolute error, Inf when that index
# exceeds n, NA with fewer than 5 scores (the rule of extract_all_results()).
.anchor_half_width <- function(abs_err, level) {
  s <- sort(abs_err[is.finite(abs_err)])
  n <- length(s)
  if (n < 5L) return(NA_real_)
  k <- ceiling(level * (n + 1))
  if (k > n) Inf else s[k]
}

# The AR-anchored nowcasts of a macroNowcast() run. Internal.
#
# `oos`: the anchored series on the out-of-sample record, in the layout of
# `nowcast_oos` (`date`, `.model_desc`, `.pred_oos`, `actual`, `window_n`;
# macroNowcast() adds the level columns to the three tables afterwards)
# plus `w_ar` and `n_prior`; `.model_desc` is "Anchored_Ensemble" (the
# Ensemble combined with the AR(1)) and "Anchored_Best" (the best model
# combined with it). On the record's scale (first differences when the target
# was differenced; the AR(1) benchmark is on that scale too), with `NA` until
# `min_prior` prior errors exist.
# `nowcast`: the anchored nowcasts in levels for the nowcast dates at every
# confidence level of `all_models_nowcast`: `date`, `.model_desc`, `.pred`,
# `.pred_lower`, `.pred_upper`, `conf_level`, `w_ar` (the weight chosen on the
# whole record) and `n_scores` (the combination errors the band is calibrated
# on). The band is the additive conformal half-width of the absolute
# combination errors over the record, restricted to the calibration pool
# when one is set: NA bounds with fewer than 5 of them, infinite when the
# level's order statistic lies beyond the sample.
# `pool`: the calibration pool of extract_all_results() (its attribute
# "calibration_pool": `date`, `in_pool`); the band is calibrated on the
# combination errors of the dates in the pool only, the weights on the whole
# record. NULL keeps every date.
# NULL when there is no out-of-sample record.
.nowcast_anchored <- function(nowcast_oos, bench_oos, all_models_nowcast, bench_nowcast,
                              best_id, nowcast_dates, grid = seq(0, 1, by = 0.1),
                              min_prior = 8L, pool = NULL) {
  if (!is.data.frame(nowcast_oos) || nrow(nowcast_oos) == 0 ||
      !is.data.frame(bench_oos) || nrow(bench_oos) == 0) return(NULL)

  # one row per record date; the components joined on the date
  ref <- unique(nowcast_oos[, c("date", "actual", "window_n")])
  ref <- ref[!duplicated(ref$date), , drop = FALSE]
  ref <- ref[order(ref$date), , drop = FALSE]
  pick <- function(tab, name, col) {
    sub <- tab[tab$.model_desc == name, , drop = FALSE]
    sub[[col]][match(ref$date, sub$date)]
  }
  ar_oos  <- pick(bench_oos, "AR1", ".pred_oos")
  suites  <- list(Anchored_Ensemble = pick(nowcast_oos, "Ensemble", ".pred_oos"),
                  Anchored_Best     = pick(nowcast_oos, best_id, ".pred_oos"))

  oos_rows <- lapply(names(suites), function(nm) {
    a <- anchored_nowcast(ref$actual, suites[[nm]], ar_oos, ref$date, grid = grid, min_prior = min_prior)
    data.frame(date = ref$date, .model_desc = nm, .pred_oos = a$.pred, actual = ref$actual,
               window_n = as.integer(ref$window_n), w_ar = a$w_ar, n_prior = a$n_prior,
               stringsAsFactors = FALSE)
  })
  oos <- do.call(rbind, oos_rows)
  rownames(oos) <- NULL

  nc <- NULL
  if (length(nowcast_dates) > 0 && is.data.frame(all_models_nowcast) &&
      is.data.frame(bench_nowcast) && nrow(bench_nowcast) > 0) {
    levels <- sort(unique(all_models_nowcast$conf_level))
    ar_nc <- bench_nowcast[bench_nowcast$.model_desc == "AR1", , drop = FALSE]
    ar_now <- ar_nc$.pred[match(nowcast_dates, ar_nc$date)]
    suite_ids <- c(Anchored_Ensemble = "Ensemble", Anchored_Best = best_id)
    nc_rows <- list()
    for (nm in names(suites)) {
      w <- anchor_weight(ref$actual, suites[[nm]], ar_oos, grid = grid, min_prior = min_prior)
      err <- abs(oos$actual - oos$.pred_oos)[oos$.model_desc == nm]
      if (is.data.frame(pool)) {
        in_pool <- pool$in_pool[match(ref$date, pool$date)]
        err[is.na(in_pool) | !in_pool] <- NA_real_
      }
      n_scores <- sum(is.finite(err))
      for (cl in levels) {
        s <- all_models_nowcast[all_models_nowcast$.model_desc == suite_ids[[nm]] &
                                  all_models_nowcast$conf_level == cl, , drop = FALSE]
        suite_now <- s$.pred[match(nowcast_dates, s$date)]
        pred <- if (is.na(w)) rep(NA_real_, length(nowcast_dates)) else w * ar_now + (1 - w) * suite_now
        hw <- if (is.na(w)) NA_real_ else .anchor_half_width(err, cl)
        nc_rows[[length(nc_rows) + 1L]] <- data.frame(
          date = nowcast_dates, .model_desc = nm, .pred = pred,
          .pred_lower = pred - hw, .pred_upper = pred + hw, conf_level = cl,
          w_ar = w, n_scores = as.integer(n_scores), stringsAsFactors = FALSE)
      }
    }
    nc <- do.call(rbind, nc_rows)
    rownames(nc) <- NULL
  }
  list(oos = oos, nowcast = nc, best_model = best_id)
}
