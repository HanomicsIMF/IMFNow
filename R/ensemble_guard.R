# The combiner of the Ensemble and the plausibility guard (internal).
#
# `.ensemble_rows()` forms the Ensemble prediction of every row of a
# dates x models matrix: the inverse-cross-validated-loss weighted mean
# (`"inverse_loss"`, the package's rule) or the median (`"median"`) of the
# members. The members of a row are the models not flagged by the guard
# (`guarded`, a logical matrix of the same shape; NULL or all FALSE flags
# none) whose prediction is finite. A row's Ensemble exists when at least
# `min_members` members remain (0.0.9.1; `.ensemble_min_members()` gives
# the floor, at least two models and at least half the suite by default).
# With `min_members` NULL the rule of the package until 0.0.9.0 applies: a
# row's Ensemble exists only when every unguarded member is finite (a
# missing fit invalidates the window) and at least two remain (all of them
# when the suite has fewer than two models). With nothing guarded and no
# member missing the weighted mean is the sum of the weights times the
# predictions, bit for bit the old computation; otherwise the surviving
# weights are renormalised. The attribute "n_members" is the number of
# members of every row (whether or not its Ensemble exists).
.ensemble_rows <- function(mat, weights, ensemble = c("inverse_loss", "median"), guarded = NULL,
                           min_members = NULL) {
  ensemble <- match.arg(ensemble)
  mat <- as.matrix(mat)
  n <- nrow(mat); m <- ncol(mat)
  if (is.null(guarded)) guarded <- matrix(FALSE, n, m)
  out <- rep(NA_real_, n)
  n_members <- integer(n)
  for (i in seq_len(n)) {
    candidate <- !guarded[i, ]
    member <- candidate & is.finite(mat[i, ])
    n_members[i] <- sum(member)
    if (is.null(min_members)) {
      if (sum(candidate) < min(2L, m) || any(candidate & !member)) next
    } else {
      if (sum(member) < min(min_members, m) || sum(member) < 1L) next
    }
    x <- mat[i, member]
    if (ensemble == "median") {
      out[i] <- stats::median(x)
    } else if (all(member)) {
      out[i] <- sum(weights * x)
    } else {
      w <- weights[member]
      out[i] <- sum(w * x) / sum(w)
    }
  }
  attr(out, "n_members") <- n_members
  out
}

# The floor on the Ensemble's membership (0.0.9.1): at least two models and
# at least `share` of the suite's `m` members (the models the
# cross-validation guard kept), never more than `m`. `share` NULL means the
# rule of 0.0.9.0 (every member), returned as NULL for `.ensemble_rows()`.
.ensemble_min_members <- function(m, share = 0.5) {
  if (is.null(share)) return(NULL)
  as.integer(min(m, max(2L, ceiling(m * share))))
}

# Validate the floor's share: NULL (every member) or a single number in (0, 1].
.ensemble_min_share_spec <- function(share) {
  if (is.null(share)) return(NULL)
  if (!is.numeric(share) || length(share) != 1L || !is.finite(share) || share <= 0 || share > 1) {
    stop("`ensemble_min_share` must be NULL (the Ensemble needs every member) or a single number in (0, 1]: ",
         "the share of the suite that must have predicted for the Ensemble to exist at a date.", call. = FALSE)
  }
  as.numeric(share)
}

# Which predictions of a row are implausible: further than `k` times the
# target's range over the training window from the median of the row's
# finite predictions. A row with fewer than three finite predictions is left
# alone (two models cannot tell which of them is out), and so is a row where
# the rule would flag half or more of its finite predictions: the median of
# such a row is not a centre to trust. (The rule needs a sane majority: with
# two of three models exploding the same way the third is set aside.) The guard is also off when the threshold is not finite or not
# positive (a degenerate target range). `k` NULL switches it off. Returns a
# logical matrix of the shape of `mat` (TRUE where a prediction is set aside)
# and, as the attribute "detail", the data frame of the cells the rule
# reached (`row`, `col`, `.pred`, `center`, `threshold`, `set_aside`: TRUE
# for the cells set aside, FALSE for those of a row left alone by the
# majority rule).
.guard_flags <- function(mat, k, target_range) {
  mat <- as.matrix(mat)
  n <- nrow(mat); m <- ncol(mat)
  flags <- matrix(FALSE, n, m)
  detail <- NULL
  if (!is.null(k)) {
    threshold <- k * target_range
    if (is.finite(threshold) && threshold > 0) {
      for (i in seq_len(n)) {
        x <- mat[i, ]
        ok <- is.finite(x)
        if (sum(ok) < 3L) next
        center <- stats::median(x[ok])
        out <- ok & abs(x - center) > threshold
        if (any(out)) {
          minority <- sum(out) * 2L < sum(ok)
          if (minority) flags[i, out] <- TRUE
          detail <- rbind(detail, data.frame(row = i, col = unname(which(out)), .pred = unname(x[out]),
                                             center = center, threshold = threshold, set_aside = minority))
        }
      }
    }
  }
  attr(flags, "detail") <- detail
  flags
}

# Validate a guard constant: NULL (off) or a single positive number. `name`
# is the argument's name for the message (`guard_k`, the per-date
# plausibility guard; `cv_guard_k`, the cross-validation guard).
.guard_k_spec <- function(guard_k, name = "guard_k") {
  if (is.null(guard_k)) return(NULL)
  if (!is.numeric(guard_k) || length(guard_k) != 1L || !is.finite(guard_k) || guard_k <= 0) {
    what <- if (name == "cv_guard_k") {
      "the multiple of the suite's median cross-validated loss beyond which a model leaves the Ensemble."
    } else {
      "the multiple of the target's range beyond which a model's prediction is set aside."
    }
    stop("`", name, "` must be NULL (no guard) or a single positive number: ", what, call. = FALSE)
  }
  as.numeric(guard_k)
}

# The cross-validation guard (0.0.9.0): which models of the suite leave the
# Ensemble for the whole run because their cross-validated loss (the mean of
# the selected configuration, `mean`) exceeds `k` times the median over the
# suite. `tab` is the table of the weights (`wflow_id`, `mean`, ...). The
# ratio is `mean / median(mean)` for a loss metric; for a concordance metric
# (ccc, rsq: higher is better) the guard does not apply and the ratio is NA.
# The selected model (`best`) is never dropped (its ratio is at most 1 when
# it was selected on this metric). A suite of fewer than three models is
# never touched: the median of two is their mean, no ratio can reach 2.
# Returns a data frame in the order of `tab`: `wflow_id`, `mean`, `ratio`,
# `dropped`, with the attribute "k" (NULL when off).
.cv_guard_table <- function(tab, metric, k, best = NULL) {
  m <- as.numeric(tab$mean)
  concordance <- metric %in% c("ccc", "rsq")
  ratio <- if (concordance || !any(is.finite(m) & m > 0)) rep(NA_real_, length(m)) else m / stats::median(m[is.finite(m)])
  dropped <- rep(FALSE, length(m))
  if (!is.null(k) && length(m) >= 3L) {
    dropped <- is.finite(ratio) & ratio > k
    if (!is.null(best)) dropped[tab$wflow_id == best] <- FALSE
  }
  out <- data.frame(wflow_id = as.character(tab$wflow_id), mean = m, ratio = ratio, dropped = dropped,
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  attr(out, "k") <- k
  out
}

# A logical matrix of `n` rows whose columns are TRUE for the models the
# cross-validation guard dropped (aligned with `dropped`), for `.ensemble_rows()`.
.cv_guard_matrix <- function(dropped, n) {
  matrix(dropped, nrow = n, ncol = length(dropped), byrow = TRUE)
}

# The range (max - min) of the finite values of a vector; 0 when fewer than two.
.target_range <- function(y) {
  y <- y[is.finite(y)]
  if (length(y) < 2L) return(0) else diff(range(y))
}

# The weights of the Ensemble (the body of `weighted_ensemble()`, local to
# `extract_all_results()` until 0.0.9.3): the normalised inverse of each
# model's cross-validated loss (`mean`, the mean of its selected
# configuration over the resamples), or for the concordance metrics `ccc`
# and `rsq` the normalised metric itself. A loss of zero or below (a
# concordance of zero or below) receives no weight; when no model has a
# positive one the weights are equal. In practice the losses of a suite are
# close and so are the weights (`?extract_all_results`, section "Combiner
# and plausibility guard").
.ensemble_weights <- function(mean, metric) {
  if (metric %in% c("ccc", "rsq")) {
    score <- ifelse(mean > 0, mean, 0)
  } else {
    score <- ifelse(mean > 0, 1 / mean, 0)
  }
  s <- sum(score)
  if (s > 0) score / s else rep(1 / length(mean), length(mean))
}
