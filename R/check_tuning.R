#' Check a tuning spec against the data it is to be refreshed on
#'
#' A stored tuning (see [tuning_spec]) is valid for a refresh only if the new
#' data carry the same target and the same predictor set, and the same
#' models are requested: a vintage can drop or add a predictor per country,
#' and a configuration tuned on one predictor set is not the tuned
#' configuration of another. `check_tuning()` runs these checks and returns
#' their table; `macroNowcast(tuning = FALSE)` runs the same checks and stops
#' on a hard failure with a condition of class `imfnow_tuning_incompatible`
#' (carrying the table in its `checks` field and the failed rows' details in
#' `reasons`), and warns on the soft ones.
#'
#' Hard checks (`status = "fail"`): format version readable; target present
#' in the data; predictor set identical (missing and extra names are
#' listed); every model of `models_list`, when one is given, has a tuned
#' configuration in the spec (a subset of the tuned models is fine: the
#' refresh then uses the requested models only).
#' Soft checks (`status = "warn"`): the data start at a different date than
#' the tuning data or hold fewer observed-target rows; the last observed
#' target is more than `max_age_quarters` quarters after the end of the
#' tuning sample (the tuning is stale); the installed tidymodels or model
#' engine packages differ from those that produced the spec (the engines are
#' stamped since 0.0.9.9: a `dfms` 0.3.0 against 1.0.0 difference can move
#' the DFM's record between two installations; a spec written by an earlier
#' version carries the tidymodels packages only); the predictor columns come in a
#' different order (harmless, reported for information). Checks whose
#' reference the spec does not carry (a spec built from a bare workflow set
#' has no sample window) are reported as `"skipped"`.
#'
#' @param spec A tuning spec (`macroNowcast()$tuning_spec`, [extract_tuning()]
#'   or [load_tuning()]).
#' @param data The data frame the spec is to be refreshed on: the `data`
#'   argument of the `macroNowcast()` call (one `Date` column, the target and
#'   the predictors).
#' @param models_list The `models_list` of the refresh call, or `NULL` to skip
#'   the model-list check.
#' @param target Name of the target variable; by default the spec's.
#' @param max_age_quarters Number of quarters between the end of the tuning
#'   sample and the last observed target beyond which the tuning counts as
#'   stale. Defaults to `8`.
#'
#' @return A data frame with one row per check: `check` (name), `status`
#'   (`"ok"`, `"warn"`, `"fail"` or `"skipped"`) and `detail` (what was
#'   compared, with the offending names). The attribute `"compatible"` is
#'   `TRUE` when no row failed.
#'
#' @examples
#' \dontrun{
#' spec <- load_tuning("uga_tuning.rds")
#' check_tuning(spec, uga_new, models_list = .default_models)
#' }
#' @export
check_tuning <- function(spec, data, models_list = NULL, target = NULL,
                         max_age_quarters = 8L) {

  .validate_tuning_spec(spec)
  data <- as.data.frame(data)
  if (is.null(target)) target <- spec$target

  rows <- list()
  add <- function(check, status, detail) {
    rows[[length(rows) + 1L]] <<- data.frame(check = check, status = status, detail = detail,
                                             stringsAsFactors = FALSE)
  }

  # --- format -----------------------------------------------------------------
  add("format_version", "ok",
      paste0("spec format ", spec$format_version, " written by IMFNow ", spec$imfnow_version,
             "; reading with IMFNow ", utils::packageVersion("IMFNow")))

  # --- target -----------------------------------------------------------------
  if (!identical(target, spec$target)) {
    add("target", "fail", paste0("spec was tuned on `", spec$target, "`, refresh asks for `", target, "`"))
  } else if (!target %in% names(data)) {
    add("target", "fail", paste0("target `", target, "` is not a column of the data"))
  } else {
    add("target", "ok", paste0("`", target, "` present"))
  }

  # --- predictors -------------------------------------------------------------
  date_cols  <- names(data)[vapply(data, inherits, logical(1), "Date")]
  data_preds <- setdiff(names(data), c(target, date_cols))
  missing_p  <- setdiff(spec$predictors, data_preds)
  extra_p    <- setdiff(data_preds, spec$predictors)
  if (length(missing_p) > 0 || length(extra_p) > 0) {
    add("predictors", "fail",
        paste0(if (length(missing_p) > 0) paste0("missing from the data: ", paste(missing_p, collapse = ", ")),
               if (length(missing_p) > 0 && length(extra_p) > 0) "; ",
               if (length(extra_p) > 0) paste0("not in the tuning: ", paste(extra_p, collapse = ", "))))
  } else {
    add("predictors", "ok", paste0(length(spec$predictors), " predictors, same set"))
    if (!identical(data_preds, spec$predictors)) {
      add("predictor_order", "warn", "same predictors in a different column order")
    } else {
      add("predictor_order", "ok", "same column order")
    }
  }

  # --- models -----------------------------------------------------------------
  if (is.null(models_list)) {
    add("models", "skipped", "no `models_list` given")
  } else {
    asked <- names(models_list)
    asked_ids <- ifelse(grepl("^normalized_", asked), asked, paste0("normalized_", asked))
    have_ids  <- names(spec$models)
    not_tuned <- setdiff(asked_ids, have_ids)
    not_asked <- setdiff(have_ids, asked_ids)
    if (length(not_tuned) > 0) {
      # a model without a tuned configuration cannot be refreshed
      add("models", "fail", paste0("requested but not in the tuning: ",
                                   paste(sub("^normalized_", "", not_tuned), collapse = ", ")))
    } else if (length(not_asked) > 0) {
      # a subset of the tuned models: the refresh uses the requested ones only
      add("models", "ok", paste0(length(asked_ids), " of the ", length(have_ids), " tuned models requested; not used: ",
                                 paste(sub("^normalized_", "", not_asked), collapse = ", ")))
    } else {
      add("models", "ok", paste0(length(have_ids), " models, same list"))
    }
  }

  # --- sample window and age --------------------------------------------------
  obs_dates <- if (target %in% names(data) && length(date_cols) > 0) {
    data[[date_cols[1]]][!is.na(data[[target]])]
  } else as.Date(character(0))
  ref_start <- spec$sample$data_start
  ref_end   <- spec$sample$end
  ref_n     <- spec$sample$n_obs
  if (length(obs_dates) == 0 || is.null(ref_start) || is.na(ref_start)) {
    add("sample_start", "skipped", "tuning sample window unknown or no observed target")
    add("sample_length", "skipped", "tuning sample window unknown or no observed target")
    add("age", "skipped", "tuning sample window unknown or no observed target")
  } else {
    new_start <- min(data[[date_cols[1]]])
    if (new_start != ref_start) {
      add("sample_start", "warn", paste0("training sample starts ", format(new_start),
                                         ", tuning sample started ", format(ref_start)))
    } else {
      add("sample_start", "ok", paste0("starts ", format(new_start)))
    }
    n_new <- length(obs_dates)
    if (!is.null(ref_n) && !is.na(ref_n) && n_new < ref_n) {
      add("sample_length", "warn", paste0(n_new, " observed target rows, tuning used ", ref_n))
    } else {
      add("sample_length", "ok", paste0(n_new, " observed target rows (tuning: ", ref_n, ")"))
    }
    quarters_ahead <- .quarters_between(ref_end, max(obs_dates))
    if (quarters_ahead > max_age_quarters) {
      add("age", "warn", paste0("last observed target is ", quarters_ahead,
                                " quarters after the tuning sample (limit ", max_age_quarters, ")"))
    } else {
      add("age", "ok", paste0(quarters_ahead, " quarter(s) after the tuning sample"))
    }
  }

  # --- package versions -------------------------------------------------------
  ref_v <- spec$tidymodels_versions
  if (is.null(ref_v) || length(ref_v) == 0) {
    add("package_versions", "skipped", "spec carries no package versions")
  } else {
    now_v <- vapply(names(ref_v), function(p) {
      tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
    }, character(1))
    diff <- names(ref_v)[!is.na(ref_v) & !is.na(now_v) & ref_v != now_v]
    if (length(diff) > 0) {
      add("package_versions", "warn",
          paste0(paste0(diff, " ", ref_v[diff], " -> ", now_v[diff]), collapse = ", "))
    } else {
      add("package_versions", "ok", "same tidymodels and engine package versions")
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "compatible") <- !any(out$status == "fail")
  out
}

# Whole quarters from `from` to `to` (dates on any day of the quarter).
.quarters_between <- function(from, to) {
  from <- as.POSIXlt(as.Date(from)); to <- as.POSIXlt(as.Date(to))
  (to$year - from$year) * 4L + (to$mon %/% 3L - from$mon %/% 3L)
}

# Run check_tuning() for a refresh: stop with a classed condition on a hard
# failure, warn once on the soft ones, return the table invisibly.
.enforce_tuning_check <- function(spec, data, models_list, target, max_age_quarters = 8L) {
  checks <- check_tuning(spec, data, models_list = models_list, target = target,
                         max_age_quarters = max_age_quarters)
  failed <- checks[checks$status == "fail", , drop = FALSE]
  if (nrow(failed) > 0) {
    reasons <- stats::setNames(failed$detail, failed$check)
    rlang::abort(
      c("The tuning spec is not compatible with the data it is to be refreshed on.",
        stats::setNames(paste0(failed$check, ": ", failed$detail), rep("x", nrow(failed))),
        i = "Re-tune on this data, or pass data with the tuning's target and predictor set."),
      class = "imfnow_tuning_incompatible", checks = checks, reasons = reasons)
  }
  warned <- checks[checks$status == "warn", , drop = FALSE]
  if (nrow(warned) > 0) {
    warning("Tuning spec check: ", paste0(warned$check, ": ", warned$detail, collapse = "; "),
            call. = FALSE)
  }
  invisible(checks)
}
