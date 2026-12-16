#' Compact tuning object: extract, save, load
#'
#' A *tuning spec* is the small part of a `macroNowcast()` tuning run that a
#' later refresh (`macroNowcast(tuning = FALSE, grid_results = spec)`) and
#' the interval calibration actually read: per model the cross-validation
#' metrics table, the `tune::select_best()` configuration, the top-K
#' configuration ids and the unfitted workflow, plus the settings of the
#' tuning run (target and predictor names, model list, metric, CV plan, seed,
#' grid size, differencing decisions, sample window) and the package versions
#' that produced it. It weighs kilobytes to a few megabytes where the full
#' `all_results` workflow set weighs hundreds of megabytes, because the
#' resampling splits, the per-resample predictions and the data copies are
#' left out.
#'
#' `macroNowcast()` returns the spec of every run in `$tuning_spec`.
#' `extract_tuning()` builds one from an existing fit or from a bare
#' `all_results` workflow set (fits saved by earlier package versions).
#' `save_tuning()` / `load_tuning()` write and read it with the format and
#' version stamps checked.
#'
#' @section Format stability:
#' The spec carries `format_version` (currently `2`). Later package versions
#' may **add** fields to the spec but never rename or remove one, so a spec
#' saved today stays readable: `load_tuning()` upgrades an older format in
#' place when a conversion exists and stops with the reason when it does not
#' (including a spec written by a newer package than the one reading it).
#' A refresh from the spec reproduces the refresh from the full `all_results`
#' object exactly: the same `select_best()` rows and the same unfitted
#' workflows enter the same `fit_resamples()` calls.
#'
#' @param x A `macroNowcast()` return value, an `all_results` workflow set
#'   (class `workflow_set`, as stored in `$all_results`), or an existing spec
#'   (returned unchanged).
#' @param metric_select Metric used to select the configuration of each model.
#'   Taken from the fit when `x` is a `macroNowcast()` return value; required
#'   when `x` is a bare workflow set.
#' @param top_k Number of best configurations per model whose ids are recorded
#'   (the pseudo-population of the multiplicative calibration). Defaults to
#'   `10`, the `macroNowcast()` default.
#' @param spec A tuning spec, as returned by `extract_tuning()` or in
#'   `macroNowcast()$tuning_spec`.
#' @param file Path of the `.rds` file to write or read.
#' @param ... Passed on to `saveRDS()` (`save_tuning`) or ignored (`print`).
#'
#' @return `extract_tuning()` returns an object of class `imfnow_tuning_spec`:
#'   a list with `format_version`, `imfnow_version`, `r_version`,
#'   `tidymodels_versions` (named character vector of the installed
#'   versions of the tidymodels packages and, since 0.0.9.9, of the model
#'   engines, `dfms`, `forecast`, `glmnet`, `plsmod`, `mixOmics`, `rangerts`,
#'   `xgboost`, `dbarts`, `Cubist`, `kernlab`, `kknn`, `rpart` and `nnet`;
#'   `NA` for one not installed), `created`, `target`,
#'   `predictors` (names before lagging, in the order they entered the
#'   model), `formula`, `lags_y`, `lags_x`, `metric_select`, `cv_param`,
#'   `seed`, `grid_levels`, `top_k`, `na_handling`, `differencing` (the
#'   `$differencing` table of the fit, `NULL` when unknown), `sample`
#'   (`start`, `end`, `n` of the training rows after differencing and lags;
#'   `data_start`, `data_end`, `n_obs`: window of the input data and its rows
#'   with an observed target, the references of [check_tuning()]),
#'   `best_model`, and `models`:
#'   a list named by workflow id, each element holding `metrics`
#'   (`tune::collect_metrics()` of the tuning results, every metric and
#'   configuration), `best` (the `tune::select_best()` row), `top_k`
#'   (configuration ids ranked on `metric_select`) and `workflow` (the
#'   unfitted workflow). `save_tuning()` returns `file` invisibly;
#'   `load_tuning()` returns the spec.
#'
#' @examples
#' \dontrun{
#' fit  <- macroNowcast(gdp ~ ., data = uga, models_list = .default_models)
#' spec <- fit$tuning_spec            # or extract_tuning(fit)
#' save_tuning(spec, "uga_tuning.rds")
#'
#' # Next quarter: refresh on the new vintage without re-tuning
#' spec <- load_tuning("uga_tuning.rds")
#' fit2 <- macroNowcast(gdp ~ ., data = uga_new, tuning = FALSE,
#'                      grid_results = spec)
#' }
#' @name tuning_spec
NULL

# Format version written by this package version. Bump only when a field is
# added; add the conversion from the previous version to
# .upgrade_tuning_spec() at the same time.
#   1: pre-release format (converted on load).
#   2: `sample` gains `data_start`, `data_end`, `n_obs` (window of the input
#      data, before differencing and lags, and its observed-target rows), the
#      references of check_tuning()'s sample checks.
.tuning_spec_format_version <- 2L

# Packages whose versions are stamped on the spec (the ones whose objects or
# behaviour the stored workflows and metrics depend on): the tidymodels
# packages and, since 0.0.9.5, the model engines. A refresh on another
# machine then says which engine changed when a model's record moves (with
# dfms 1.0.0 on one machine and 0.3.0 on another, IMFNow 0.0.7.2 gave the
# Kalman nowcast on one and the factor forecast on the other).
.tuning_spec_version_pkgs <- c("tune", "workflows", "workflowsets", "recipes",
                               "parsnip", "dials", "rsample", "hardhat",
                               "yardstick", "modeltime",
                               "dfms", "forecast", "glmnet", "plsmod", "mixOmics",
                               "rangerts", "xgboost", "dbarts", "Cubist", "kernlab",
                               "kknn", "rpart", "nnet")

.is_tuning_spec <- function(x) inherits(x, "imfnow_tuning_spec")

#' @rdname tuning_spec
#' @export
extract_tuning <- function(x, metric_select = NULL, top_k = 10L) {

  if (.is_tuning_spec(x)) return(x)

  if (inherits(x, "workflow_set")) {
    if (is.null(metric_select)) {
      stop("`metric_select` is required when `x` is a bare workflow set ",
           "(it is read from the fit when `x` is a macroNowcast() return value).")
    }
    meta <- .tuning_meta_from_workflow_set(x)
    return(.build_tuning_spec(
      ws = x, metric_select = metric_select, top_k = top_k,
      target = meta$target, predictors = meta$predictors,
      formula = meta$formula, lags_y = NA_integer_, lags_x = NA_integer_,
      cv_param = NULL, seed = NA_integer_, grid_levels = NULL,
      na_handling = NA_character_, differencing = NULL,
      sample = meta$sample, best_model = NULL))
  }

  if (is.list(x) && inherits(x$all_results, "workflow_set")) {
    if (is.null(metric_select)) metric_select <- x$metric
    if (is.null(metric_select)) {
      stop("`x$metric` is missing; pass `metric_select` explicitly.")
    }
    data_fit <- if (!is.null(x$data_nowcast)) stats::na.omit(x$data_nowcast) else NULL
    meta <- .tuning_meta_from_workflow_set(x$all_results)
    target <- if (!is.null(x$formula_nowcast)) as.character(x$formula_nowcast)[[2]] else meta$target
    predictors <- if (!is.null(x$data_nowcast)) {
      .base_predictors(setdiff(names(x$data_nowcast), c(target, "date")), target)
    } else meta$predictors
    sample <- if (!is.null(data_fit) && "date" %in% names(data_fit)) {
      list(start = min(data_fit$date), end = max(data_fit$date), n = nrow(data_fit))
    } else meta$sample
    d_orig <- x$data_nowcast_orig
    if (is.data.frame(d_orig) && "date" %in% names(d_orig) && target %in% names(d_orig)) {
      sample$data_start <- min(d_orig$date)
      sample$data_end   <- max(d_orig$date)
      sample$n_obs      <- sum(!is.na(d_orig[[target]]))
    }
    return(.build_tuning_spec(
      ws = x$all_results, metric_select = metric_select, top_k = top_k,
      target = target, predictors = predictors,
      formula = if (!is.null(x$formula_nowcast)) x$formula_nowcast else meta$formula,
      lags_y = if (is.null(x$lags_y)) NA_integer_ else as.integer(x$lags_y),
      lags_x = if (is.null(x$lags_x)) NA_integer_ else as.integer(x$lags_x),
      cv_param = x$cv_param,
      seed = if (is.null(x$seed)) NA_integer_ else x$seed,
      grid_levels = NULL,
      na_handling = if (is.null(x$na_handling)) NA_character_ else x$na_handling,
      differencing = x$differencing,
      sample = sample, best_model = x$best_model_name))
  }

  stop("`x` must be a macroNowcast() return value, its `all_results` workflow set, ",
       "or a tuning spec.")
}

# The selector quosures of recipe steps (`terms`, `impute_with`) keep the
# environment they were written in. Inside macroNowcast() that would be its
# frame (resamples, data, tuning results), and one stored workflow would
# serialise to gigabytes. Point them at the global
# environment instead: the selectors are namespaced calls
# (recipes::all_predictors()) or column names resolved in the data mask, so
# they evaluate the same, and the stored recipe is replaced by one built on
# the refresh data anyway.
.detach_quosures <- function(x, env = globalenv()) {
  if (rlang::is_quosure(x)) return(rlang::quo_set_env(x, env))
  if (is.list(x) && !is.data.frame(x) && !is.environment(x)) {
    x[] <- lapply(x, .detach_quosures, env = env)
  }
  x
}

.detach_workflow_env <- function(wf) {
  rec <- tryCatch(workflows::extract_preprocessor(wf), error = function(e) NULL)
  if (!inherits(rec, "recipe")) return(wf)
  rec$steps <- .detach_quosures(rec$steps)
  workflows::update_recipe(wf, rec)
}

# Lag columns created by macroNowcast() are named l<k><variable>; the spec
# records the base predictor names only.
.base_predictors <- function(vars, target) {
  pat <- paste0("^l[0-9]+(", paste(gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", c(target, vars)), collapse = "|"), ")$")
  vars[!grepl(pat, vars)]
}

# Target, predictors, formula and sample window read from the first workflow
# of a workflow set (its recipe records the roles and keeps the training
# template).
.tuning_meta_from_workflow_set <- function(ws) {
  out <- list(target = NA_character_, predictors = character(0), formula = NULL,
              sample = list(start = as.Date(NA), end = as.Date(NA), n = NA_integer_))
  wf <- tryCatch(workflowsets::extract_workflow(ws, ws$wflow_id[1]), error = function(e) NULL)
  if (is.null(wf)) return(out)
  rec <- tryCatch(workflows::extract_preprocessor(wf), error = function(e) NULL)
  if (!inherits(rec, "recipe")) return(out)
  vi <- rec$var_info
  out$target <- vi$variable[vi$role == "outcome"][1]
  preds <- setdiff(vi$variable[vi$role %in% c("predictor")], "date")
  out$predictors <- .base_predictors(preds, out$target)
  out$formula <- stats::as.formula(paste(out$target, "~ ."))
  tmpl <- rec$template
  if (is.data.frame(tmpl) && "date" %in% names(tmpl) && nrow(tmpl) > 0) {
    out$sample <- list(start = min(tmpl$date), end = max(tmpl$date), n = nrow(tmpl))
  }
  out
}

# Rank the configurations of one model's metrics table on `metric`, best
# first (the same ordering tune::show_best() applies).
.rank_configs <- function(metrics, metric) {
  res <- metrics[metrics$.metric == metric & !is.na(metrics$mean), , drop = FALSE]
  if (nrow(res) == 0) return(res)
  if (metric %in% c("ccc", "rsq")) res[order(-res$mean), , drop = FALSE] else res[order(res$mean), , drop = FALSE]
}

# The parameter row of the best configuration, derived from the stored
# metrics table (used when a refresh selects on a different metric than the
# one the spec was built with; otherwise the stored `best` row is used).
.best_from_metrics <- function(metrics, metric) {
  ranked <- .rank_configs(metrics, metric)
  if (nrow(ranked) == 0) return(NULL)
  drop <- intersect(c(".metric", ".estimator", "mean", "n", "std_err"), names(ranked))
  tibble::as_tibble(ranked[1, setdiff(names(ranked), drop), drop = FALSE])
}

.build_tuning_spec <- function(ws, metric_select, top_k, target, predictors, formula,
                               lags_y, lags_x, cv_param, seed, grid_levels,
                               na_handling, differencing, sample, best_model) {

  top_k <- as.integer(top_k)
  models <- list()
  skipped <- character(0)
  for (id in ws$wflow_id) {
    res <- tryCatch(workflowsets::extract_workflow_set_result(ws, id), error = function(e) NULL)
    best <- tryCatch(tune::select_best(res, metric = metric_select), error = function(e) NULL)
    wf <- tryCatch(workflowsets::extract_workflow(ws, id), error = function(e) NULL)
    metrics <- tryCatch(tune::collect_metrics(res), error = function(e) NULL)
    if (is.null(best) || is.null(wf) || is.null(metrics)) {
      skipped <- c(skipped, id)
      next
    }
    ranked <- .rank_configs(metrics, metric_select)
    models[[id]] <- list(
      metrics  = metrics,
      best     = best,
      top_k    = utils::head(ranked$.config, top_k),
      workflow = .detach_workflow_env(wf)
    )
  }
  if (length(skipped) > 0) {
    warning("No usable tuning result for: ", paste(skipped, collapse = ", "),
            ". Left out of the tuning spec (a refresh skips them too).")
  }
  if (length(models) == 0) stop("No model with a usable tuning result in `all_results`.")

  if (is.null(grid_levels)) {
    grid_levels <- max(vapply(models, function(m) length(unique(m$metrics$.config)), integer(1)))
  }
  sample <- .complete_sample(sample)
  versions <- vapply(.tuning_spec_version_pkgs, function(p) {
    tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  }, character(1))

  structure(list(
    format_version      = .tuning_spec_format_version,
    imfnow_version      = as.character(utils::packageVersion("IMFNow")),
    r_version           = R.version.string,
    tidymodels_versions = versions,
    created             = Sys.time(),
    target              = target,
    predictors          = predictors,
    formula             = if (inherits(formula, "formula")) paste(deparse(formula), collapse = " ") else formula,
    lags_y              = lags_y,
    lags_x              = lags_x,
    metric_select       = metric_select,
    cv_param            = cv_param,
    seed                = seed,
    grid_levels         = as.integer(grid_levels),
    top_k               = top_k,
    na_handling         = na_handling,
    differencing        = differencing,
    sample              = sample,
    best_model          = best_model,
    models              = models
  ), class = "imfnow_tuning_spec")
}

# `sample` with every field of the current format (unknown ones NA).
.complete_sample <- function(sample) {
  if (is.null(sample)) sample <- list()
  for (f in c("start", "end", "data_start", "data_end")) if (is.null(sample[[f]])) sample[[f]] <- as.Date(NA)
  for (f in c("n", "n_obs")) if (is.null(sample[[f]])) sample[[f]] <- NA_integer_
  sample[c("start", "end", "n", "data_start", "data_end", "n_obs")]
}

# The fields every spec must carry (the refresh reads these).
.tuning_spec_required <- c("format_version", "imfnow_version", "target", "predictors",
                           "metric_select", "models")

.validate_tuning_spec <- function(spec) {
  if (!.is_tuning_spec(spec)) {
    stop("Not a tuning spec: expected an object of class `imfnow_tuning_spec` ",
         "(from `extract_tuning()` or `macroNowcast()$tuning_spec`).")
  }
  fv <- spec$format_version
  if (is.null(fv) || !is.numeric(fv) || length(fv) != 1L || is.na(fv)) {
    stop("The tuning spec has no valid `format_version`; it cannot be read.")
  }
  if (fv > .tuning_spec_format_version) {
    stop("The tuning spec has format version ", fv, " but this IMFNow (",
         utils::packageVersion("IMFNow"), ") reads up to version ",
         .tuning_spec_format_version, ". Update IMFNow to read it.")
  }
  missing_fields <- setdiff(.tuning_spec_required, names(spec))
  if (length(missing_fields) > 0) {
    stop("The tuning spec is missing required field(s): ",
         paste(missing_fields, collapse = ", "), ".")
  }
  if (!is.list(spec$models) || length(spec$models) == 0 || is.null(names(spec$models))) {
    stop("The tuning spec holds no models.")
  }
  for (id in names(spec$models)) {
    m <- spec$models[[id]]
    if (!is.data.frame(m$best) || !inherits(m$workflow, "workflow") || !is.data.frame(m$metrics)) {
      stop("Model `", id, "` in the tuning spec lacks `best`, `workflow` or `metrics`.")
    }
  }
  invisible(spec)
}

# Convert a spec of an older format to the current one. Format 1 is the
# first format, so there is nothing to convert yet; each later bump adds its
# step here (add fields with their defaults, never rename or remove one).
.upgrade_tuning_spec <- function(spec) {
  fv <- spec$format_version
  if (fv == .tuning_spec_format_version) return(spec)
  if (fv < 1L) {
    stop("The tuning spec has format version ", fv, ", which no IMFNow version wrote; ",
         "it cannot be converted.")
  }
  if (fv == 1L) {
    # 1 -> 2: the input-data window; unknown for a format-1 spec
    spec$sample <- .complete_sample(spec$sample)
    fv <- 2L
  }
  spec$format_version <- fv
  spec
}

#' @rdname tuning_spec
#' @export
save_tuning <- function(spec, file, ...) {
  .validate_tuning_spec(spec)
  saveRDS(spec, file = file, ...)
  invisible(file)
}

#' @rdname tuning_spec
#' @export
load_tuning <- function(file) {
  spec <- readRDS(file)
  if (!.is_tuning_spec(spec)) {
    stop("`", file, "` does not hold a tuning spec saved by `save_tuning()`.")
  }
  fv <- spec$format_version
  if (is.null(fv) || !is.numeric(fv) || length(fv) != 1L || is.na(fv)) {
    stop("`", file, "` holds a tuning spec without a valid `format_version`; it cannot be read.")
  }
  if (fv > .tuning_spec_format_version) {
    stop("`", file, "` was written with tuning spec format ", fv, " by IMFNow ",
         if (is.null(spec$imfnow_version)) "(unknown version)" else spec$imfnow_version,
         "; this IMFNow (", utils::packageVersion("IMFNow"), ") reads up to format ",
         .tuning_spec_format_version, ". Update IMFNow to read it.")
  }
  if (fv < .tuning_spec_format_version) spec <- .upgrade_tuning_spec(spec)
  .validate_tuning_spec(spec)
  spec
}

#' @rdname tuning_spec
#' @export
print.imfnow_tuning_spec <- function(x, ...) {
  fmt_date <- function(d) if (is.null(d) || is.na(d)) "?" else format(d)
  cat("IMFNow tuning spec (format ", x$format_version, ", IMFNow ", x$imfnow_version,
      ", created ", format(x$created, "%Y-%m-%d"), ")\n", sep = "")
  cat("  target:     ", x$target, "\n", sep = "")
  cat("  predictors: ", length(x$predictors), " (", paste(utils::head(x$predictors, 6), collapse = ", "),
      if (length(x$predictors) > 6) ", ..." else "", ")\n", sep = "")
  cat("  sample:     ", fmt_date(x$sample$start), " to ", fmt_date(x$sample$end),
      " (", x$sample$n, " training rows)\n", sep = "")
  cat("  models:     ", paste(sub("^normalized_", "", names(x$models)), collapse = ", "), "\n", sep = "")
  cat("  selection:  ", x$metric_select, "; grid ", x$grid_levels, "; CV reps ",
      if (is.null(x$cv_param$reps)) "?" else x$cv_param$reps, "; seed ", x$seed,
      "; top_k ", x$top_k, "\n", sep = "")
  if (!is.null(x$best_model)) cat("  best model: ", sub("^normalized_", "", x$best_model), "\n", sep = "")
  if (is.data.frame(x$differencing)) {
    d <- x$differencing$variable[as.logical(x$differencing$differenced)]
    cat("  differenced:", if (length(d) == 0) " none" else paste0(" ", paste(d, collapse = ", ")), "\n", sep = "")
  }
  invisible(x)
}
