# Shapley decompositions of the top-ranked models (0.0.9.7).
#
# Until 0.0.9.6 macroNowcast() decomposed the nowcast of the selected model
# only. The selection is often a near-tie (the rank-2 model within one
# standard error of the best), so the
# question "which predictors carry the nowcast" has as many answers as
# there are near-tied models. `shap_models` (default 3) decomposes the
# nowcast of the top-ranked models; `$shap` keeps the selected model's
# decomposition, `$shap_top` carries one per model, the selected model's
# first, in the layout of `$shap`.

# The number of top-ranked models to decompose: a positive integer.
.shap_models_spec <- function(shap_models) {
  if (length(shap_models) != 1L || !is.numeric(shap_models) || is.na(shap_models) || shap_models < 1)
    stop("`shap_models` must be a positive integer, the number of top-ranked models whose nowcast is decomposed.", call. = FALSE)
  as.integer(shap_models)
}

# The ids of the top `n` models by rank, the selected model first: `tab` is
# the data of the ranked table (`wflow_id`, `rank`), `best_id` the selected
# model. Models with no rank (a failed tuning) are left out.
.shap_top_ids <- function(tab, best_id, n) {
  tab <- tab[!is.na(tab$rank), , drop = FALSE]
  ids <- as.character(tab$wflow_id[order(tab$rank)])
  ids <- unique(c(best_id, ids))
  ids[seq_len(min(n, length(ids)))]
}

# The sampling Shapley decomposition (Strumbelj-Kononenko) of one model's
# prediction for `new_row`, in the break_down layout of `$shap`: `fit_model`
# a fitted workflow, `data_fit` the fitted sample (the explainer's data),
# `depvar` the target. Seeded with `seed` for bit-reproducibility.
.shap_decompose <- function(fit_model, data_fit, new_row, depvar, seed, shap_B) {
  expl <- DALEXtra::explain_tidymodels(
    fit_model,
    data = data_fit %>% dplyr::select(-!!rlang::sym(depvar)),
    y = data_fit[, depvar],
    verbose = FALSE)
  set.seed(seed)
  shap <- DALEX::predict_parts(explainer = expl,
                               new_observation = new_row %>% dplyr::select(-!!rlang::sym(depvar)),
                               type = "shap", B = shap_B)
  .shap_as_breakdown(shap)
}

# The "Lagged GDP" row of a differenced target: `level_pred` is the model's
# nowcast in levels, the decomposition's prediction row is on the
# differenced scale; the difference, last quarter's level, is added as a
# row before the prediction row, whose value becomes the level nowcast.
# The same arithmetic as macroNowcast() applied to the selected model since
# 0.0.6.
.shap_lagged_row <- function(shap, level_pred) {
  n <- nrow(shap)
  pred_diff <- shap$contribution[n]
  cum_contribution <- sum(shap$contribution[seq_len(n - 1L)])
  lagged <- level_pred - pred_diff
  shap$contribution[n] <- level_pred
  shap$cumulative[n]   <- level_pred
  dplyr::add_row(shap, variable = paste("Lagged GDP = ", round(lagged, 3)), contribution = lagged,
                 variable_name = "Lagged GDP", variable_value = as.character(lagged),
                 cumulative = cum_contribution + lagged, sign = "1", position = 0, label = "workflow",
                 .before = n)
}

# The full-sample fit of one model of the suite, as extract_all_results()
# makes it for the table: the best configuration of `id` by `metric`,
# refitted on `data_fit` under `seed`.
.model_full_fit <- function(grid_results, id, metric, data_fit, seed) {
  params <- grid_results %>%
    workflowsets::extract_workflow_set_result(id = id) %>%
    tune::select_best(metric = metric)
  set.seed(seed)
  grid_results %>%
    workflowsets::extract_workflow(id) %>%
    tune::finalize_workflow(params) %>%
    parsnip::fit(data_fit)
}

# One row per model attempted: the record of the decompositions in
# `$diagnostics$shap_models`.
.empty_shap_record <- function() {
  data.frame(wflow_id = character(0), rank = integer(0), decomposed = logical(0),
             message = character(0), stringsAsFactors = FALSE)
}

# The decompositions of the top-ranked models beyond the selected one.
# `ids` the ids in rank order (the selected model first, already
# decomposed as `shap_best`); `fits` a named list of fitted workflows to
# reuse (the table's full-sample fits), models not in it are refitted;
# `level_preds` a named numeric vector of the models' level nowcasts at the
# decomposed date for the "Lagged GDP" row of a differenced target, and
# `lag_level` the observed level of the previous quarter, used for a model
# `level_preds` lacks (one nowcast row without the table). Each model's
# failure is caught and recorded: the selected model's decomposition is
# never at stake here.
.shap_top_models <- function(ids, shap_best, grid_results, metric, data_fit, new_row, depvar,
                             seed, shap_B, fits = list(), nonstat_depvar = 0L, level_preds = NULL,
                             ranks = NULL, lag_level = NA_real_) {
  out <- stats::setNames(vector("list", length(ids)), ids)
  rec <- .empty_shap_record()
  for (id in ids) {
    rank_id <- if (!is.null(ranks) && id %in% names(ranks)) as.integer(ranks[[id]]) else NA_integer_
    if (identical(id, ids[1L])) {
      out[[id]] <- shap_best
      rec <- rbind(rec, data.frame(wflow_id = id, rank = rank_id, decomposed = TRUE, message = "",
                                   stringsAsFactors = FALSE))
      next
    }
    res <- tryCatch({
      fit_id <- if (!is.null(fits[[id]])) fits[[id]] else
        .model_full_fit(grid_results, id, metric, data_fit, seed)
      shap_id <- .shap_decompose(fit_id, data_fit, new_row, depvar, seed, shap_B)
      msg <- ""
      if (nonstat_depvar == 1) {
        lp <- if (!is.null(level_preds) && id %in% names(level_preds)) level_preds[[id]] else NA_real_
        if (!is.finite(lp) && is.finite(lag_level)) lp <- shap_id$contribution[nrow(shap_id)] + lag_level
        if (is.finite(lp)) shap_id <- .shap_lagged_row(shap_id, lp)
        else msg <- "no level nowcast for the model: the decomposition is on the differenced scale, without the \"Lagged GDP\" row"
      }
      list(shap = shap_id, message = msg)
    }, error = function(e) list(shap = NULL, message = conditionMessage(e)))
    out[[id]] <- res$shap
    rec <- rbind(rec, data.frame(wflow_id = id, rank = rank_id, decomposed = !is.null(res$shap),
                                 message = res$message, stringsAsFactors = FALSE))
  }
  out <- out[!vapply(out, is.null, logical(1))]
  rownames(rec) <- NULL
  attr(out, "record") <- rec
  out
}

# The decompositions of `shap_top` as one long table for the outputs: one
# row per model and row of the decomposition (`model`, `variable`,
# `contribution`), the intercept, the total and the date row left out, the
# models in the order of `shap_top` (the selected model first).
.shap_top_table <- function(shap_top) {
  if (!is.list(shap_top) || length(shap_top) == 0L) return(NULL)
  rows <- lapply(names(shap_top), function(id) {
    d <- as.data.frame(shap_top[[id]])
    d <- d[!d$variable_name %in% c("intercept", "", "date"), c("variable_name", "contribution"), drop = FALSE]
    data.frame(model = id, variable = d$variable_name, contribution = d$contribution,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# The bars of the top-models chart: `tab` the long table of
# .shap_top_table() without the "Lagged GDP" rows; the `top_k` predictors
# with the largest contribution in absolute value in any model are drawn,
# the rest summed per model into one "Other (n predictors)" bar; `labels`
# as in .display_labels(). Predictors with a zero contribution in every
# model are dropped before the count. One row per model and bar.
.shap_top_bars <- function(tab, top_k = 10L, labels = NULL) {
  tab <- as.data.frame(tab)[, c("model", "variable", "contribution"), drop = FALSE]
  models <- unique(tab$model)
  keep_var <- tapply(abs(tab$contribution), tab$variable, max)
  keep_var <- names(keep_var)[is.finite(keep_var) & keep_var > 0]
  tab <- tab[tab$variable %in% keep_var, , drop = FALSE]
  if (nrow(tab) == 0L) {
    return(data.frame(model = character(0), variable = character(0), label = character(0),
                      contribution = numeric(0), other = logical(0), stringsAsFactors = FALSE))
  }
  size <- sort(tapply(abs(tab$contribution), tab$variable, max), decreasing = TRUE)
  vars <- names(size)
  other <- character(0)
  if (!is.null(top_k) && is.finite(top_k) && length(vars) > top_k + 1L) {
    other <- vars[-seq_len(top_k)]
    vars  <- vars[seq_len(top_k)]
  }
  rows <- expand.grid(model = models, variable = vars, stringsAsFactors = FALSE)
  rows$contribution <- vapply(seq_len(nrow(rows)), function(i) {
    v <- tab$contribution[tab$model == rows$model[i] & tab$variable == rows$variable[i]]
    if (length(v)) sum(v) else 0
  }, numeric(1))
  lab <- .display_labels(vars, labels)                   # once per variable: the rows repeat them by model
  rows$label <- unname(lab[rows$variable])
  rows$other <- FALSE
  if (length(other)) {
    oth <- data.frame(model = models, variable = "Other", stringsAsFactors = FALSE)
    oth$contribution <- vapply(models, function(m) sum(tab$contribution[tab$model == m & tab$variable %in% other]), numeric(1))
    oth$label <- paste0("Other (", length(other), " predictors)")
    oth$other <- TRUE
    rows <- rbind(rows, oth[, names(rows)])
  }
  rownames(rows) <- NULL
  rows
}
