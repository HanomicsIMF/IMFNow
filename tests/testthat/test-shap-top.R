# =============================================================================
# The Shapley decompositions of the top-ranked models (0.0.9.8): the
# helpers of R/shap_top.R, the `shap_models` argument and the
# `shap_top` element of macroNowcast(), the table, chart and file of
# outputNowcast().
# =============================================================================

bd <- function(vars, contrib, intercept = 1, lagged = NULL) {
  # a break-down table in the layout of .shap_as_breakdown()
  pred <- intercept + sum(contrib)
  d <- data.frame(variable = c("intercept", vars, "prediction"), contribution = c(intercept, contrib, pred),
                  variable_name = c("intercept", vars, ""), variable_value = "", cumulative = NA_real_,
                  sign = "1", position = 0, label = "workflow", stringsAsFactors = FALSE)
  if (!is.null(lagged)) d <- .shap_lagged_row(d, pred + lagged)
  d
}

test_that(".shap_models_spec() and .shap_top_ids() validate and rank", {
  expect_identical(.shap_models_spec(3), 3L); expect_identical(.shap_models_spec(1L), 1L)
  expect_error(.shap_models_spec(0), "`shap_models` must be"); expect_error(.shap_models_spec("a"), "`shap_models` must be")
  expect_error(.shap_models_spec(c(1, 2)), "`shap_models` must be")
  tab <- data.frame(wflow_id = c("normalized_PLS", "normalized_Elast", "normalized_XGboost", "normalized_RF"),
                    rank = c(3, 1, 2, NA), stringsAsFactors = FALSE)
  expect_identical(.shap_top_ids(tab, "normalized_Elast", 3L), c("normalized_Elast", "normalized_XGboost", "normalized_PLS"))
  expect_identical(.shap_top_ids(tab, "normalized_Elast", 1L), "normalized_Elast")
  expect_identical(.shap_top_ids(tab, "normalized_Elast", 10L), c("normalized_Elast", "normalized_XGboost", "normalized_PLS"))
  # the selected model comes first whatever its rank (a tie broken elsewhere)
  expect_identical(.shap_top_ids(tab, "normalized_XGboost", 2L), c("normalized_XGboost", "normalized_Elast"))
})

test_that(".shap_lagged_row() adds last quarter's level as the arithmetic of the selected model", {
  d <- bd(c("a", "b"), c(0.5, -0.2), intercept = 1)
  r <- .shap_lagged_row(d, level_pred = 4.3)
  n <- nrow(r)
  expect_equal(n, nrow(d) + 1L)
  expect_identical(r$variable_name[n - 1L], "Lagged GDP")
  expect_equal(r$contribution[n - 1L], 4.3 - 1.3)                 # level minus the differenced prediction
  expect_equal(r$contribution[n], 4.3); expect_equal(r$cumulative[n], 4.3)
  expect_equal(r$cumulative[n - 1L], 1.3 + 3.0)
  expect_match(r$variable[n - 1L], "^Lagged GDP = ")
})

test_that(".shap_top_table() and .shap_top_bars() lay the models side by side", {
  tops <- list(normalized_A = bd(c("x", "y", "z"), c(0.9, -0.3, 0.05)),
               normalized_B = bd(c("x", "y", "z"), c(0.2, 0.4, 0), lagged = 2))
  tab <- .shap_top_table(tops)
  expect_identical(names(tab), c("model", "variable", "contribution"))
  expect_identical(unique(tab$model), c("normalized_A", "normalized_B"))
  expect_false(any(tab$variable %in% c("intercept", "")))
  expect_true("Lagged GDP" %in% tab$variable[tab$model == "normalized_B"])
  expect_equal(nrow(tab), 3 + 4)
  expect_null(.shap_top_table(NULL)); expect_null(.shap_top_table(list()))
  bars <- .shap_top_bars(tab[tab$variable != "Lagged GDP", ], top_k = 10L)
  expect_equal(nrow(bars), 6); expect_false(any(bars$other))
  expect_identical(unique(bars$variable), c("x", "y", "z"))    # by the largest contribution in any model
  b2 <- .shap_top_bars(tab[tab$variable != "Lagged GDP", ], top_k = 1L, labels = c(x = "The X"))
  expect_equal(nrow(b2), 4)                                       # x and Other for each model
  expect_identical(unique(b2$label), c("The X", "Other (2 predictors)"))
  expect_equal(b2$contribution[b2$other & b2$model == "normalized_A"], -0.3 + 0.05)
  expect_equal(b2$contribution[b2$other & b2$model == "normalized_B"], 0.4)
  # one predictor beyond k is not summed into an Other of one
  b3 <- .shap_top_bars(tab[tab$variable != "Lagged GDP", ], top_k = 2L)
  expect_equal(nrow(b3), 6); expect_false(any(b3$other))
  # predictors at zero in every model are dropped; none left gives no rows
  tab0 <- data.frame(model = "m", variable = c("x", "y"), contribution = 0)
  expect_equal(nrow(.shap_top_bars(tab0)), 0)
})

# --- on a fit -----------------------------------------------------------------

st_fit <- function(models = c("Elast", "XGboost", "PLS"), ...) {
  set.seed(42)
  n <- 44
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  x1 <- rnorm(n); x2 <- rnorm(n); x3 <- rnorm(n); x4 <- rnorm(n)
  gdp <- 2 + 1.5 * x1 - 1.0 * x2 + 0.5 * x3 + 0.2 * x4 + rnorm(n, 0, 0.3)
  df <- data.frame(date = dates, gdp = gdp, ind_prod = x1, cpi_core = x2, exports = x3, reer = x4)
  df$gdp[n] <- NA
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  suppressWarnings(suppressMessages(
    macroNowcast(gdp ~ ., data = df, models_list = .default_models[models],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 42, shap_B = 20L, ...)))
}

test_that("macroNowcast() decomposes the top-ranked models and outputNowcast() tabulates and charts them", {
  skip_on_cran()
  fit <- st_fit()
  plot_labs <- function(p) if (exists("get_labs", asNamespace("ggplot2"))) ggplot2::get_labs(p) else p$labels

  # the element: three models, the selected one first and identical to `shap`
  expect_type(fit$shap_top, "list"); expect_length(fit$shap_top, 3L)
  expect_identical(names(fit$shap_top)[1], fit$best_model_name)
  expect_setequal(names(fit$shap_top), fit$all_results$wflow_id)
  expect_equal(fit$shap_top[[1]], fit$shap)
  ranks <- fit$table_all_ranked$data
  expect_identical(names(fit$shap_top), as.character(ranks$wflow_id[order(ranks$rank)])[1:3])
  for (d in fit$shap_top) {
    d <- as.data.frame(d)
    expect_setequal(d$variable_name[!d$variable_name %in% c("intercept", "")], c("ind_prod", "cpi_core", "exports", "reer", "date"))
    expect_equal(d$contribution[nrow(d)], d$contribution[1] + sum(d$contribution[-c(1, nrow(d))]))  # efficiency
  }
  # the record
  rec <- fit$diagnostics$shap_models
  expect_identical(names(rec), c("wflow_id", "rank", "decomposed", "message"))
  expect_equal(nrow(rec), 3L); expect_true(all(rec$decomposed)); expect_identical(rec$rank, 1:3)
  # the table is not carrying the fits
  expect_null(attr(fit$nowcast_all_models, "model_fits"))

  # the output: the long table, the chart, the file
  tmp <- file.path(tempdir(), "shap_top_out"); dir.create(tmp, showWarnings = FALSE)
  out <- suppressWarnings(suppressMessages(outputNowcast(fit, "UGA", save_path = tmp, export_csv = TRUE, save_plots = TRUE)))
  tab <- out$norm_shapley_top
  expect_identical(names(tab), c("model", "variable", "contribution"))
  expect_identical(unique(tab$model), names(fit$shap_top))
  expect_equal(nrow(tab), 3 * 4)
  expect_equal(tab$contribution[tab$model == fit$best_model_name & tab$variable == "ind_prod"],
               out$norm_shapley$contribution[out$norm_shapley$variable == "ind_prod"])
  expect_true(file.exists(file.path(tmp, "shapley_top_models.csv")))
  expect_equal(nrow(read.csv(file.path(tmp, "shapley_top_models.csv"))), nrow(tab))
  expect_true(file.exists(file.path(tmp, "figs", "shapley_top_models_Uganda.png")))
  p <- out$shapley_top_plot
  expect_s3_class(p, "ggplot")
  expect_match(plot_labs(p)$title, "by model")
  expect_match(gsub("\n", " ", plot_labs(p)$subtitle), "top 3 models")
  expect_match(gsub("\n", " ", plot_labs(p)$caption), "Nowcast and intercept by model")
  expect_identical(levels(p$data$model), names(fit$shap_top))
  expect_equal(nrow(p$data), 3 * 4); expect_false(any(p$data$other))
  # the selected model's single-model chart is unchanged
  expect_s3_class(out$shapley_plot, "ggplot")

  # shap_top_k and labels on the top-models chart
  out2 <- suppressWarnings(suppressMessages(outputNowcast(fit, "UGA", shap_top_k = 2, labels = c(ind_prod = "Industrial production"))))
  d2 <- out2$shapley_top_plot$data
  expect_equal(nrow(d2), 3 * 3); expect_true(any(d2$other))
  expect_true("Industrial production" %in% as.character(d2$label))
  expect_identical(levels(d2$label)[1], "Other (2 predictors)")
  expect_match(gsub("\n", " ", plot_labs(out2$shapley_top_plot)$caption), "2 predictors with the largest contribution")
  expect_error(outputNowcast(fit, "UGA", shap_top_k = 0), "`shap_top_k` must be")
})

test_that("shap_models = 1 keeps the behaviour of 0.0.9.6 and compute_shap = FALSE gives no decomposition", {
  skip_on_cran()
  fit1 <- st_fit(models = c("Elast", "XGboost"), shap_models = 1L, compute_intervals = FALSE)
  expect_length(fit1$shap_top, 1L); expect_identical(names(fit1$shap_top), fit1$best_model_name)
  expect_equal(nrow(fit1$diagnostics$shap_models), 1L)
  o1 <- suppressWarnings(suppressMessages(outputNowcast(fit1, "UGA")))
  expect_null(o1$shapley_top_plot)
  expect_equal(nrow(o1$norm_shapley_top), 4L)
  # the other models are refitted when the interval step did not run
  fit2 <- st_fit(models = c("Elast", "XGboost"), compute_intervals = FALSE)
  expect_length(fit2$shap_top, 2L); expect_true(all(fit2$diagnostics$shap_models$decomposed))
  fit0 <- st_fit(models = c("Elast", "XGboost"), compute_shap = FALSE, compute_intervals = FALSE)
  expect_null(fit0$shap); expect_null(fit0$shap_top)
  expect_equal(nrow(fit0$diagnostics$shap_models), 0L)
  o0 <- suppressWarnings(suppressMessages(outputNowcast(fit0, "UGA")))
  expect_null(o0$norm_shapley_top); expect_null(o0$shapley_top_plot)
  expect_error(st_fit(models = c("Elast", "XGboost"), shap_models = 0), "`shap_models` must be")
})
