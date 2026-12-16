# =============================================================================
# The display options of the charts (0.0.9.6): display
# names for the predictors, the top-k Shapley bars with an "Other" bar, the
# loss chart as a ratio to the selected model on a log axis, the size and
# font arguments, and the wrapped subtitles.
# =============================================================================

test_that(".display_labels() turns underscores into spaces and takes the names given", {
  v <- c("ind_prod", "cpi", "trade_terms")
  expect_identical(.display_labels(v), c(ind_prod = "ind prod", cpi = "cpi", trade_terms = "trade terms"))
  expect_identical(unname(.display_labels(v, c(ind_prod = "Industrial production"))),
                   c("Industrial production", "cpi", "trade terms"))
  expect_identical(unname(.display_labels(v, c(other_var = "x"))), c("ind prod", "cpi", "trade terms"))
  expect_identical(.display_labels(character(0)), setNames(character(0), character(0)))
  expect_error(.display_labels(v, c("a", "b")), "`labels` must be NULL or a character vector named by variable")
  expect_error(.display_labels(v, c(ind_prod = 1)), "`labels` must be")
})

test_that(".shap_bars() keeps the top-k contributions and sums the rest into an Other bar", {
  bars <- data.frame(variable = c("a_1", "b", "c", "d", "e"), contribution = c(0.5, -1.2, 0.1, -0.05, 0.3))
  all <- .shap_bars(bars, top_k = NULL)
  expect_identical(all$variable, c("b", "a_1", "e", "c", "d"))            # by absolute contribution
  expect_identical(all$label, c("b", "a 1", "e", "c", "d"))
  expect_false(any(all$other))
  expect_identical(.shap_bars(bars, top_k = Inf)$variable, all$variable)
  top <- .shap_bars(bars, top_k = 2, labels = c(a_1 = "A one"))
  expect_identical(top$variable, c("b", "a_1", "Other"))
  expect_identical(top$label, c("b", "A one", "Other (3 predictors)"))
  expect_identical(top$other, c(FALSE, FALSE, TRUE))
  expect_equal(top$contribution[3], 0.1 - 0.05 + 0.3)
  expect_equal(sum(top$contribution), sum(bars$contribution))              # the total is kept
  # one predictor beyond k is drawn, not summed into an "Other (1 predictor)" bar
  expect_identical(nrow(.shap_bars(bars, top_k = 4)), 5L)
  expect_identical(nrow(.shap_bars(bars[0, ], top_k = 3)), 0L)
  expect_identical(.shap_top_k_spec(10), 10L); expect_identical(.shap_top_k_spec(Inf), Inf); expect_null(.shap_top_k_spec(NULL))
  expect_error(.shap_top_k_spec(0), "`shap_top_k` must be"); expect_error(.shap_top_k_spec("a"), "`shap_top_k` must be")
})

test_that(".loss_chart_data() scales the loss to the selected model on the ratio scale and keeps a concordance metric", {
  tab <- data.frame(wflow_id = c("normalized_A", "normalized_B", "normalized_C"), mean = c(1.5, 2.0, 6.0), std_err = c(0.3, 0.4, 1.2))
  lt <- .loss_chart_data(tab, "normalized_A", "rmse")
  expect_identical(attr(lt, "scale"), "ratio"); expect_equal(attr(lt, "best_mean"), 1.5)
  expect_equal(lt$x, c(1, 2 / 1.5, 4)); expect_equal(lt$xmin, c(1.2, 1.6, 4.8) / 1.5); expect_equal(lt$xmax, c(1.8, 2.4, 7.2) / 1.5)
  expect_identical(as.character(lt$model), c("A", "B", "C")); expect_identical(lt$best, c(TRUE, FALSE, FALSE))
  expect_identical(levels(lt$model), c("C", "B", "A"))                      # best first from the top
  m <- .loss_chart_data(tab, "normalized_A", "rmse", scale = "metric")
  expect_identical(attr(m, "scale"), "metric"); expect_equal(m$x, tab$mean); expect_equal(m$xmin, tab$mean - tab$std_err)
  cc <- .loss_chart_data(tab, "normalized_C", "ccc", scale = "ratio")
  expect_identical(attr(cc, "scale"), "metric"); expect_equal(cc$x, tab$mean)
  z <- .loss_chart_data(data.frame(wflow_id = "normalized_A", mean = 0, std_err = 0), "normalized_A", "rmse")
  expect_identical(attr(z, "scale"), "metric")
  expect_error(.plot_size_spec(10), "`plot_size` must be two positive numbers"); expect_identical(.plot_size_spec(c(8L, 5L)), c(8, 5))
})

test_that(".wrap_chart_text() wraps to the figure's width and theme_IMF() scales with base_size", {
  long <- paste(rep("word", 60), collapse = " ")
  w10 <- .wrap_chart_text(long, c(10, 6), 11); w8 <- .wrap_chart_text(long, c(8, 5), 14)
  expect_true(all(nchar(strsplit(w10, "\n")[[1]]) <= 100)); expect_true(all(nchar(strsplit(w8, "\n")[[1]]) <= 63))
  expect_lt(max(nchar(strsplit(.wrap_chart_text(long, c(8, 5), 14, size = 17, bold = TRUE), "\n")[[1]])), 50)
  expect_gt(length(strsplit(w8, "\n")[[1]]), length(strsplit(w10, "\n")[[1]]))
  expect_identical(.wrap_chart_text("short", c(10, 6), 11), "short"); expect_null(.wrap_chart_text(NULL, c(10, 6), 11))
  t11 <- theme_IMF(); t14 <- theme_IMF(base_size = 14)
  expect_equal(t11$plot.title$size, 14); expect_equal(t11$plot.subtitle$size, 11); expect_equal(t11$axis.text$size, 10); expect_equal(t11$plot.caption$size, 8)
  expect_equal(t14$plot.title$size, 17); expect_equal(t14$plot.subtitle$size, 14); expect_equal(t14$axis.text$size, 13); expect_equal(t14$legend.text$size, 13)
  expect_error(theme_IMF(base_size = -1), "`base_size` must be a single positive number")
})

# =============================================================================
# On a fit
# =============================================================================

co_fit <- function() {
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
    macroNowcast(gdp ~ ., data = df, models_list = .default_models[c("Elast", "XGboost")],
                 grid_levels = 3, cv_param = list(reps = 3), seed = 42)))
}

test_that("the charts take the display names, the top-k bars, the loss scale and the sizes", {
  skip_on_cran()
  fit <- co_fit()
  plot_labs <- function(p) if (exists("get_labs", asNamespace("ggplot2"))) ggplot2::get_labs(p) else p$labels
  geoms <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))
  tmp <- withr::local_tempdir()
  out <- suppressWarnings(suppressMessages(outputNowcast(fit, country_iso3 = "UGA", start_date = as.Date("2010-01-01"),
                                                         save_path = tmp, save_plots = TRUE, display_plots = FALSE)))
  # the loss chart: ratio scale by default, the selected model at 1, a log axis, the values printed
  lt <- out$loss_plot$data
  expect_identical(attr(lt, "scale"), "ratio")
  expect_equal(lt$x[lt$best], 1)
  expect_true(all(lt$x[!lt$best] >= 1))
  expect_true("GeomText" %in% geoms(out$loss_plot))
  expect_true(any(vapply(out$loss_plot$scales$scales, function(s) identical(s$trans$name, "log-10"), logical(1))))
  expect_match(plot_labs(out$loss_plot)$x, "relative to .* \\(log scale\\)$")
  expect_match(plot_labs(out$loss_plot)$subtitle, "= 1\\)\\.$")
  # the Shapley chart: every predictor by default (four, below top-k), names without underscores
  bars <- out$shapley_plot$data
  expect_setequal(bars$variable, c("ind_prod", "cpi_core", "exports", "reer"))
  expect_setequal(as.character(bars$label), c("ind prod", "cpi core", "exports", "reer"))
  expect_false(any(bars$other))
  expect_setequal(out$norm_shapley$variable, c("ind_prod", "cpi_core", "exports", "reer"))   # the table keeps the names
  # the saved figures have the default size (10 by 6 inches at 300 dpi)
  png_dim <- function(f) { con <- file(f, "rb"); on.exit(close(con)); readBin(con, "raw", 8); readBin(con, "raw", 8)
    w <- readBin(con, "integer", 1, size = 4, endian = "big"); h <- readBin(con, "integer", 1, size = 4, endian = "big"); c(w, h) }
  expect_equal(png_dim(file.path(tmp, "figs", "shapley_values_Uganda.png")), c(3000, 1800))
  expect_equal(png_dim(file.path(tmp, "figs", "loss_comparison_Uganda.png")), c(3000, 1800))

  # the options: names, top-k with Other, the metric scale, a larger type and a smaller figure
  out2 <- suppressWarnings(suppressMessages(outputNowcast(fit, country_iso3 = "UGA", start_date = as.Date("2010-01-01"),
                                                          save_path = tmp, save_plots = TRUE, display_plots = FALSE,
                                                          labels = c(ind_prod = "Industrial production", cpi_core = "Core CPI"),
                                                          shap_top_k = 2, loss_scale = "metric", plot_size = c(8, 5), base_size = 14)))
  b2 <- out2$shapley_plot$data
  expect_identical(nrow(b2), 3L)
  expect_true(b2$other[3]); expect_match(as.character(b2$label[3]), "^Other \\(2 predictors\\)$")
  expect_equal(sum(b2$contribution), sum(out$norm_shapley$contribution[out$norm_shapley$variable != "Lagged GDP"]))
  expect_true(all(abs(b2$contribution[1:2]) >= max(abs(bars$contribution[!bars$variable %in% b2$variable[1:2]]))))
  top2 <- b2$variable[1:2]
  expected_labels <- c(ind_prod = "Industrial production", cpi_core = "Core CPI", exports = "exports", reer = "reer")[top2]
  expect_identical(as.character(b2$label[1:2]), unname(expected_labels))
  expect_identical(levels(b2$label)[1], as.character(b2$label[3]))        # the Other bar is drawn last (first level, bottom)
  expect_match(gsub("\n", " ", plot_labs(out2$shapley_plot)$caption), "2 largest contributions are drawn")
  l2 <- out2$loss_plot$data
  expect_identical(attr(l2, "scale"), "metric"); expect_equal(l2$x, l2$mean)
  expect_identical(plot_labs(out2$loss_plot)$x, paste0("Cross-validated ", fit$metric))
  expect_equal(out2$loss_plot$theme$plot.title$size, 17)
  expect_equal(out2$prediction_plot$theme$plot.subtitle$size, 14)
  expect_equal(png_dim(file.path(tmp, "figs", "shapley_values_Uganda.png")), c(2400, 1500))
  expect_equal(png_dim(file.path(tmp, "figs", "nowcast_Uganda.png")), c(2400, 1500))
  # the subtitles are wrapped to the figure
  expect_true(all(nchar(strsplit(plot_labs(out2$prediction_plot)$subtitle, "\n")[[1]]) <= 63))
  expect_true(all(nchar(strsplit(plot_labs(out$loss_plot)$subtitle, "\n")[[1]]) <= 100))
  expect_true(all(nchar(strsplit(plot_labs(out2$shapley_plot)$title, "\n")[[1]]) <= 50))
  # the arguments are validated
  expect_error(outputNowcast(fit, "UGA", labels = c("a")), "`labels` must be")
  expect_error(outputNowcast(fit, "UGA", shap_top_k = 0), "`shap_top_k` must be")
  expect_error(outputNowcast(fit, "UGA", plot_size = 10), "`plot_size` must be")
  expect_error(outputNowcast(fit, "UGA", loss_scale = "log"), "should be one of")
})
