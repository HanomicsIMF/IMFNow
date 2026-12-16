# =============================================================================
# The stored charts must not carry the fitting environment (0.0.9.9)
# =============================================================================
# A ggplot object keeps `plot_env` and the environments of its mapping
# quosures. Built inline, they captured the whole frame of macroNowcast()
# (the CV results and the full-sample fits) or of outputNowcast() (the fit
# itself), so a saveRDS() of either result was many times its object.size().
# The charts are now drawn inside small helpers from their own data frames.

run_minimal_nowcast_for_size <- function() {
  set.seed(42)
  n <- 40
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  df <- data.frame(
    date = dates,
    gdp  = cumsum(rnorm(n, 0.5, 1)),
    cpi  = rnorm(n, 2, 0.3),
    ip   = rnorm(n, 50, 5)
  )
  df$gdp[n] <- NA
  wrapper <- function(d) {
    big_local <- rnorm(5e5)          # 4 MB that must not travel with the fit
    fml <- stats::as.formula("gdp ~ .")   # environment = this frame
    suppressWarnings(macroNowcast(
      formula = fml, data = d,
      models_list = .default_models[c("Elast", "Cubist")],
      grid_levels = 5, cv_param = list(reps = 5), seed = 42
    ))
  }
  wrapper(df)
}

ser_mb <- function(x) length(serialize(x, NULL)) / 1024^2

plot_env_names <- function(p) {
  envs <- c(list(p$plot_env), lapply(p$mapping, environment),
            unlist(lapply(p$layers, function(l) lapply(l$mapping, environment)),
                   recursive = FALSE))
  envs <- Filter(function(e) is.environment(e) && !identical(e, globalenv()) &&
                   !identical(e, emptyenv()), envs)
  unique(unlist(lapply(envs, ls, all.names = TRUE)))
}

test_that("the ranking chart and the formula do not carry the fitting frame", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_size()

  p <- fit$table_all_ranked
  expect_s3_class(p, "ggplot")
  nms <- plot_env_names(p)
  expect_true(all(nms %in% c("df", "metric")))
  expect_false(any(c("fits", "grid_results", "data", "big_local") %in% nms))

  expect_identical(environment(fit$formula_nowcast), globalenv())
  expect_equal(deparse(fit$formula_nowcast), "gdp ~ .")

  # the serialized fit is close to its in-memory size: no hidden copies
  expect_lt(ser_mb(fit), 3 * as.numeric(utils::object.size(fit)) / 1024^2 + 3)
  expect_lt(ser_mb(p), 4)
})

test_that("the output charts do not carry the fitted object", {
  skip_on_cran()
  fit <- run_minimal_nowcast_for_size()
  out <- suppressWarnings(outputNowcast(fit, "ZZZ", display_plots = FALSE))

  charts <- Filter(function(x) inherits(x, "ggplot"),
                   out[c("prediction_plot", "loss_plot", "shapley_plot",
                         "shapley_top_plot", "headline_plot")])
  expect_gte(length(charts), 3L)
  for (nm in names(charts)) {
    nms <- plot_env_names(charts[[nm]])
    expect_false("nowcast_fit" %in% nms, info = nm)
    expect_false("out" %in% nms, info = nm)
    expect_lt(ser_mb(charts[[nm]]), 10, label = nm)
  }
  expect_lt(ser_mb(out), 3 * as.numeric(utils::object.size(out)) / 1024^2 + 10)
})
