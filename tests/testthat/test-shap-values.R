# =============================================================================
# shap_values(): the panel label (0.0.8.3). The label is
# the given country_name, else the country name of the code, else the code
# itself, as in outputNowcast() since 0.0.8.0; an unknown code gave an NA
# title before.
# =============================================================================

.sv_cache <- new.env(parent = emptyenv())
.sv_fit <- function() {
  if (is.null(.sv_cache$fit)) {
    set.seed(42)
    n <- 40
    dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
    cpi <- rnorm(n, 2, 0.3); ip <- rnorm(n, 50, 5)
    gdp <- 2 + 3 * (cpi - 2) + 0.2 * (ip - 50) + rnorm(n, 0, 0.5)
    df  <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
    df$gdp[n] <- NA
    .sv_cache$fit <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = df, models_list = .default_models["Elast"],
                   grid_levels = 3, cv_param = list(reps = 5), seed = 42,
                   compute_shap = FALSE, compute_intervals = FALSE)))
  }
  .sv_cache$fit
}

test_that("shap_values() labels the plot with the country name, the code when unknown, or the given name", {
  skip_on_cran()
  fit <- .sv_fit()
  expect_equal(fit$nonstat_depvar, 0)
  d <- max(fit$data_nowcast$date)
  title_of <- function(...) {
    res <- suppressWarnings(shap_values(fit, sel_date = d, shap_B = 5L, ...))
    expect_length(res, 1)
    expect_s3_class(res[[1]]$values, "data.frame")
    res[[1]]$plot$labels$title
  }
  expect_match(title_of(country_iso3 = "UGA"), "^Uganda: ")
  expect_match(title_of(country_iso3 = "XYZ"), "^XYZ: ")
  expect_match(title_of(country_iso3 = "UGA", country_name = "Panel A"), "^Panel A: ")
  expect_error(shap_values(fit, country_iso3 = "UGA", sel_date = d, country_name = ""), "country_name")
})

test_that("shap_values() writes its files under a label safe for file names", {
  skip_on_cran()
  fit <- .sv_fit()
  d   <- max(fit$data_nowcast$date)
  out <- tempfile("shap_"); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  suppressWarnings(suppressMessages(
    shap_values(fit, country_iso3 = "XYZ", country_name = "East/West", sel_date = d,
                shap_B = 5L, save_path = out, save_plots = TRUE)))
  figs <- list.files(file.path(out, "figs"))
  expect_true(any(grepl("^shapley_values_East_West_", figs)))
  csvs <- list.files(file.path(out, "shapley_outputs"))
  expect_true(any(grepl("^shapley_East_West_", csvs)))
})
