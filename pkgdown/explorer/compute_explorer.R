# Compute the data of the explorer page "The headline nowcast"
# (vignettes/articles/explorer-headline.Rmd), in advance, with the released
# package on the bundled example data. The page only reads the JSON written
# here; nothing is estimated in the browser.
#
# Usage, from the root of the package tree, with the package installed:
#   Rscript pkgdown/explorer/compute_explorer.R [fits_dir] [workers]
# `fits_dir` (default: a temporary directory) holds fit_<ISO3>.rds; a fit
# that is missing there is computed with the default settings below and
# saved, so a second run reuses it. The fits are long at the default
# settings (99 bootstrap replications, a grid of 100 configurations per
# model): `workers` > 1 runs the tuning on that many parallel R sessions
# (future::multisession).
#
# Output: pkgdown/explorer/headline.json.

suppressPackageStartupMessages({
  library(IMFNow)
  library(jsonlite)
})

args     <- commandArgs(TRUE)
fits_dir <- if (length(args) >= 1) args[1] else tempdir()
workers  <- if (length(args) >= 2) as.integer(args[2]) else 1L
if (workers > 1L) future::plan(future::multisession, workers = workers)
out_file <- file.path("pkgdown", "explorer", "headline.json")
stopifnot(dir.exists(dirname(out_file)))

levels_shown <- c(0.80, 0.90, 0.95)
start_date   <- as.Date("2018-01-01")
panels       <- c(UGA = "Uganda", BRA = "Brazil")
rules        <- list(anchored_ensemble = c("anchored_ensemble", "ensemble", "best"),
                     ensemble          = c("ensemble", "best"),
                     best              = "best")

data("data_example", package = "IMFNow")

get_fit <- function(iso) {
  f <- file.path(fits_dir, paste0("fit_", iso, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  fit <- macroNowcast(formula = gdp ~ ., data = data_example[[iso]],
                      models_list = .default_models, seed = 1234)
  saveRDS(fit, f)
  fit
}

label_of <- function(x) IMFNow:::.series_label(x)
num <- function(x) { x <- as.numeric(x); x[!is.finite(x)] <- NA_real_; x }
iso_date <- function(x) format(as.Date(x), "%Y-%m-%d")
# Vectors that stay JSON arrays whatever their length (auto_unbox would turn
# a one-element vector into a scalar).
arr <- function(x) I(x)
pts <- function(date, pred, lower, upper)
  list(date = arr(iso_date(date)), pred = arr(num(pred)), lower = arr(num(lower)), upper = arr(num(upper)))

# A series' out-of-sample record at a level, in levels of the target, with
# its band from its own out-of-sample errors (the construction of the
# package's headline chart), from `start_date`.
record_at <- function(tab, key, level) {
  r <- IMFNow:::.series_record(tab, key, level)
  if (is.null(r)) return(pts(as.Date(character(0)), numeric(0), numeric(0), numeric(0)))
  r <- r[r$date >= start_date, , drop = FALSE]
  pts(r$date, r$.pred, r$lower, r$upper)
}

# The half-width of a series' band at a level: the one of its record.
half_width <- function(tab, key, level) {
  r <- IMFNow:::.series_record(tab, key, level)
  if (is.null(r) || nrow(r) == 0) return(NA_real_)
  (r$upper - r$.pred)[1]
}

points_at <- function(dates, pred, hw) pts(dates, pred, pred - hw, pred + hw)

panel_data <- function(iso) {
  fit <- get_fit(iso)
  out <- suppressMessages(outputNowcast(fit, country_iso3 = iso, start_date = start_date,
                                        display_plots = FALSE, save_plots = FALSE))
  nc        <- IMFNow:::.nowcast_rows(fit)
  best      <- fit$best_model_name
  oos       <- fit$nowcast_oos
  anchored  <- fit$anchored
  bench     <- fit$benchmarks
  all_m     <- out$all_models_nowcast

  series <- list()
  add_series <- function(key, label, tab, nowcast_fun, default_on) {
    rec <- lapply(levels_shown, function(l) record_at(tab, key, l))
    nwc <- lapply(levels_shown, function(l) nowcast_fun(l))
    names(rec) <- names(nwc) <- as.character(levels_shown)
    series[[length(series) + 1L]] <<- list(key = key, label = label, default_on = default_on,
                                           record = rec, nowcast = nwc)
  }

  # The AR-anchored Ensemble: its stored nowcast and band.
  if (is.list(anchored) && is.data.frame(anchored$oos)) {
    add_series("Anchored_Ensemble", "Anchored Ensemble (the default headline)", anchored$oos, function(l) {
      a <- anchored$nowcast[anchored$nowcast$.model_desc == "Anchored_Ensemble" &
                              abs(anchored$nowcast$conf_level - l) < 1e-9, , drop = FALSE]
      pts(a$date, a$.pred, a$.pred_lower, a$.pred_upper)
    }, TRUE)
  }
  # The selected model.
  add_series(best, paste0(label_of(best), " (the selected model)"), oos, function(l)
    points_at(nc$date, nc$.pred, half_width(oos, best, l)), TRUE)
  # The Ensemble: its nowcast with the interval outputNowcast() reports for
  # it (the interval of its headline row), so the chart and the headline
  # box agree when the Ensemble is the headline.
  add_series("Ensemble", "Ensemble", oos, function(l) {
    e <- all_m[all_m$.model_desc == "Ensemble" & all_m$date %in% nc$date &
                 abs(all_m$conf_level - l) < 1e-9, , drop = FALSE]
    e <- e[!duplicated(e$date), , drop = FALSE]
    pts(e$date, e$.pred, e$.pred_lower, e$.pred_upper)
  }, FALSE)
  # The AR(1) benchmark.
  if (is.list(bench) && is.data.frame(bench$oos)) {
    bn <- bench$nowcast
    bn <- if (is.data.frame(bn)) bn[bn$.model_desc == "AR1" & bn$date %in% nc$date, , drop = FALSE] else NULL
    add_series("AR1", "AR(1) benchmark", bench$oos, function(l) {
      if (is.null(bn) || nrow(bn) == 0) return(points_at(as.Date(character(0)), numeric(0), NA_real_))
      points_at(bn$date, bn$.pred, half_width(bench$oos, "AR1", l))
    }, FALSE)
  }

  # The headline under each rule and level, as outputNowcast() reports it.
  headline <- lapply(rules, function(chain) {
    h <- lapply(levels_shown, function(l) {
      t <- IMFNow:::.headline_table(fit, all_m, chain, l)
      r <- t[nrow(t), ]
      # .headline_table() takes the selected model's band from the fit's
      # nowcast, which is at the fit's level (0.9); at another level take
      # the band all_models_nowcast holds for it at that level (equal to
      # the fit's nowcast band at 0.9), which a fit at that level reports.
      if (identical(r$headline, best)) {
        b <- all_m[all_m$.model_desc == best & all_m$date == r$date &
                     abs(all_m$conf_level - l) < 1e-9, , drop = FALSE]
        if (nrow(b) > 0L) { r$.pred_lower <- b$.pred_lower[1]; r$.pred_upper <- b$.pred_upper[1] }
      }
      list(date = iso_date(r$date), series = r$headline, label = label_of(r$headline),
           pred = num(r$.pred), lower = num(r$.pred_lower), upper = num(r$.pred_upper),
           w_ar = num(r$w_ar), n_scores = if (is.na(r$n_scores)) NA_integer_ else as.integer(r$n_scores))
    })
    names(h) <- as.character(levels_shown)
    h
  })

  # The out-of-sample scores of every series (outputNowcast()'s table).
  keys <- vapply(series, `[[`, "", "key")
  sc <- out$oos_loss_table
  scores <- lapply(seq_len(nrow(sc)), function(i) {
    m <- sc$model[i]
    list(series_key = if (m %in% keys) m else NA_character_,
         label = if (m == "AR1") "AR(1)" else if (m == "MA4") "MA(4)" else label_of(m),
         kind = sc$kind[i], rmse = num(sc$rmse[i]), mae = num(sc$mae[i]), me = num(sc$me[i]),
         rel_rmse = num(sc$rmse_rel_naive[i]), n = as.integer(sc$n[i]))
  })

  d <- data_example[[iso]]
  list(id = iso, label = panels[[iso]],
       target_label = "Real GDP growth, year on year",
       target_unit = "Per cent, year on year",
       start = iso_date(start_date),
       best_model = best, best_label = label_of(best),
       actual = list(date = arr(iso_date(d$date[!is.na(d$gdp)])), value = arr(num(d$gdp[!is.na(d$gdp)]))),
       series = series, headline = headline, scores = scores)
}

res <- list(
  meta = list(package = "IMFNow", version = as.character(packageVersion("IMFNow")),
              levels = levels_shown, start = iso_date(start_date),
              settings = "macroNowcast(gdp ~ ., models_list = .default_models, seed = 1234), defaults otherwise"),
  panels = unname(lapply(names(panels), panel_data))
)
writeLines(jsonlite::toJSON(res, auto_unbox = TRUE, digits = 6, na = "null", null = "null"), out_file)
cat("Wrote", out_file, "(", round(file.size(out_file) / 1024), "KB )\n")
