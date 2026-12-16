# =============================================================================
# The headline nowcast (0.0.9.2): the first series of
# `headline` with a finite nowcast, the anchored Ensemble by default; its
# table, message and export; and the out-of-sample chart of the anchored
# Ensemble and the selected model with their bands.
# =============================================================================

hl_data <- function(n = 48) {
  set.seed(42)
  dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
  gdp   <- cumsum(rnorm(n, 0.5, 1))
  cpi   <- rnorm(n, 2, 0.3)
  ip    <- rnorm(n, 50, 5)
  df <- data.frame(date = dates, gdp = gdp, cpi = cpi, ip = ip)
  df$gdp[n] <- NA
  df
}

HL_MODELS <- c("Elast", "PLS", "XGboost")

.hl_cache <- new.env(parent = emptyenv())
hl_fit <- function(key = "base", ...) {
  if (is.null(.hl_cache[[key]])) {
    old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    set.seed(42)
    .hl_cache[[key]] <- suppressWarnings(suppressMessages(
      macroNowcast(gdp ~ ., data = hl_data(48), models_list = .default_models[HL_MODELS],
                   grid_levels = 3, cv_param = list(reps = 3), seed = 42, ...)
    ))
  }
  .hl_cache[[key]]
}

hl_out <- function(fit, ...) {
  suppressWarnings(suppressMessages(
    outputNowcast(fit, country_iso3 = "UGA", start_date = as.Date("2012-01-01"), ...)))
}

# =============================================================================
# 1. The helpers
# =============================================================================

test_that(".headline_spec() validates the chain and .headline_text() words the headline", {
  expect_identical(IMFNow:::.headline_spec(c("anchored_ensemble", "ensemble", "best")), c("anchored_ensemble", "ensemble", "best"))
  expect_identical(IMFNow:::.headline_spec("best"), "best")
  expect_error(IMFNow:::.headline_spec("median"), "`headline` must be one or more of")
  expect_error(IMFNow:::.headline_spec(c("best", "best")), "no repeats")
  expect_error(IMFNow:::.headline_spec(character(0)), "`headline` must be")
  expect_error(IMFNow:::.headline_spec(1), "`headline` must be")
  tab <- data.frame(date = as.Date("2026-09-01"), headline = "Anchored_Ensemble", .pred = 1.234,
                    .pred_lower = -0.5, .pred_upper = 3, conf_level = 0.9, w_ar = 0.8, n_scores = 43L)
  expect_identical(IMFNow:::.headline_text(tab, "90%"),
                   "Headline nowcast 2026-09: 1.23 (90% interval -0.50 to 3.00), Anchored Ensemble (AR weight 0.8).")
  tab$headline <- "normalized_DFM"; tab$w_ar <- NA; tab$.pred_upper <- Inf
  expect_identical(IMFNow:::.headline_text(tab, "90%"), "Headline nowcast 2026-09: 1.23 (no finite interval at this level), DFM.")
  tab$headline <- NA_character_
  expect_identical(IMFNow:::.headline_text(tab, "90%"), "No finite headline at 2026-09.")
  expect_identical(IMFNow:::.headline_text(tab[0, ], "90%"), "No nowcast.")
  expect_identical(IMFNow:::.series_label("Ensemble"), "Ensemble")
  expect_identical(IMFNow:::.series_label("Anchored_Best"), "Anchored best model")
})

# =============================================================================
# 2. The headline of a fit: the chain, the fallbacks, the table and the message
# =============================================================================

test_that("the headline is the anchored Ensemble by default and follows the chain", {
  skip_on_cran()
  fit <- hl_fit()
  cl <- fit$conf_level
  nowcast_dates <- fit$data_nowcast$date[is.na(fit$data_nowcast$gdp)]
  expect_message(out <- suppressWarnings(outputNowcast(fit, country_iso3 = "UGA", start_date = as.Date("2012-01-01"))),
                 "Headline nowcast .*Anchored Ensemble \\(AR weight")
  h <- out$headline
  expect_identical(names(h), c("date", "headline", ".pred", ".pred_lower", ".pred_upper", "conf_level", "w_ar", "n_scores"))
  expect_identical(h$date, nowcast_dates)
  expect_identical(h$headline, rep("Anchored_Ensemble", length(nowcast_dates)))
  a <- fit$anchored$nowcast
  a <- a[a$.model_desc == "Anchored_Ensemble" & a$conf_level == cl, ]
  expect_equal(h$.pred, a$.pred[match(h$date, a$date)])
  expect_equal(h$.pred_lower, a$.pred_lower[match(h$date, a$date)]); expect_equal(h$.pred_upper, a$.pred_upper[match(h$date, a$date)])
  expect_equal(h$w_ar, a$w_ar[match(h$date, a$date)]); expect_identical(h$n_scores, as.integer(a$n_scores[match(h$date, a$date)]))
  expect_true(all(h$conf_level == cl))
  # the caption of the headline chart is the headline line
  expect_identical(out$headline_plot$labels$caption, IMFNow:::.headline_text(h, paste0(round(100 * cl), "%")))

  # "best": the selected model, as before 0.0.9.2; the other outputs unchanged
  out_b <- hl_out(fit, headline = "best")
  hb <- out_b$headline
  expect_identical(hb$headline, rep(fit$best_model_name, length(nowcast_dates)))
  nc <- fit$nowcast[fit$nowcast$date %in% nowcast_dates, ]
  expect_equal(hb$.pred, nc$.pred); expect_equal(hb$.pred_lower, nc$.pred_lower); expect_equal(hb$.pred_upper, nc$.pred_upper)
  expect_true(all(is.na(hb$w_ar)) && all(is.na(hb$n_scores)))
  expect_equal(out_b$nowcast_results, out$nowcast_results)
  expect_identical(out_b$prediction_plot$labels$caption, out$prediction_plot$labels$caption)
  expect_equal(out_b$oos_loss_table, out$oos_loss_table)
  expect_equal(out_b$headline_record, out$headline_record)

  # "ensemble": the Ensemble of the per-model table
  he <- hl_out(fit, headline = "ensemble")$headline
  e <- fit$nowcast_all_models[fit$nowcast_all_models$.model_desc == "Ensemble" & fit$nowcast_all_models$conf_level == cl, ]
  expect_identical(he$headline, rep("Ensemble", length(nowcast_dates)))
  expect_equal(he$.pred, e$.pred[match(he$date, e$date)]); expect_equal(he$.pred_upper, e$.pred_upper[match(he$date, e$date)])

  # the fallbacks: an anchored nowcast that is not finite passes to the
  # Ensemble; no anchored series and no Ensemble pass to the selected model
  na_anc <- fit; na_anc$anchored$nowcast$.pred[na_anc$anchored$nowcast$.model_desc == "Anchored_Ensemble"] <- NA_real_
  expect_identical(hl_out(na_anc)$headline$headline, he$headline)
  no_anc <- fit; no_anc$anchored <- NULL
  expect_identical(hl_out(no_anc)$headline$headline, he$headline)
  no_ens <- no_anc; no_ens$nowcast_all_models$.pred[no_ens$nowcast_all_models$.model_desc == "Ensemble"] <- NA_real_
  expect_identical(hl_out(no_ens)$headline$headline, hb$headline)
  # nothing finite anywhere: NA headline, said so
  none <- no_ens; none$nowcast$.pred[none$nowcast$date %in% nowcast_dates] <- NA_real_
  expect_message(o0 <- suppressWarnings(outputNowcast(none, country_iso3 = "UGA", start_date = as.Date("2012-01-01"))),
                 "No finite headline at")
  expect_true(all(is.na(o0$headline$headline)))
  # the validation reaches the call
  expect_error(outputNowcast(fit, country_iso3 = "UGA", headline = "median"), "`headline` must be one or more of")
})

# =============================================================================
# 3. The out-of-sample chart and the table behind it
# =============================================================================

test_that("the headline chart draws both series out of sample with their own bands, and the exports exist", {
  skip_on_cran()
  fit <- hl_fit()
  cl <- fit$conf_level
  best <- fit$best_model_name
  nowcast_dates <- fit$data_nowcast$date[is.na(fit$data_nowcast$gdp)]
  td <- withr::local_tempdir()
  out <- hl_out(fit, save_path = td, export_csv = TRUE, save_plots = TRUE)
  expect_s3_class(out$headline_plot, "ggplot")
  rec <- out$headline_record
  expect_identical(names(rec), c("date", "series", "kind", ".pred", "actual", "lower", "upper", "conf_level"))
  expect_setequal(unique(rec$series), c("Anchored_Ensemble", best))
  expect_setequal(unique(rec$kind), c("record", "nowcast"))
  expect_true(all(rec$conf_level == cl))

  # the record rows are the out-of-sample record in levels, the band the
  # conformal half-width of each series' absolute out-of-sample errors
  anc_oos <- fit$anchored$oos[fit$anchored$oos$.model_desc == "Anchored_Ensemble", ]
  ra <- rec[rec$series == "Anchored_Ensemble" & rec$kind == "record", ]
  expect_identical(ra$date, anc_oos$date)
  expect_equal(ra$.pred, anc_oos$.pred_level); expect_equal(ra$actual, anc_oos$actual_level)
  hw_a <- IMFNow:::.anchor_half_width(abs(anc_oos$actual - anc_oos$.pred_oos), cl)
  expect_true(is.finite(hw_a) && hw_a > 0)
  ok <- !is.na(ra$.pred)   # the anchored series starts after its eight prior dates
  expect_equal(ra$upper[ok] - ra$.pred[ok], rep(hw_a, sum(ok))); expect_equal(ra$.pred[ok] - ra$lower[ok], rep(hw_a, sum(ok)))
  expect_true(all(is.na(ra$lower[!ok])))
  best_oos <- fit$nowcast_oos[fit$nowcast_oos$.model_desc == best, ]
  rb <- rec[rec$series == best & rec$kind == "record", ]
  expect_identical(rb$date, best_oos$date)
  expect_equal(rb$.pred, best_oos$.pred_level); expect_equal(rb$actual, best_oos$actual_level)
  hw_b <- IMFNow:::.anchor_half_width(abs(best_oos$actual - best_oos$.pred_oos), cl)
  expect_equal(rb$lower, rb$.pred - hw_b); expect_equal(rb$upper, rb$.pred + hw_b)
  # the target is the same on both series' rows
  expect_equal(ra$actual, rb$actual[match(ra$date, rb$date)])

  # the nowcast rows: the anchored series' stored nowcast and band; the
  # selected model's nowcast with its out-of-sample band
  na_ <- rec[rec$series == "Anchored_Ensemble" & rec$kind == "nowcast", ]
  a <- fit$anchored$nowcast[fit$anchored$nowcast$.model_desc == "Anchored_Ensemble" & fit$anchored$nowcast$conf_level == cl, ]
  expect_identical(na_$date, a$date)
  expect_equal(na_$.pred, a$.pred); expect_equal(na_$lower, a$.pred_lower); expect_equal(na_$upper, a$.pred_upper)
  nb <- rec[rec$series == best & rec$kind == "nowcast", ]
  nc <- fit$nowcast[fit$nowcast$date %in% nowcast_dates, ]
  expect_identical(nb$date, nowcast_dates)
  expect_equal(nb$.pred, nc$.pred); expect_equal(nb$lower, nc$.pred - hw_b); expect_equal(nb$upper, nc$.pred + hw_b)
  expect_true(all(is.na(rec$actual[rec$kind == "nowcast"])))

  # the exports
  expect_true(file.exists(file.path(td, "nowcast_headline.csv")))
  expect_true(file.exists(file.path(td, "nowcast_headline_record.csv")))
  expect_true(file.exists(file.path(td, "figs", "headline_Uganda.png")))
  csv <- read.csv(file.path(td, "nowcast_headline.csv"))
  expect_identical(csv$headline, out$headline$headline); expect_equal(csv$.pred, out$headline$.pred)
  rcsv <- read.csv(file.path(td, "nowcast_headline_record.csv"))
  expect_identical(nrow(rcsv), nrow(rec))
  # the existing files are still written
  expect_true(all(file.exists(file.path(td, c("nowcast_best_model.csv", "nowcast_anchored.csv", "nowcast_out_of_sample.csv")))))
  expect_true(file.exists(file.path(td, "figs", "nowcast_Uganda.png")))
})

test_that("a fit without an out-of-sample record has no anchored headline and no chart", {
  skip_on_cran()
  fit <- hl_fit("nointervals", compute_intervals = FALSE)
  td <- withr::local_tempdir()
  out <- hl_out(fit, save_path = td, export_csv = TRUE, save_plots = TRUE)
  # no anchored series; the per-model table is recomputed by the output
  # step, so its Ensemble is the headline, and the selected model with
  # headline = "best"
  expect_identical(unique(out$headline$headline), "Ensemble")
  expect_identical(unique(hl_out(fit, headline = "best")$headline$headline), fit$best_model_name)
  expect_null(out$headline_plot); expect_null(out$headline_record)
  expect_true(file.exists(file.path(td, "nowcast_headline.csv")))
  expect_false(file.exists(file.path(td, "nowcast_headline_record.csv")))
  expect_false(file.exists(file.path(td, "figs", "headline_Uganda.png")))
})
