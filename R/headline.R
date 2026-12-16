# The headline nowcast and its out-of-sample chart (0.0.9.2). Internal;
# called by outputNowcast().
#
# `.headline_table()`: the headline of each nowcast date, the first series of
# the chain `headline` with a finite value at `conf_level`:
# "anchored_ensemble" (the AR-anchored Ensemble, `nowcast_fit$anchored$nowcast`),
# "ensemble" (the Ensemble of the per-model table `all_models`) or "best"
# (the selected model, `nowcast_fit$nowcast`). In levels of the target. One
# row per nowcast date: `date`, `headline` (the series: "Anchored_Ensemble",
# "Ensemble" or the selected model's name), `.pred`, `.pred_lower`,
# `.pred_upper`, `conf_level`, `w_ar` and `n_scores` (the anchored series'
# AR weight and the number of errors its band is calibrated on; NA for the
# others). A date at which no series of the chain is finite has `headline`
# NA.
.headline_table <- function(nowcast_fit, all_models, headline, conf_level) {
  nc <- .nowcast_rows(nowcast_fit)
  dates <- nc$date
  empty <- data.frame(date = dates, headline = NA_character_, .pred = NA_real_,
                      .pred_lower = NA_real_, .pred_upper = NA_real_, conf_level = conf_level,
                      w_ar = NA_real_, n_scores = NA_integer_, stringsAsFactors = FALSE)
  if (length(dates) == 0L) return(empty)
  anchored <- nowcast_fit$anchored
  anc <- if (is.list(anchored) && is.data.frame(anchored$nowcast)) {
    anchored$nowcast[anchored$nowcast$.model_desc == "Anchored_Ensemble" &
                       anchored$nowcast$conf_level == conf_level, , drop = FALSE]
  } else NULL
  ens <- if (is.data.frame(all_models)) {
    all_models[all_models$.model_desc == "Ensemble" & all_models$conf_level == conf_level, , drop = FALSE]
  } else NULL
  best_name <- nowcast_fit$best_model_name
  out <- empty
  for (i in seq_along(dates)) {
    d <- dates[i]
    for (h in headline) {
      row <- switch(h,
        anchored_ensemble = if (!is.null(anc) && any(anc$date == d)) {
          a <- anc[anc$date == d, , drop = FALSE][1, ]
          if (is.finite(a$.pred)) data.frame(headline = "Anchored_Ensemble", .pred = a$.pred,
                                             .pred_lower = a$.pred_lower, .pred_upper = a$.pred_upper,
                                             w_ar = a$w_ar, n_scores = as.integer(a$n_scores))
        },
        ensemble = if (!is.null(ens) && any(ens$date == d)) {
          e <- ens[ens$date == d, , drop = FALSE][1, ]
          if (is.finite(e$.pred)) data.frame(headline = "Ensemble", .pred = e$.pred,
                                             .pred_lower = e$.pred_lower, .pred_upper = e$.pred_upper,
                                             w_ar = NA_real_, n_scores = NA_integer_)
        },
        best = {
          b <- nc[nc$date == d, , drop = FALSE][1, ]
          if (is.finite(b$.pred)) data.frame(headline = best_name, .pred = b$.pred,
                                             .pred_lower = b$.pred_lower, .pred_upper = b$.pred_upper,
                                             w_ar = NA_real_, n_scores = NA_integer_)
        })
      if (!is.null(row)) {
        out$headline[i] <- row$headline; out$.pred[i] <- row$.pred
        out$.pred_lower[i] <- row$.pred_lower; out$.pred_upper[i] <- row$.pred_upper
        out$w_ar[i] <- row$w_ar; out$n_scores[i] <- row$n_scores
        break
      }
    }
  }
  rownames(out) <- NULL
  out
}

# The nowcast rows of `nowcast_fit$nowcast`: the dates at which the target is
# missing in the data (the table covers the fitted sample as well since
# 0.0.8.5), in date order.
.nowcast_rows <- function(nowcast_fit) {
  nc <- nowcast_fit$nowcast
  if (!is.data.frame(nc) || nrow(nc) == 0L) return(data.frame(date = as.Date(character(0)), .pred = numeric(0),
                                                               .pred_lower = numeric(0), .pred_upper = numeric(0)))
  data <- nowcast_fit$data_nowcast
  target <- as.character(nowcast_fit$formula_nowcast)[[2]]
  nowcast_dates <- if (is.data.frame(data) && target %in% names(data)) data$date[is.na(data[[target]])] else nc$date
  nc <- nc[nc$date %in% nowcast_dates, , drop = FALSE]
  nc <- nc[order(nc$date), , drop = FALSE]
  rownames(nc) <- NULL
  nc
}

# The chain of series the headline is taken from, validated: a non-empty
# subset of c("anchored_ensemble", "ensemble", "best") in the given order.
.headline_spec <- function(headline) {
  choices <- c("anchored_ensemble", "ensemble", "best")
  if (!is.character(headline) || length(headline) == 0L || anyNA(headline) ||
      !all(headline %in% choices) || anyDuplicated(headline)) {
    stop("`headline` must be one or more of \"anchored_ensemble\", \"ensemble\", \"best\" (no repeats), ",
         "in the order they are tried.", call. = FALSE)
  }
  headline
}

# One line of text for the headline of the last nowcast date.
.headline_text <- function(tab, conf_pct = NULL) {
  if (!is.data.frame(tab) || nrow(tab) == 0L) return("No nowcast.")
  r <- tab[nrow(tab), ]
  fmt <- function(x) formatC(x, format = "f", digits = 2)
  lab <- .series_label(r$headline)
  if (is.na(r$headline)) return(paste0("No finite headline at ", format(r$date, "%Y-%m"), "."))
  paste0("Headline nowcast ", format(r$date, "%Y-%m"), ": ", fmt(r$.pred),
         if (!is.null(conf_pct) && is.finite(r$.pred_lower) && is.finite(r$.pred_upper))
           paste0(" (", conf_pct, " interval ", fmt(r$.pred_lower), " to ", fmt(r$.pred_upper), ")")
         else " (no finite interval at this level)",
         ", ", lab,
         if (is.finite(r$w_ar)) paste0(" (AR weight ", formatC(r$w_ar, format = "f", digits = 1), ")") else "", ".")
}

# A readable label for a series of the record.
.series_label <- function(x) {
  if (is.na(x)) return(NA_character_)
  switch(x, Anchored_Ensemble = "Anchored Ensemble", Anchored_Best = "Anchored best model",
         Ensemble = "Ensemble", gsub("^normalized_", "", x))
}

# The out-of-sample record of a series in levels of the target, with the
# conformal half-width at `level` of its absolute out-of-sample errors over
# the record (NA with fewer than five finite errors, Inf when the order
# statistic lies beyond the sample; see .anchor_half_width()). `rec` is a
# record table in the layout of `nowcast_oos` with the level columns.
.series_record <- function(rec, name, level) {
  if (!is.data.frame(rec) || !all(c("date", ".model_desc", ".pred_oos", "actual") %in% names(rec))) return(NULL)
  s <- rec[rec$.model_desc == name, , drop = FALSE]
  if (nrow(s) == 0L) return(NULL)
  pred_level <- if (".pred_level" %in% names(s)) s$.pred_level else s$.pred_oos
  act_level  <- if ("actual_level" %in% names(s)) s$actual_level else s$actual
  err <- abs(s$actual - s$.pred_oos)
  hw <- .anchor_half_width(err, level)
  data.frame(date = s$date, series = name, kind = "record", .pred = pred_level, actual = act_level,
             lower = pred_level - hw, upper = pred_level + hw, conf_level = level,
             stringsAsFactors = FALSE)
}

# The data of the headline chart: the out-of-sample record of the anchored
# Ensemble and of the selected model in levels, each with its band, and the
# two series' nowcast points: the anchored Ensemble's stored nowcast and band
# (`anchored$nowcast` at `level`), the selected model's nowcast (`$nowcast`)
# with its out-of-sample band (the same construction as the record's, so the
# two bands on the chart are comparable; its conformal-split band stays on
# the prediction chart). NULL when the fit has no out-of-sample record.
.headline_record <- function(nowcast_fit, level) {
  oos <- nowcast_fit$nowcast_oos
  if (!is.data.frame(oos) || nrow(oos) == 0L) return(NULL)
  anchored <- nowcast_fit$anchored
  best <- nowcast_fit$best_model_name
  anc_rec  <- if (is.list(anchored)) .series_record(anchored$oos, "Anchored_Ensemble", level) else NULL
  best_rec <- .series_record(oos, best, level)
  rows <- list(anc_rec, best_rec)
  nc <- .nowcast_rows(nowcast_fit)
  if (nrow(nc) > 0L) {
    if (is.list(anchored) && is.data.frame(anchored$nowcast)) {
      a <- anchored$nowcast[anchored$nowcast$.model_desc == "Anchored_Ensemble" &
                              anchored$nowcast$conf_level == level, , drop = FALSE]
      if (nrow(a) > 0L) rows[[length(rows) + 1L]] <- data.frame(
        date = a$date, series = "Anchored_Ensemble", kind = "nowcast", .pred = a$.pred, actual = NA_real_,
        lower = a$.pred_lower, upper = a$.pred_upper, conf_level = level, stringsAsFactors = FALSE)
    }
    if (!is.null(best_rec)) {
      hw <- (best_rec$upper - best_rec$.pred)[1]
      rows[[length(rows) + 1L]] <- data.frame(
        date = nc$date, series = best, kind = "nowcast", .pred = nc$.pred, actual = NA_real_,
        lower = nc$.pred - hw, upper = nc$.pred + hw, conf_level = level, stringsAsFactors = FALSE)
    }
  }
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) return(NULL)
  out <- do.call(rbind, rows)
  out <- out[order(out$series, out$kind, out$date), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# The headline chart: the target (points joined by a thin line), the two
# series' out-of-sample paths from `start_date` with their bands (the
# headline's filled, the selected model's outlined), the nowcast points at
# the end with their bands, direct labels at the last point, the headline
# line as caption. `record` is .headline_record()'s table; `headline_tab`
# the table of .headline_table(). Colours: the house dark blue for the
# target, purple for the anchored Ensemble, the house orange for the
# selected model (the pair passes the colour-vision checks of the chart
# guidance; identity is also carried by the line type and the labels).
.headline_chart <- function(record, headline_tab, start_date, country_name, target_label,
                            best_label, conf_pct, actual_levels = NULL, base_size = 11, plot_size = c(10, 6)) {
  if (!is.data.frame(record) || nrow(record) == 0L) return(NULL)
  series <- unique(record$series)
  anc_name  <- "Anchored_Ensemble"
  best_name <- setdiff(series, anc_name)[1]
  labs <- c(actual = target_label)
  if (anc_name %in% series) labs[anc_name] <- "Anchored Ensemble (out of sample)"
  if (!is.na(best_name)) labs[best_name] <- paste0(best_label, " (out of sample)")
  cols <- c(actual = unname(.corp_cols["plotdarkblue"]))
  if (anc_name %in% series) cols[anc_name] <- unname(.corp_cols["purple"])
  if (!is.na(best_name)) cols[best_name] <- unname(.corp_cols["plotorange"])
  ltys <- c(actual = "solid"); if (anc_name %in% series) ltys[anc_name] <- "solid"
  if (!is.na(best_name)) ltys[best_name] <- "22"

  rec <- record[record$date >= start_date, , drop = FALSE]
  hist <- rec[rec$kind == "record", , drop = FALSE]
  now  <- rec[rec$kind == "nowcast", , drop = FALSE]
  # the target: the actuals of the record, plus the observed levels from
  # `actual_levels` (date, value) where given, so the line covers the dates
  # before the record starts
  act <- unique(hist[is.finite(hist$actual), c("date", "actual")])
  if (is.data.frame(actual_levels)) {
    extra <- actual_levels[actual_levels$date >= start_date & is.finite(actual_levels$value) &
                             !actual_levels$date %in% act$date, , drop = FALSE]
    if (nrow(extra)) act <- rbind(act, data.frame(date = extra$date, actual = extra$value))
  }
  act <- act[order(act$date), , drop = FALSE]
  # the paths: record then nowcast points, joined
  path <- rbind(hist[, c("date", "series", ".pred", "lower", "upper")],
                now[, c("date", "series", ".pred", "lower", "upper")])
  path <- path[is.finite(path$.pred), , drop = FALSE]
  path <- path[order(path$series, path$date), , drop = FALSE]
  band <- path[is.finite(path$lower) & is.finite(path$upper), , drop = FALSE]
  anc_band  <- band[band$series == anc_name, , drop = FALSE]
  best_band <- band[band$series == best_name, , drop = FALSE]
  last_pts <- do.call(rbind, lapply(split(path, path$series), function(d) d[which.max(d$date), , drop = FALSE]))
  last_pts$label <- unname(labs[last_pts$series])
  last_pts$label <- sub(" \\(out of sample\\)$", "", last_pts$label)
  fmt <- function(x) formatC(x, format = "f", digits = 1)
  last_pts$label <- paste0(last_pts$label, " ", fmt(last_pts$.pred))
  # the two labels stacked: the higher value above its point, the lower below
  last_pts <- last_pts[order(-last_pts$.pred), , drop = FALSE]
  last_pts$vjust <- if (nrow(last_pts) > 1L) c(-0.7, rep(1.6, nrow(last_pts) - 1L)) else -0.7
  # the zero line only where the plotted range reaches it (a growth rate),
  # not for a series in levels far from zero
  rng <- range(c(path$.pred, act$actual, band$lower, band$upper), na.rm = TRUE)
  show_zero <- rng[1] <= 0 && rng[2] >= 0

  p <- ggplot2::ggplot()
  if (nrow(anc_band)) p <- p + ggplot2::geom_ribbon(data = anc_band, ggplot2::aes(x = date, ymin = lower, ymax = upper),
                                                   fill = cols[[anc_name]], alpha = 0.15)
  if (nrow(best_band)) p <- p + ggplot2::geom_ribbon(data = best_band, ggplot2::aes(x = date, ymin = lower, ymax = upper),
                                                    fill = NA, colour = cols[[best_name]], linetype = "dotted", linewidth = 0.4)
  if (show_zero) p <- p + ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3)
  p <- p +
    ggplot2::geom_line(data = act, ggplot2::aes(x = date, y = actual, colour = "actual", linetype = "actual"), linewidth = 0.5) +
    ggplot2::geom_point(data = act, ggplot2::aes(x = date, y = actual, colour = "actual"), size = 1.8, show.legend = FALSE) +
    ggplot2::geom_line(data = path, ggplot2::aes(x = date, y = .pred, colour = series, linetype = series), linewidth = 0.8) +
    ggplot2::geom_point(data = now[is.finite(now$.pred), , drop = FALSE],
                        ggplot2::aes(x = date, y = .pred, colour = series), size = 2.6, show.legend = FALSE) +
    ggplot2::geom_text(data = last_pts, ggplot2::aes(x = date, y = .pred, label = label, vjust = vjust), hjust = -0.12,
                       size = 3, colour = unname(.corp_cols["dark_grey"])) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::scale_colour_manual(values = cols, labels = labs, breaks = names(labs), name = NULL) +
    ggplot2::scale_linetype_manual(values = ltys, labels = labs, breaks = names(labs), name = NULL) +
    ggplot2::scale_x_date(date_breaks = "1 year", date_labels = "%Y",
                          expand = ggplot2::expansion(mult = c(0.01, 0.2))) +
    ggplot2::labs(title = .wrap_chart_text(paste0(country_name, ": ", target_label, " nowcast, out-of-sample record"),
                                         plot_size, base_size, size = base_size + 3, bold = TRUE),
                  subtitle = .wrap_chart_text(paste0("Each value is predicted from data before its date. ",
                                    if (!is.null(conf_pct)) paste0("Bands: ", conf_pct, " conformal, from each series' out-of-sample errors over the record") else "",
                                    if (anc_name %in% series) " (filled: Anchored Ensemble; dotted: selected model)" else ""), plot_size, base_size),
                  caption = .wrap_chart_text(.headline_text(headline_tab, conf_pct), plot_size, base_size), x = NULL, y = target_label) +
    IMFNow::theme_IMF(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom", legend.key.width = grid::unit(1.6, "lines"))
  p
}
