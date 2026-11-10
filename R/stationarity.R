#' Resolve the differencing decision for every series (internal)
#'
#' Applies the stationarity rule of [macroNowcast()]: by default each series
#' (target and predictors) is tested with the KPSS test embedded in
#' [forecast::auto.arima()] and first-differenced when the selected ARIMA
#' order has `d > 0`; the user can switch the automatic test off, force the
#' decision per series, or replay the decisions recorded by an earlier fit.
#'
#' @param data Data frame with a `date` column, the target and the predictors
#'   (after `na_handling` has been applied).
#' @param depvar Name of the target variable.
#' @param difference One of: `"auto"` (KPSS-based decision for every series,
#'   the historical behaviour); `"none"` (no series is differenced and no test
#'   is run); a character vector of variable names (target and/or predictors)
#'   that are differenced, all other series being left in levels and no test
#'   run; or a data frame with columns `variable` and `differenced` as
#'   returned in `macroNowcast()$differencing`, whose decisions are replayed
#'   (useful for `tuning = FALSE` refreshes, so the refresh uses the same
#'   transformation as the tuning run).
#' @return List with `data` (transformed), `nonstat_depvar` (1 if the target
#'   was differenced, else 0), `data_orig` (the untransformed data when the
#'   target was differenced, else `NULL`) and `differencing`, a data frame
#'   with one row per series: `variable`, `differenced` (logical), `rule`
#'   (`"kpss"`, `"user"` or `"none"`) and `kpss_d` (the ARIMA differencing
#'   order selected under the test, `NA` when the test was not run).
#' @keywords internal
#' @noRd
.stationarity_pass <- function(data, depvar, difference = "auto") {

  indepvars <- setdiff(names(data), c(depvar, "date"))
  all_vars  <- c(depvar, indepvars)

  # --- Resolve `difference` into a per-series decision ----------------------
  if (is.data.frame(difference)) {
    if (!all(c("variable", "differenced") %in% names(difference))) {
      stop("`difference` given as a data frame must have columns `variable` and `differenced` ",
           "(as returned in `macroNowcast()$differencing`).")
    }
    unknown <- setdiff(difference$variable, all_vars)
    if (length(unknown) > 0L) {
      warning("`difference` records decisions for variables not in the data (ignored): ",
              paste(unknown, collapse = ", "))
    }
    forced <- difference$variable[as.logical(difference$differenced)]
    forced <- intersect(forced, all_vars)
    mode   <- "replay"
  } else if (is.character(difference) && length(difference) == 1L &&
             difference %in% c("auto", "none")) {
    mode   <- difference
    forced <- character(0)
  } else if (is.character(difference) && length(difference) >= 1L) {
    unknown <- setdiff(difference, all_vars)
    if (length(unknown) > 0L) {
      stop("`difference` names variables that are not in the data: ",
           paste(unknown, collapse = ", "), ". Use \"auto\", \"none\", a vector of ",
           "variable names, or a `differencing` table from a previous fit.")
    }
    mode   <- "user"
    forced <- difference
  } else {
    stop("`difference` must be \"auto\", \"none\", a character vector of variable names, ",
         "or a `differencing` data frame from a previous macroNowcast() fit.")
  }

  decisions <- data.frame(variable = all_vars, differenced = FALSE,
                          rule = if (mode == "auto") "kpss" else if (mode == "none") "none" else "user",
                          kpss_d = NA_integer_, stringsAsFactors = FALSE)

  kpss_d <- function(x, nmodels) {
    fit <- forecast::auto.arima(x, max.p = 12, max.q = 12, max.P = 12, max.Q = 12,
                                ic = "bic", test = "kpss", nmodels = nmodels,
                                stepwise = FALSE)
    as.integer(forecast::arimaorder(fit)["d"])
  }

  # --- Target ---------------------------------------------------------------
  diff_target <- switch(mode,
    auto = {
      d <- kpss_d(data[, depvar], nmodels = 1000)
      decisions$kpss_d[1] <- d
      d > 0
    },
    none = FALSE,
    depvar %in% forced)

  if (isTRUE(diff_target)) {
    data_orig <- data
    data      <- dplyr::mutate(data,
                   !!rlang::sym(depvar) := !!rlang::sym(depvar) - dplyr::lag(!!rlang::sym(depvar), order_by = date))
    nonstat_depvar <- 1
    decisions$differenced[1] <- TRUE
    warning(paste0("The dependent variable (", depvar, ") ",
                   if (mode == "auto") "has a unit root according to the KPSS test. "
                   else "is differenced as requested through `difference`. ",
                   "Nowcasting first differences."))
  } else {
    nonstat_depvar <- 0
    data_orig <- NULL
  }

  # --- Predictors -----------------------------------------------------------
  for (jj in seq_along(indepvars)) {
    v <- indepvars[jj]
    diff_v <- switch(mode,
      auto = {
        d <- kpss_d(data[, v], nmodels = 10000)
        decisions$kpss_d[jj + 1L] <- d
        d > 0 && length(unique(data[, v])) > 3
      },
      none = FALSE,
      v %in% forced)
    if (isTRUE(diff_v)) {
      data <- dplyr::mutate(data,
                !!rlang::sym(v) := !!rlang::sym(v) - dplyr::lag(!!rlang::sym(v), order_by = date))
      decisions$differenced[jj + 1L] <- TRUE
      warning(paste0("The independent variable ", v,
                     if (mode == "auto") " has a unit root according to the KPSS test."
                     else " is differenced as requested through `difference`.",
                     " Replacing with first differences."))
    }
  }

  list(data = data, nonstat_depvar = nonstat_depvar, data_orig = data_orig,
       differencing = decisions)
}
