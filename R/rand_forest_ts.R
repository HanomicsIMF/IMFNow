#' Random forests with Time series
#'
#' @description
#'
#' `rand_forest_ts()` defines a model that creates a large number of decision
#' trees, each independent of the others. The final prediction uses all
#' predictions from the individual trees and combines them. This function can fit
#' time-series regression models, where the bootstrap is performed by blocks to respect the structure of the data.
#'
#' @param mode A single character string for the type of model. The only
#'  possible value for this model is "regression".
#' @param engine A single character string specifying the computational
#'  engine to use for fitting. Defaults to `"rangerts"`.
#' @param mtry An integer for the number of predictors that will
#'  be randomly sampled at each split when creating the tree models.
#' @param trees An integer for the number of trees contained in
#'  the ensemble.
#' @param block_size A positive integer for size of blocks for the bootstrap.
#'
#' @examples
#' rand_forest_ts(mode = "regression", trees = 2000)
#' @export

rand_forest_ts <- function(mode = "regression", engine = "rangerts", mtry = NULL, trees = NULL, block_size = NULL) {

  args <- list(mtry = rlang::enquo(mtry),
               trees = rlang::enquo(trees),
               block_size = rlang::enquo(block_size))

  parsnip::new_model_spec(
    "rand_forest_ts",
    args = args,
    eng_args = NULL,
    mode = mode,
    user_specified_mode = !missing(mode),
    method = NULL,
    engine = engine,
    user_specified_engine = !missing(engine)
  )
}

# ------------------------------------------------------------------------------

#' @method update rand_forest_ts
#'
#' @export
#'
update.rand_forest_ts <-
  function(object,
           parameters = NULL,
           mtry = NULL, trees = NULL, block_size = NULL,
           fresh = FALSE, ...) {

    args <- list(
      mtry   = enquo(mtry),
      trees  = enquo(trees),
      block_size  = enquo(block_size)
    )

    parsnip::update_spec(
      object = object,
      parameters = parameters,
      args_enquo_list = args,
      fresh = fresh,
      cls = "rand_forest_ts",
      ...
    )
  }

# ------------------------------------------------------------------------------

#' @method translate rand_forest_ts
#'
#' @export
#'
translate.rand_forest_ts <- function(x, engine = x$engine, ...) {
  if (is.null(engine)) {
    message("Used `engine = 'rangerts'` for translation.")
    engine <- "rangerts"
  }

  x <- translate.default(x, engine, ...)

  ## -----------------------------------------------------------------------------

  # slightly cleaner code using
  arg_vals <- x$method$fit$args

  # add checks to error trap or change things for this method
  if (any(names(arg_vals) == "importance")) {
    if (isTRUE(is.logical(rlang::quo_get_expr(arg_vals$importance)))) {
      cli::cli_abort(
        c(
          "{.arg importance} should be a character value.",
          "i" = "See ?ranger::ranger."
        )
      )
    }
  }
  # # unless otherwise specified, classification models are probability forests
  # if (x$mode == "classification" && !any(names(arg_vals) == "probability")) {
  #   arg_vals$probability <- TRUE
  # }

  ## -----------------------------------------------------------------------------
  # Protect some arguments based on data dimensions

  if (any(names(arg_vals) == "mtry")) {
    arg_vals$mtry <- rlang::call2("min_cols", arg_vals$mtry, expr(x))
  }

  if (any(names(arg_vals) == "min.node.size")) {
    arg_vals$min.node.size <-
      rlang::call2("min_rows", arg_vals$min.node.size, expr(x))
  }

  x$method$fit$args <- arg_vals

  x
}

# ------------------------------------------------------------------------------

#' @export
check_args.rand_forest_ts <- function(object, call = rlang::caller_env()) {

  invisible(object)
}

#' Fit a rangerts forest with the block capped at the sample
#'
#' The fit function of the `"rangerts"` engine of [rand_forest_ts()]. It
#' calls [rangerts::rangerts()] with the moving-block bootstrap and the block
#' length capped at one less than the number of training rows: `rangerts`
#' does not refuse a block longer than the sample, it returns `NaN`
#' predictions, so a tuned block of 30 left the forest without an
#' out-of-sample record in every calibration window with fewer than 30
#' training rows, and the Ensemble, which needs every model, with it. The cap
#' changes nothing where the sample is longer than the block. Called by
#' parsnip; not meant to be called directly.
#'
#' @param x Data frame of predictors.
#' @param y Numeric outcome.
#' @param block.size Block length of the moving-block bootstrap.
#' @param ... Passed to [rangerts::rangerts()].
#' @return The fitted `rangerts` object, with the block length used in
#'   `$block.size.used`.
#' @keywords internal
#' @export
fit_rangerts_ts <- function(x, y, block.size = 10L, ...) {
  n <- NROW(x)
  bs <- as.integer(min(block.size, max(n - 1L, 2L)))
  fit <- rangerts::rangerts(x = x, y = y, block.size = bs, ...)
  fit$block.size.used <- bs
  fit
}
