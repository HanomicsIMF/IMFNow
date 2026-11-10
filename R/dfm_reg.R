#' Create a Dynamic Factor Model Specification for Regression
#'
#' Constructs a model specification for a dynamic factor model (DFM) using the `parsnip` framework.
#' This function is designed for regression tasks and allows customization of the number of factors
#' and lag structure.
#'
#' @param mode Character string indicating the model mode. Defaults to `"regression"`.
#' @param engine Character string specifying the computational engine. Defaults to `"dfms"`.
#' @param factors Optional expression indicating the number of latent factors to include in the model.
#' @param lags Optional expression specifying the number of lags to include in the factor dynamics.
#'
#' @return A `parsnip` model specification object of class `"dfm_reg"`.
#'
#' @examples
#' dfm_reg()
#' dfm_reg(factors = 3, lags = 2)
#'
#' @export
#' 

dfm_reg <- function(mode = "regression", engine = "dfms", factors = NULL, lags = NULL) {
  
  # Capture arguments
  args <- list(
    factors = rlang::enquo(factors),
    lags    = rlang::enquo(lags)
  )
  
  parsnip::new_model_spec(
    "dfm_reg",
    args     = args,
    eng_args = NULL,
    mode     = mode,
    method   = NULL,
    engine = engine,
    user_specified_engine = !missing(engine)
  )
}

# ------------------------------------------------------------------------------

#' @method update dfm_reg
#'
#' @export
#'
update.dfm_reg <-
  function(object,
           parameters = NULL,
           factors = NULL, lags = NULL,
           fresh = FALSE, ...) {

    args <- list(
      factors = rlang::enquo(factors),
      lags    = rlang::enquo(lags)
    )

    parsnip::update_spec(
      object = object,
      parameters = parameters,
      args_enquo_list = args,
      fresh = fresh,
      cls = "dfm_reg",
      ...
    )
  }

# ------------------------------------------------------------------------------

#' @export
check_args.dfm_reg <- function(object, call = rlang::caller_env()) {

  invisible(object)
}
