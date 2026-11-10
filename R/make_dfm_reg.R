#' Register DFM Regression Model with parsnip
#'
#' Registers the \code{dfm_reg} model specification with the parsnip
#' model environment. Called automatically during package load via
#' \code{.onLoad}. Users typically do not need to call this directly.
#'
#' @return Called for its side effects (model registration). Returns invisibly.
#' @export
#'
make_dfm_reg <- function(){

  if (!"dfm_reg" %in% parsnip::get_model_env()$models) {
    parsnip::set_new_model("dfm_reg")
  }
  
  # Register mode and engine
  parsnip::set_model_mode(model = "dfm_reg", mode = "regression")
  parsnip::set_model_engine("dfm_reg", mode = "regression", eng = "dfms")
  parsnip::set_dependency("dfm_reg", eng = "dfms", pkg = "IMFNow", mode = "regression")
  
  # Add number of factors (r)
  parsnip::set_model_arg(
    model = "dfm_reg",
    eng = "dfms",
    parsnip = "factors",
    original = "r",
    func = list(pkg = "dials", fun = "window_size", range = c(1L, 5L)),
    has_submodel = FALSE
  )
  
  # Add number of lags (p)
  parsnip::set_model_arg(
    model = "dfm_reg",
    eng = "dfms",
    parsnip = "lags",
    original = "p",
    func = list(pkg = "dials", fun = "window_size", range = c(1L, 4L)),
    has_submodel = FALSE
  )
  
  # Fit method
  parsnip::set_fit(
    model = "dfm_reg",
    eng = "dfms",
    mode = "regression",
    value = list(
      interface = "formula",
      data = c(formula = "formula", data = "data"),
      protect = c("formula","data"),
      func = c(pkg = "IMFNow", fun = "dfm_fit"),
      defaults = list()
    )
  )
  
  # Encoding
  parsnip::set_encoding(
    model = "dfm_reg",
    eng = "dfms",
    mode = "regression",
    options = list(
      predictor_indicators = "none",
      compute_intercept = TRUE,
      remove_intercept = TRUE,
      allow_sparse_x = TRUE
    )
  )
  
  # Prediction: numeric object
  parsnip::set_pred(
    model = "dfm_reg",
    eng = "dfms",
    mode = "regression",
    type = "numeric",
    value = list(
      pre = NULL,
      post = function(x, object){
        tibble::as_tibble_col(x, column_name = ".pred")
      },
      func = c(pkg = "IMFNow", fun = "predict_dfm"),
      args = list(
        dfm_object_fit = quote(object),
        new_data = quote(new_data)
      )
    )
  )
  
  # Optional: add tunable engine args
  dfms_engine_args <-
    tibble::tibble(
      name = c("r", "p"),
      call_info = list(
        list(pkg = "dials", fun = "window_size"),
        list(pkg = "dials", fun = "window_size")
      ),
      source = "model_spec",
      component = "dfm_reg",
      component_id = "engine"
    )
  
  tunable.dfm_reg <- function(x, ...) {
    res <- NextMethod()
    add_eng <- utils::getFromNamespace("add_engine_parameters", "parsnip")
    res <- add_eng(res, dfms_engine_args)
  }
  
}