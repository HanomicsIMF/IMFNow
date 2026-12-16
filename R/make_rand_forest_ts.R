#' Register Random Forest Time Series Model with parsnip
#'
#' Registers the \code{rand_forest_ts} model specification with the parsnip
#' model environment. Called automatically during package load via
#' \code{.onLoad}. Users typically do not need to call this directly.
#'
#' @return Called for its side effects (model registration). Returns invisibly.
#' @export
#'
make_rand_forest_ts <- function(){

  ## First create function to tune the block-size for the moving bootstrap
  block_size <- function(range = c(10L, 30L), trans = NULL){
    dials::new_quant_param(
      type = "integer",
      range = range,
      inclusive = c(TRUE, TRUE),
      trans = trans,
      label = c(block_size = "Block size"),
      finalize = NULL
    )
  }

  if (!"rand_forest_ts" %in% parsnip::get_model_env()$models) {
    parsnip::set_new_model("rand_forest_ts")
  }
  parsnip::set_model_mode(model = "rand_forest_ts", mode = "regression")
  parsnip::set_model_engine("rand_forest_ts",mode = "regression", eng = "rangerts")
  parsnip::set_dependency("rand_forest_ts", eng = "rangerts", pkg = "rangerts", mode = "regression")

  # Add mtry
  parsnip::set_model_arg(
    model = "rand_forest_ts",
    eng = "rangerts",
    parsnip = "mtry",
    original = "mtry",
    func =  list(pkg = "dials", fun = "mtry", range = c(1L,15L)),
    has_submodel = FALSE
  )

  # Add num.trees
  parsnip::set_model_arg(
    model = "rand_forest_ts",
    eng = "rangerts",
    parsnip = "trees",
    original = "num.trees",
    func =  list(pkg = "dials", fun = "trees"),
    has_submodel = FALSE
  )

  # Add block size
  parsnip::set_model_arg(
    model = "rand_forest_ts",
    eng = "rangerts",
    parsnip = "block_size",
    original = "block.size",
    func = list(pkg = "dials", fun = "window_size", range = c(10,30)),
    has_submodel = FALSE
  )

  parsnip::set_fit(
    model = "rand_forest_ts",
    eng = "rangerts",
    mode = "regression",
    value = list(
      interface = "data.frame",
      data = c(x = "x", y = "y", weights = "case.weights"),
      protect = c("x", "y", "weights"),
      # fit_rangerts_ts() caps the block at the training rows (see its help)
      func = c(pkg = "IMFNow", fun = "fit_rangerts_ts"),
      defaults =
        list(
          num.threads = 1,
          verbose = FALSE,
          bootstrap.ts = "moving",
          seed = rlang::expr(sample.int(10 ^ 5, 1))
        )
    )
  )

  parsnip::set_encoding(
    model = "rand_forest_ts",
    eng = "rangerts",
    mode = "regression",
    options = list(
      predictor_indicators = "none",
      compute_intercept = FALSE,
      remove_intercept = FALSE,
      allow_sparse_x = TRUE
    )
  )

  parsnip::set_pred(
    model = "rand_forest_ts",
    eng = "rangerts",
    mode = "regression",
    type = "numeric",
    value = list(
      pre = NULL,
      post = function(results, object)
        results$predictions,
      func = c(fun = "predict"),
      args =
        list(
          object = quote(object$fit),
          data = quote(new_data),
          type = "response",
          seed = rlang::expr(sample.int(10 ^ 5, 1)),
          verbose = FALSE
        )
    )
  )

  # set_pred(
  #   model = "rand_forest_ts",
  #   eng = "rangerts",
  #   mode = "regression",
  #   type = "conf_int",
  #   value = list(
  #     pre = NULL,
  #     post = NULL,
  #     func = c(fun = "ranger_confint"),
  #     args =
  #       list(
  #         object = quote(object),
  #         new_data = quote(new_data),
  #         seed = expr(sample.int(10^5, 1))
  #       )
  #   )
  # )

  parsnip::set_pred(
    model = "rand_forest_ts",
    eng = "rangerts",
    mode = "regression",
    type = "raw",
    value = list(
      pre = NULL,
      post = NULL,
      func = c(fun = "predict"),
      args =
        list(
          object = quote(object$fit),
          data = quote(new_data),
          seed = rlang::expr(sample.int(10 ^ 5, 1))
        )
    )
  )

  rangerts_engine_args <-
    tibble::tibble(
      name = c(
        "regularization.factor",
        "regularization.usedepth",
        "alpha",
        "minprop",
        "splitrule",
        "num.random.splits"
      ),
      call_info = list(
        list(pkg = "dials", fun = "regularization_factor"),
        list(pkg = "dials", fun = "regularize_depth"),
        list(pkg = "dials", fun = "significance_threshold"),
        list(pkg = "dials", fun = "lower_quantile"),
        list(pkg = "dials", fun = "splitting_rule"),
        list(pkg = "dials", fun = "num_random_splits")
      ),
      source = "model_spec",
      component = "rand_forest_ts",
      component_id = "engine"
    )

  tunable.rand_forest_ts <- function(x, ...) {
    res <- NextMethod()
    add_eng <- utils::getFromNamespace("add_engine_parameters", "parsnip")
    res <- add_eng(res, rangerts_engine_args)
  }

}
