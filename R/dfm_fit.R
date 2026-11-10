#' Fit a Dynamic Factor Model (DFM) using a formula interface
#'
#' This function parses a formula and dataset to extract the dependent and independent variables,
#' then fits a Dynamic Factor Model using the \code{dfms::DFM} function. Additional arguments can be passed
#' to customize the DFM estimation.
#'
#' @param formula An object of class \code{formula}, specifying the model structure. Use \code{y ~ .} to include all other variables as predictors.
#' @param data A data frame containing the variables referenced in the formula.
#' @param r Integer. The number of latent factors to estimate.
#' @param p Integer. The number of lags to include in the model.
#' @param ... Additional arguments passed to \code{dfms::DFM}, such as \code{tol} or \code{max.iter}.
#'
#' @return A \code{DFM} object returned by \code{dfms::DFM}, containing estimated factors and model parameters.
#'   The attribute \code{"imfnow"} stores what \code{\link{predict_dfm}} needs to
#'   condition a nowcast on newly observed predictor rows: \code{r}, \code{p},
#'   the extra \code{DFM} arguments, the training matrix (target first) and the
#'   variable names.
#'
#' @examples
#' \dontrun{
#'   data <- data.frame(y = rnorm(100), x1 = rnorm(100), x2 = rnorm(100))
#'   dfm_fit(y ~ ., data, r = 2, p = 1, tol = 1e-4, max.iter = 500)
#' }
#'
#' @export
dfm_fit <- function(formula, data, r, p, ...){
  y_name <- as.character(formula[[2]])
  if(identical(as.character(formula[[3]]), ".")){
    x_names <- names(data)[!(names(data) %in% c(y_name,"date"))]
  } else {
    x_names <- attr(stats::terms(formula, data = data), "term.labels")
  }
  X  <- data[, c(y_name, x_names)]

  fitted_model <- dfms::DFM(X, r, p, ...)

  attr(fitted_model, "imfnow") <- list(
    r       = r,
    p       = p,
    dots    = list(...),
    X_train = as.matrix(X),
    y_name  = y_name,
    x_names = x_names
  )

  return(fitted_model)
}
