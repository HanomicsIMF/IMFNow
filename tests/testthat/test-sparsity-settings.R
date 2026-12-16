# =============================================================================
# The sparsity settings the default Elast and PLS are tuned over (0.0.8.3):
# the ranges documented in ?macroNowcast ("Sparsity of
# the Elastic Net and PLS") pinned against parsnip, dials and plsmod, so
# that a change in those packages surfaces here.
# =============================================================================

.param <- function(ps, id) ps$object[[match(id, ps$id)]]

test_that("the default Elastic Net is tuned over penalty 1e-10 to 1 (log scale) and mixture 0.05 to 1", {
  ps  <- hardhat::extract_parameter_set_dials(.default_models$Elast)
  pen <- .param(ps, "penalty")
  mix <- .param(ps, "mixture")
  expect_equal(unname(unlist(pen$range)), c(-10, 0))      # log10 scale
  expect_equal(pen$trans$name, "log-10")
  expect_equal(unname(unlist(mix$range)), c(0.05, 1))
})

test_that("the default PLS is tuned over 1 to 4 components and a predictor share in (0, 1]", {
  ps <- hardhat::extract_parameter_set_dials(.default_models$PLS)
  x  <- as.data.frame(matrix(rnorm(20 * 10), 20, 10))     # ten predictors
  fin <- dials::finalize(ps, x = x)
  nc  <- .param(fin, "num_comp")
  pp  <- .param(fin, "predictor_prop")
  expect_equal(unname(unlist(nc$range)), c(1, 4))         # not the number of predictors
  expect_equal(unname(unlist(pp$range)), c(0, 1))
  expect_equal(unname(pp$inclusive), c(FALSE, TRUE))
})

test_that("PLS keeps ceiling(predictor_prop * p) predictors per component, never fewer than one", {
  skip_on_cran()
  set.seed(1)
  d <- as.data.frame(matrix(rnorm(30 * 10), 30, 10)); names(d) <- sprintf("x%02d", 1:10)
  d$y <- rnorm(30)
  fit_at <- function(prop) {
    spec <- parsnip::pls(num_comp = 2, predictor_prop = prop) %>%
      parsnip::set_engine("mixOmics") %>% parsnip::set_mode("regression")
    parsnip::fit(spec, y ~ ., data = d)$fit
  }
  expect_equal(fit_at(0.01)$keepX, c(1, 1))
  expect_equal(fit_at(0.55)$keepX, c(6, 6))
  expect_equal(fit_at(1)$keepX, c(10, 10))
})
