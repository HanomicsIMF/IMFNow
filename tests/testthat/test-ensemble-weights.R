# The weights of the Ensemble (`.ensemble_weights()`, 0.0.9.3): the
# normalised inverse cross-validated loss, the normalised metric for
# the concordance metrics, and the documented fact that near-tied losses give
# near-equal weights.

test_that(".ensemble_weights() is the normalised inverse loss for an error metric", {
  w <- .ensemble_weights(c(1, 2, 4), "rmse")
  expect_equal(w, c(4, 2, 1) / 7)
  expect_equal(sum(w), 1)
  expect_equal(.ensemble_weights(c(0.5, 0.5), "mae"), c(0.5, 0.5))
  # a loss of zero or below receives no weight; the others are renormalised
  expect_equal(.ensemble_weights(c(0, 1, 3), "rmse"), c(0, 3, 1) / 4)
  expect_equal(.ensemble_weights(c(-1, 2), "huber_loss"), c(0, 1))
  # no positive loss: equal weights
  expect_equal(.ensemble_weights(c(0, 0, 0), "rmse"), rep(1 / 3, 3))
})

test_that(".ensemble_weights() is the normalised metric for a concordance metric", {
  expect_equal(.ensemble_weights(c(0.9, 0.6), "ccc"), c(0.6, 0.4))
  expect_equal(.ensemble_weights(c(0.8, 0.2, 0), "rsq"), c(0.8, 0.2, 0))
  # a concordance of zero or below receives no weight
  expect_equal(.ensemble_weights(c(-0.3, 0.5, 0.5), "ccc"), c(0, 0.5, 0.5))
  expect_equal(.ensemble_weights(c(-0.3, -0.1), "rsq"), c(0.5, 0.5))
})

test_that("near-tied losses give near-equal weights, as the help page says", {
  # losses within a third of each other (a typical spread of a suite):
  # every weight within a few percent of 1/m
  loss <- c(1, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.32)
  w <- .ensemble_weights(loss, "rmse")
  expect_true(all(abs(w - 1 / 8) < 0.025))
  expect_lt(max(w), 0.15); expect_gt(min(w), 0.10)
  expect_true(all(diff(w) < 0))                          # the smaller loss, the larger weight
  # one model far from the rest (a broken model) still gets a twentieth
  # or so under inverse loss, which is why the cross-validation guard exists
  w2 <- .ensemble_weights(c(rep(1, 7), 6), "rmse")
  expect_lt(w2[8], 0.03); expect_equal(w2[8] * 6, w2[1])
})
