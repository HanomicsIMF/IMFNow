# =============================================================================
# Tests for concurrent jackknife calibration in extract_all_results()
# =============================================================================
# The calibration executes the independent jackknife calibration windows concurrently
# when the caller has an active multi-worker future plan, without changing the
# statistical procedure, the per-fit seeding, the error semantics, or the
# public output. IMFNow never creates or modifies the user's future plan.
#
# The fixture includes RF (rangerts) deliberately: its engine seed is drawn
# from R's RNG at fit time (`seed = sample.int(1e5, 1)` in the fit encoding),
# so the serial-vs-multisession equality tests fail if parallel workers run
# the per-fit set.seed() calls under a different RNG kind than the calling
# session (the future.seed = TRUE L'Ecuyer-CMRG switch). glmnet and kknn
# cover the deterministic, RNG-free engines. Cubist is deliberately avoided
# because of its separately tracked independent-run nondeterminism. Every
# test that touches the future plan or the RNG kind restores the caller's
# state on exit.

# --- Helper: one shared minimal fit for the integration tests ----------------

.par_cache <- new.env(parent = emptyenv())

get_parallel_fit <- function() {
  if (is.null(.par_cache$fit)) {
    set.seed(42)
    n <- 40
    dates <- seq(as.Date("2010-01-01"), by = "quarter", length.out = n)
    gdp   <- cumsum(rnorm(n, 0.5, 1))

    # 15 noise predictors on top of cpi/ip so every value in the rangerts
    # mtry tuning range (1-15) is valid and no RF configuration fails.
    noise <- as.data.frame(matrix(rnorm(n * 15), nrow = n))
    names(noise) <- sprintf("x%02d", seq_len(15))

    df <- data.frame(
      date = dates,
      gdp  = gdp,
      cpi  = rnorm(n, 2, 0.3),
      ip   = rnorm(n, 50, 5),
      noise
    )
    df$gdp[n] <- NA

    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)

    .par_cache$fit <- suppressWarnings(
      macroNowcast(
        formula      = gdp ~ .,
        data         = df,
        models_list  = .extended_models[c("Elast", "KNN", "RF")],
        grid_levels  = 5,
        cv_param     = list(reps = 5),
        compute_shap = FALSE,
        seed         = 42
      )
    )
  }
  .par_cache$fit
}

get_serial_result <- function() {
  if (is.null(.par_cache$seq)) {
    fit <- get_parallel_fit()
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    future::plan(future::sequential)
    .par_cache$seq <- suppressWarnings(extract_all_results(fit))
  }
  .par_cache$seq
}

skip_if_no_multisession <- function() {
  skip_if(future::availableCores() < 2,
          "needs at least 2 cores for multisession")
}

skip_if_no_mocking <- function() {
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat")),
              "testthat::local_mocked_bindings unavailable (< 3.1.7)")
}

# =============================================================================
# Test A + F: sequential plan keeps the serial pathway, no future machinery
# =============================================================================

test_that("sequential future plan uses the serial jackknife pathway", {
  skip_on_cran()
  skip_if_no_mocking()
  fit <- get_parallel_fit()

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)

  # If the parallel branch were entered, this mock would abort the call.
  testthat::local_mocked_bindings(
    future_lapply = function(...) stop("parallel path dispatched under sequential plan"),
    .package = "future.apply"
  )

  res <- suppressWarnings(extract_all_results(fit))
  expect_s3_class(res, "data.frame")
  expect_true("Ensemble" %in% unique(res$.model_desc))
})

test_that("IMFNow never calls future::plan() internally", {
  fn_txt <- vapply(
    list(IMFNow::extract_all_results,
         IMFNow:::.jk_window_predictions,
         IMFNow::macroNowcast,
         IMFNow::outputNowcast),
    function(f) paste(deparse(f), collapse = "\n"), character(1))
  expect_false(any(grepl("future::plan", fn_txt, fixed = TRUE)))
  expect_false(any(grepl("makeCluster", fn_txt, fixed = TRUE)))
})

# =============================================================================
# Test B + J: serial vs genuine multisession equivalence (PSOCK workers)
# =============================================================================
# Regression test for the RNG-kind discrepancy: the fixture contains RF
# (rangerts), whose engine seed is drawn from R's RNG at fit time. Without
# the caller-RNG-kind adoption inside .jk_window_predictions, the per-fit
# set.seed() calls seed L'Ecuyer-CMRG in future.seed = TRUE workers instead
# of the caller's Mersenne-Twister, RF window fits diverge deterministically,
# and this equality fails.

test_that("multisession jackknife output equals sequential output", {
  skip_on_cran()
  skip_if_no_multisession()
  fit     <- get_parallel_fit()
  res_seq <- get_serial_result()

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  started <- tryCatch({
    future::plan(future::multisession, workers = 2)
    TRUE
  }, error = function(e) FALSE)
  skip_if_not(started, "multisession workers could not be launched")

  res_par <- suppressWarnings(extract_all_results(fit))
  .par_cache$par <- res_par

  expect_equal(res_par, res_seq, tolerance = 1e-10)
})

# =============================================================================
# Export-size check (0.0.8.3): an export
# above a finite future.globals.maxSize runs the windows sequentially with
# a warning instead of failing at dispatch.
# =============================================================================

test_that(".export_within_limit() and .export_size() behave", {
  expect_true(IMFNow:::.export_within_limit(10, Inf))
  expect_true(IMFNow:::.export_within_limit(10, NULL))
  expect_true(IMFNow:::.export_within_limit(NA_real_, 5))
  expect_true(IMFNow:::.export_within_limit(5, 5))
  expect_false(IMFNow:::.export_within_limit(6, 5))
  expect_gt(IMFNow:::.export_size(list(1:1000, "a")), 4000)
  expect_equal(IMFNow:::.format_bytes(3 * 1024^2), "3.0 MB")
  expect_equal(IMFNow:::.format_bytes(Inf), "Inf")
})

test_that("an export above future.globals.maxSize runs the windows sequentially, with a warning, same result", {
  skip_on_cran()
  skip_if_no_multisession()
  skip_if_no_mocking()
  fit     <- get_parallel_fit()
  res_seq <- get_serial_result()

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  started <- tryCatch({
    future::plan(future::multisession, workers = 2)
    TRUE
  }, error = function(e) FALSE)
  skip_if_not(started, "multisession workers could not be launched")

  old_opt <- options(future.globals.maxSize = 1024)
  on.exit(options(old_opt), add = TRUE)
  # the parallel path must not be entered
  testthat::local_mocked_bindings(
    future_lapply = function(...) stop("parallel path dispatched above the export limit"),
    .package = "future.apply"
  )
  warns <- character(0)
  res <- withCallingHandlers(
    extract_all_results(fit),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("exceeds future.globals.maxSize", warns)))
  expect_true(any(grepl("run sequentially", warns)))
  expect_equal(res, res_seq, tolerance = 1e-10)
})

# =============================================================================
# Test C: results are restored to chronological window order even when the
# mapping mechanism returns windows out of order
# =============================================================================

test_that("out-of-order window completion does not change the result", {
  skip_on_cran()
  skip_if_no_mocking()
  fit     <- get_parallel_fit()
  res_seq <- get_serial_result()

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)

  # Pretend a 2-worker plan is active, and simulate an adversarial backend
  # that returns the window results in reverse completion order.
  testthat::local_mocked_bindings(
    nbrOfWorkers = function(...) 2L,
    .package = "future"
  )
  testthat::local_mocked_bindings(
    future_lapply = function(X, FUN, ...,
                             future.seed = NULL, future.scheduling = NULL) {
      rev(lapply(X, FUN, ...))
    },
    .package = "future.apply"
  )

  res_scrambled <- suppressWarnings(extract_all_results(fit))
  expect_equal(res_scrambled, res_seq, tolerance = 1e-10)
})

# =============================================================================
# Test D: parallel runs are reproducible and emit no future RNG warnings
# =============================================================================

test_that("repeated multisession runs are identical and RNG-clean", {
  skip_on_cran()
  skip_if_no_multisession()
  fit <- get_parallel_fit()
  skip_if(is.null(.par_cache$par), "first multisession run not available")

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  started <- tryCatch({
    future::plan(future::multisession, workers = 2)
    TRUE
  }, error = function(e) FALSE)
  skip_if_not(started, "multisession workers could not be launched")

  rng_warnings <- character(0)
  res_par2 <- withCallingHandlers(
    suppressWarnings(extract_all_results(fit)),
    warning = function(w) {
      if (grepl("UNRELIABLE|future\\.seed", conditionMessage(w))) {
        rng_warnings <<- c(rng_warnings, conditionMessage(w))
      }
      invokeRestart("muffleWarning")
    }
  )

  expect_length(rng_warnings, 0)
  expect_equal(res_par2, .par_cache$par, tolerance = 1e-10)
})

# =============================================================================
# Test RNG-1: .with_rng_kind switches to the caller's kind and restores the
# worker's full prior RNG state, including on error
# =============================================================================

test_that(".with_rng_kind adopts the requested kind and restores prior state", {
  old_k <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old_k)), add = TRUE)

  # Expected draws under each kind, computed by explicit switching
  RNGkind("Mersenne-Twister"); set.seed(1234)
  draw_mt <- sample.int(10^5, 1)
  RNGkind("L'Ecuyer-CMRG");    set.seed(1234)
  draw_cmrg <- sample.int(10^5, 1)
  expect_false(draw_mt == draw_cmrg)  # the two streams genuinely differ

  # Session under MT (as in a caller session); ask for CMRG inside
  RNGkind("Mersenne-Twister"); set.seed(99)
  before_seed <- get(".Random.seed", envir = globalenv())
  cmrg_spec <- c("L'Ecuyer-CMRG", old_k[2], if (length(old_k) >= 3) old_k[3])

  out <- IMFNow:::.with_rng_kind(cmrg_spec, {
    k <- RNGkind()[1]
    set.seed(1234)
    list(kind = k, draw = sample.int(10^5, 1))
  })
  expect_identical(out$kind, "L'Ecuyer-CMRG")
  expect_identical(out$draw, draw_cmrg)
  # Full prior state restored: kind AND stream position
  expect_identical(RNGkind()[1], "Mersenne-Twister")
  expect_identical(get(".Random.seed", envir = globalenv()), before_seed)

  # Restoration also on error
  expect_error(IMFNow:::.with_rng_kind(cmrg_spec, stop("boom")), "boom")
  expect_identical(RNGkind()[1], "Mersenne-Twister")
  expect_identical(get(".Random.seed", envir = globalenv()), before_seed)

  # Matching kind: nothing is touched (the sequential no-op path)
  out2 <- IMFNow:::.with_rng_kind(RNGkind(), RNGkind()[1])
  expect_identical(out2, "Mersenne-Twister")
  expect_identical(get(".Random.seed", envir = globalenv()), before_seed)
})

# =============================================================================
# Test RNG-2: non-default caller RNG kind is preserved, serial == parallel
# =============================================================================

get_serial_cmrg_result <- function() {
  if (is.null(.par_cache$seq_cmrg)) {
    fit <- get_parallel_fit()
    old_k <- RNGkind()
    old_plan <- future::plan()
    on.exit({
      future::plan(old_plan)
      do.call(RNGkind, as.list(old_k))
    }, add = TRUE)
    future::plan(future::sequential)
    RNGkind("L'Ecuyer-CMRG")
    .par_cache$seq_cmrg <- suppressWarnings(extract_all_results(fit))
    # Recorded before the kind is restored: the sequential path must leave
    # the caller's (non-default) RNG kind in place.
    .par_cache$kind_after_cmrg_serial <- RNGkind()[1]
  }
  .par_cache$seq_cmrg
}

test_that("a non-default caller RNG kind gives serial == multisession", {
  skip_on_cran()
  skip_if_no_multisession()
  fit          <- get_parallel_fit()
  res_seq_cmrg <- get_serial_cmrg_result()

  old_k <- RNGkind()
  old_plan <- future::plan()
  on.exit({
    future::plan(old_plan)
    do.call(RNGkind, as.list(old_k))
  }, add = TRUE)
  started <- tryCatch({
    future::plan(future::multisession, workers = 2)
    TRUE
  }, error = function(e) FALSE)
  skip_if_not(started, "multisession workers could not be launched")

  RNGkind("L'Ecuyer-CMRG")
  res_par_cmrg <- suppressWarnings(extract_all_results(fit))

  expect_equal(res_par_cmrg, res_seq_cmrg, tolerance = 1e-10)
})

test_that("the caller's RNG kind is honoured, not hard-coded", {
  skip_on_cran()
  fit          <- get_parallel_fit()
  res_seq_mt   <- get_serial_result()
  res_seq_cmrg <- get_serial_cmrg_result()

  # RF fits draw their engine seed from R's RNG, so a caller who selects
  # L'Ecuyer-CMRG legitimately gets different RF results than under
  # Mersenne-Twister -- in serial and parallel alike. A fix that hard-coded
  # Mersenne-Twister would erase this difference.
  rf_mt   <- res_seq_mt[res_seq_mt$.model_desc == "normalized_RF", ]
  rf_cmrg <- res_seq_cmrg[res_seq_cmrg$.model_desc == "normalized_RF", ]
  expect_false(isTRUE(all.equal(rf_mt$.pred_lower, rf_cmrg$.pred_lower,
                                tolerance = 1e-10)))

  # The RNG-free engine is invariant to the caller's kind
  el_mt   <- res_seq_mt[res_seq_mt$.model_desc == "normalized_Elast", ]
  el_cmrg <- res_seq_cmrg[res_seq_cmrg$.model_desc == "normalized_Elast", ]
  expect_equal(el_cmrg$.pred, el_mt$.pred, tolerance = 1e-10)
})

test_that("the sequential path never changes the caller's RNG kind", {
  skip_on_cran()
  invisible(get_serial_cmrg_result())
  expect_identical(.par_cache$kind_after_cmrg_serial, "L'Ecuyer-CMRG")
})

# =============================================================================
# Test E: window-fit failures keep the serial error semantics
# =============================================================================

test_that("failed window fits degrade to NA scores instead of aborting", {
  skip_on_cran()
  skip_if_no_mocking()
  fit    <- get_parallel_fit()
  n_full <- nrow(stats::na.omit(fit$data_nowcast))

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)

  # Fail every fit on a sub-full-sample training set: that is exactly the
  # jackknife windows (expanding samples < n_full rows), while the initial
  # full-sample refits, the modeltime calibration, and the full-sample
  # pseudo-population pass are untouched. Legacy semantics: all windows
  # yield NA/NULL, conformity scores stay empty, and the intervals fall
  # back without aborting the extraction.
  real_fit <- parsnip::fit
  testthat::local_mocked_bindings(
    fit = function(object, ...) {
      dots <- list(...)
      d <- if (length(dots) > 0) dots[[1]] else NULL
      if (is.data.frame(d) && nrow(d) < n_full) {
        stop("forced window fit failure")
      }
      real_fit(object, ...)
    },
    .package = "parsnip"
  )

  res <- suppressWarnings(extract_all_results(fit))
  expect_s3_class(res, "data.frame")
  expect_identical(names(res),
                   c(".model_desc", "date", ".pred",
                     ".pred_lower", ".pred_upper", "conf_level"))
  expect_true(all(is.finite(res$.pred)))
})

# =============================================================================
# Test G: the split-conformal branch never dispatches the parallel path
# =============================================================================

test_that("conf_method = 'split' does not use the jackknife parallel path", {
  skip_on_cran()
  skip_if_no_mocking()
  fit <- get_parallel_fit()

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)

  if (is.null(.par_cache$split_seq)) {
    .par_cache$split_seq <- suppressWarnings(
      extract_all_results(fit, conf_method = "split"))
  }

  # Pretend a multi-worker plan is active; the split branch must still never
  # touch the jackknife mapping mechanism.
  testthat::local_mocked_bindings(
    nbrOfWorkers = function(...) 2L,
    .package = "future"
  )
  testthat::local_mocked_bindings(
    future_lapply = function(...) stop("split branch dispatched the parallel path"),
    .package = "future.apply"
  )

  res_split <- suppressWarnings(extract_all_results(fit, conf_method = "split"))
  expect_equal(res_split, .par_cache$split_seq, tolerance = 1e-10)
})

# =============================================================================
# Test H: both individual interval modes agree between serial and parallel
# =============================================================================

test_that("individual_multiplicative = TRUE agrees between serial and parallel", {
  skip_on_cran()
  skip_if_no_multisession()
  fit <- get_parallel_fit()

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)

  future::plan(future::sequential)
  res_mult_seq <- suppressWarnings(
    extract_all_results(fit, individual_multiplicative = TRUE))

  started <- tryCatch({
    future::plan(future::multisession, workers = 2)
    TRUE
  }, error = function(e) FALSE)
  skip_if_not(started, "multisession workers could not be launched")

  res_mult_par <- suppressWarnings(
    extract_all_results(fit, individual_multiplicative = TRUE))

  expect_equal(res_mult_par, res_mult_seq, tolerance = 1e-10)
  # Point forecasts are invariant to the interval mode
  expect_equal(res_mult_par$.pred, get_serial_result()$.pred, tolerance = 1e-10)
})

# =============================================================================
# Test I: public output structure unchanged under parallel execution
# =============================================================================

test_that("parallel execution keeps the six-column public structure", {
  skip_on_cran()
  fit <- get_parallel_fit()
  res <- if (!is.null(.par_cache$par)) .par_cache$par else get_serial_result()

  expect_identical(names(res),
                   c(".model_desc", "date", ".pred",
                     ".pred_lower", ".pred_upper", "conf_level"))
  expect_setequal(unique(res$conf_level), c(0.80, 0.90, 0.95, 0.99))
  for (cl in unique(res$conf_level)) {
    descs <- unique(res$.model_desc[res$conf_level == cl])
    expect_true(all(fit$table_all_ranked$data$wflow_id %in% descs))
    expect_true("Ensemble" %in% descs)
  }
})
