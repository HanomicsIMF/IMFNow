#' Cross-validation plan for tuning models
#'
#' This function creates slices of the sample for cross-validating the choice of tuning parameters
#'
#' @param data_train A \code{tibble} which contains the training sample.
#' @param reps Number of replications for the block bootstrap. Default o `99`.
#' @param block_size Size of the block for bootstrapping. Default to `NULL`.
#' @param depvar Name of the dependent variable. When `block_size` is `NULL`, the optimal block length is determined from this variable using `np::b.star`. Default to `NULL` (uses all numeric columns).
#'
#' @return An \code{rsample} object which contains all the slicings of the data.
#' @export
#'
cv_plan_custom <- function(data_train, reps = 99, block_size = NULL, depvar = NULL){

  n_obs <- nrow(data_train)
  
  max_block_size <- floor(n_obs / 4)

  if(is.null(block_size)){
    # Optimal block length via Patton, Politis & White (2009), as in np::b.star.
    # Applied to the dependent variable to capture its serial dependence structure.
    if(!is.null(depvar) && depvar %in% names(data_train)){
      y_series <- data_train[[depvar]]
      y_series <- y_series[!is.na(y_series)]
    } else {
      y_series <- NULL
    }

    if(!is.null(y_series) && length(y_series) > 1 && requireNamespace("np", quietly = TRUE)){
      b_star_vec <- np::b.star(y_series, round = TRUE)
      # b_star_vec: 1 x 2; col 1 = BstarSB (stationary bootstrap), col 2 =
      # BstarCB (circular bootstrap). The scheme below is a circular block
      # bootstrap (fixed-length blocks with index wrapping), so use BstarCB.
      block_size <- max(ceiling(b_star_vec[1, 2]), 4)
    } else if(requireNamespace("np", quietly = TRUE)){
      numeric_data <- as.matrix(dplyr::select(data_train, where(is.numeric)))
      if(ncol(numeric_data) > 0){
        b_star_matrix <- np::b.star(numeric_data, round = TRUE)
        block_size <- max(ceiling(stats::median(b_star_matrix[, 2])), 4)
      } else {
        block_size <- max(ceiling(2.5 * n_obs^(1/3)), 4)
      }
    } else {
      block_size <- max(ceiling(2.5 * n_obs^(1/3)), 4)
    }
  }

  # Cap block_size to 1/4 of sample size to ensure enough blocks for resampling
  block_size <- min(block_size, max_block_size)

  # Assessment size: use block_size observations, but at least 2 (for CCC) and at most block_size
  assess_size <- min(block_size, 4)

  block_num <- rbind(c(1:block_size), matrix(1, nrow = n_obs - 1, ncol = block_size, byrow = TRUE))
  block_num <- apply(block_num, 2, cumsum)
  block_num <- ifelse(block_num > n_obs, block_num - n_obs, block_num)

  all_blocks <- 1:n_obs

  out1 <- matrix(rep(NA, n_obs * reps), nrow = n_obs, ncol = reps)
  for (bb in 1:reps) {
    # Hold aside one random block for the assessment portion
    held_block <- sample(all_blocks, 1)

    # Remove all blocks that contain any of the assessment observations
    block_tbr  <- c((held_block - (assess_size - 1)):(held_block + block_size - 1))
    block_tbr[block_tbr <= 0] <- block_tbr[block_tbr <= 0] + n_obs
    block_tbr[block_tbr >= n_obs + 1] <- block_tbr[block_tbr >= n_obs + 1] - n_obs

    remaining  <- setdiff(all_blocks, block_tbr)

    # Sample from remaining blocks to fill the training portion
    sample_ind    <- sample(remaining, size = n_obs - block_size + 1, replace = TRUE)
    ind_train_row <- c(block_num[sample_ind, ])

    # Fill the last assess_size positions with observations from the held-aside block
    held_obs   <- block_num[held_block, ]
    out1[, bb] <- c(ind_train_row[1:(n_obs - assess_size)], tail(held_obs, assess_size))
  }

  data_cv_scheme <- do.call(rbind, lapply(1:reps, function(j) data_train[out1[, j], ]))
  data_cv_scheme$date <- seq(as.Date("1900-01-01", format = "%Y-%m-%d"),
                             by = "quarter", length.out = nrow(data_cv_scheme))

  initial    <- n_obs - assess_size
  assess     <- assess_size
  skip       <- nrow(data_train)
  cumulative <- FALSE
  
  resampling_strategy <- data_cv_scheme %>%
    timetk::time_series_cv(
      initial = initial,
      assess = assess,
      skip = skip,
      cumulative = cumulative
    )

  return(resampling_strategy)

}
