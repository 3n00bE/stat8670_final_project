#' Gradient descent for exponential decay regression
#'
#' Fit C0 * exp(-k * t) by independently implemented gradient descent.
#' A batch_size equal to length(t) uses full-batch GD; a smaller value
#' uses randomly shuffled mini-batches, including the final remainder.
#' @param t Nonempty finite numeric vector of nonnegative times.
#' @param y Finite numeric vector of observed concentrations, paired with t.
#' @param mse_nls Nonnegative finite reference training MSE from a suitable
#'   converged NLS fit on the same data, or a known reference for tests.
#' @param C0_init,k_init Positive finite initial parameter values.
#' @param step_size Positive finite fixed learning rate.
#' @param batch_size Integer between 1 and length(t).
#' @param tolerance Positive additive MSE tolerance.
#' @param max_epochs Positive integer limit on completed epochs.
#' @return A list of estimates, MSE, target, counts, elapsed time, convergence,
#'   history, stop reason, batch size and method.
#' @details Convergence means meeting the reference target, not a guarantee
#'   of a global optimum. Invalid updates are rejected and optimization stops.
#'   Set the random seed before calling for reproducible mini-batch runs.
#' @export
gd_exp <- function(t, y, mse_nls, C0_init, k_init, step_size = 0.001,
                   batch_size = length(t), tolerance = 0.001,
                   max_epochs = 50000L) {
  validate_inputs(t, y, mse_nls, C0_init, k_init, step_size,
                  batch_size, tolerance, max_epochs)
  # Time only optimization, not input checks or NLS/data preparation.
  start_time <- proc.time()[["elapsed"]]
  n <- length(t)
  batch_size <- as.integer(batch_size)
  max_epochs <- as.integer(max_epochs)
  theta <- c(C0 = C0_init, k = k_init)
  target <- mse_nls + tolerance
  mse <- objective(theta, t, y)
  history <- numeric(max_epochs + 1L)
  history[1L] <- mse
  epochs <- 0L
  iterations <- 0
  converged <- FALSE
  reason <- "Maximum epochs reached"
  warning_message <- NULL

  if (!is.finite(mse)) {
    reason <- "Non-finite training MSE"
    warning_message <- reason
  } else if (mse <= target) {
    converged <- TRUE
    reason <- "Target reached"
  } else {
    for (epoch in seq_len(max_epochs)) {
      # Shuffle indices, not t and y separately. Full-batch needs no shuffle.
      order <- if (batch_size == n) NULL else sample.int(n)
      failed <- FALSE
      for (first in seq.int(1, n, by = batch_size)) {
        last <- min(n, first + as.double(batch_size) - 1)
        if (batch_size == n) {
          g <- analytical_gradient(theta, t, y)
        } else {
          idx <- order[seq.int(first, last)]
          g <- analytical_gradient(theta, t[idx], y[idx])
        }
        if (any(!is.finite(g))) {
          reason <- "Non-finite gradient"
          failed <- TRUE
          break
        }
        candidate <- theta - step_size * g
        if (any(!is.finite(candidate)) || any(candidate <= 0)) {
          reason <- "Invalid parameter update"
          failed <- TRUE
          break
        }
        theta <- candidate
        iterations <- iterations + 1
      }
      # Recompute the full-data MSE even if an epoch was interrupted.
      # A partial epoch is not included in the completed-epoch history.
      mse <- objective(theta, t, y)
      if (failed) {
        warning_message <- reason
        break
      }
      epochs <- epoch
      history[epochs + 1L] <- mse
      if (!is.finite(mse)) {
        reason <- "Non-finite training MSE"
        warning_message <- reason
        break
      }
      if (mse <= target) {
        converged <- TRUE
        reason <- "Target reached"
        break
      }
    }
  }
  history <- history[seq_len(epochs + 1L)]
  fit_time <- proc.time()[["elapsed"]] - start_time
  if (!is.null(warning_message)) warning(warning_message, call. = FALSE)
  list(C0 = unname(theta[1L]), k = unname(theta[2L]), mse = mse,
       target_mse = target, mse_nls = mse_nls, epochs = epochs,
       iterations = iterations, fit_time = unname(fit_time),
       converged = converged, mse_history = history, stop_reason = reason,
       batch_size = batch_size,
       method = if (batch_size == n) "Full-Batch" else "Mini-Batch")
}
