# Tests use installed package functions, not copied implementations.
library(gdexp)
if (!requireNamespace("numDeriv", quietly = TRUE)) {
  stop("Install numDeriv to run the complete test suite.")
}
objective <- gdexp:::objective
analytical_gradient <- gdexp:::analytical_gradient
say <- function(label) cat("PASS:", label, "\n")

# 1. Analytical vs numerical gradient (at several non-optimal points).
t <- seq(0, 12, length.out = 20)
y <- 10 * exp(-.3 * t) + .1 * sin(t)
for (theta in list(c(8, .2), c(11, .4), c(9, .35))) {
  for (idx in list(seq_along(t), c(1, 3, 5, 7), c(2, 4, 6))) {
    a <- analytical_gradient(theta, t[idx], y[idx])
    b <- numDeriv::grad(objective, theta, t = t[idx], y = y[idx])
    stopifnot(all(abs(a - b) < 1e-6))
  }
}
say("Gradient checking")

# 2. Known solution, from a non-optimal starting value.
t <- seq(0, 12, length.out = 100)
y <- 10 * exp(-.3 * t)
stopifnot(objective(c(10, .3), t, y) < 1e-10,
          all(abs(analytical_gradient(c(10, .3), t, y)) < 1e-10))
for (b in c(100, 32)) {
  set.seed(123)
  fit <- gd_exp(t, y, 0, 9.98, .299, batch_size = b,
                tolerance = 1e-6, max_epochs = 20000)
  stopifnot(fit$converged, fit$mse <= 1e-6,
            abs(fit$C0 - 10) < .01, abs(fit$k - .3) < .001,
            abs(fit$mse - mean((y - fit$C0 * exp(-fit$k * t))^2)) < 1e-10)
}
say("Known answer, both methods")

# 3. NLS reference on deterministic noisy data.
t <- c(0, 1, 2, 3, 4, 6, 8, 12)
y <- 10 * exp(-.3 * t) + c(.1, -.15, .08, -.12, .05, .12, -.07, .03)
ref <- nls(y ~ C0 * exp(-k * t), start = list(C0 = 8, k = .2))
stopifnot(isTRUE(ref$convInfo$isConv), all(is.finite(coef(ref))), all(coef(ref) > 0))
mse_nls <- mean(residuals(ref)^2)
for (b in c(8, 4)) {
  set.seed(123)
  fit <- gd_exp(t, y, mse_nls, 9.9, .29, batch_size = b,
                tolerance = .001, max_epochs = 20000)
  stopifnot(fit$converged, fit$mse <= mse_nls + .001,
            length(fit$mse_history) == fit$epochs + 1,
            abs(fit$mse - mean((y - fit$C0 * exp(-fit$k * t))^2)) < 1e-10)
}
say("NLS reference, both methods")

# 4. Remainder batch: independent manual replay of the actual shuffled indices.
t <- seq(0, 12, length.out = 100)
y <- 10 * exp(-.3 * t)
set.seed(42)
idx <- sample.int(100)
manual <- c(8, .2)
for (first in c(1, 33, 65, 97)) {
  ii <- idx[first:min(100, first + 31)]
  e <- exp(-manual[2] * t[ii]); r <- y[ii] - manual[1] * e
  g <- c(-2 * sum(r * e) / length(ii),
         2 * sum(r * manual[1] * t[ii] * e) / length(ii))
  manual <- manual - .001 * g
}
set.seed(42)
fit <- gd_exp(t, y, 0, 8, .2, batch_size = 32,
              tolerance = 1e-12, max_epochs = 1)
stopifnot(fit$epochs == 1, fit$iterations == 4, !fit$converged,
          fit$stop_reason == "Maximum epochs reached",
          max(abs(c(fit$C0, fit$k) - manual)) < 1e-10)
# Exact initial target: zero updates; n=1 and b=1 is full-batch.
fit0 <- gd_exp(0, 10, 0, 10, .3)
stopifnot(fit0$converged, fit0$epochs == 0, fit0$iterations == 0,
          fit0$method == "Full-Batch", length(fit0$mse_history) == 1)
say("Edge cases, remainder and initial target")

# 5. Invalid inputs: require both an error and matching argument message.
expect_error <- function(expr, pattern) {
  e <- tryCatch(force(expr), error = identity)
  stopifnot(inherits(e, "error"), grepl(pattern, conditionMessage(e), fixed = TRUE))
}
expect_error(gd_exp(c(-1, 0), c(1, 2), 0, 8, .2), "t must be nonnegative")
expect_error(gd_exp(c(0, 1), c(1, NA), 0, 8, .2), "y must")
expect_error(gd_exp(0, c(1, 2), 0, 8, .2), "same length")
expect_error(gd_exp(t, y, 0, 0, .2), "C0_init")
expect_error(gd_exp(t, y, 0, 8, -.2), "k_init")
expect_error(gd_exp(t, y, 0, 8, .2, step_size = 0), "step_size")
expect_error(gd_exp(t, y, -1, 8, .2), "mse_nls")
expect_error(gd_exp(t, y, 0, 8, .2, batch_size = 128), "batch_size")
expect_error(gd_exp(t, y, 0, 8, .2, tolerance = -1), "tolerance")
expect_error(gd_exp(t, y, 0, 8, .2, max_epochs = 2.5), "max_epochs")
say("Invalid inputs")

# 6. Valid input but invalid proposed parameter pair: retain old pair.
t_bad <- c(0, 1, 2); y_bad <- 10 * exp(-.3 * t_bad)
seen <- character()
fit_bad <- withCallingHandlers(
  gd_exp(t_bad, y_bad, 0, 10, .5, step_size = .1, tolerance = 1e-6),
  warning = function(w) { seen <<- c(seen, conditionMessage(w)); invokeRestart("muffleWarning") })
stopifnot(any(grepl("Invalid parameter update", seen, fixed = TRUE)),
          !fit_bad$converged, fit_bad$stop_reason == "Invalid parameter update",
          fit_bad$C0 == 10, fit_bad$k == .5, fit_bad$iterations == 0,
          fit_bad$epochs == 0,
          abs(fit_bad$mse - objective(c(10, .5), t_bad, y_bad)) < 1e-10)
say("Parameter validation")

# 7. Same seed, data, and settings => same results except elapsed time.
set.seed(123)
a <- gd_exp(t, y, 0, 8, .2, batch_size = 32, max_epochs = 10)
set.seed(123)
b <- gd_exp(t, y, 0, 8, .2, batch_size = 32, max_epochs = 10)
a$fit_time <- NULL; b$fit_time <- NULL
stopifnot(isTRUE(all.equal(a, b, tolerance = 1e-10)))
say("Reproducibility")
cat("All 7 test groups passed.\n")
