# Small, deterministic worked example for a presentation. Not a benchmark.
library(gdexp)

t <- c(0, 1, 2, 3, 4, 6, 8, 12)
y <- 10 * exp(-0.3 * t) + c(.1, -.15, .08, -.12, .05, .12, -.07, .03)
dat <- data.frame(t, y)
print(dat)

# Reference uses the same observations and positive starting values.
ref <- nls(y ~ C0 * exp(-k * t), data = dat,
           start = list(C0 = 8, k = .2))
stopifnot(isTRUE(ref$convInfo$isConv), all(is.finite(coef(ref))), all(coef(ref) > 0))
mse_nls <- mean(residuals(ref)^2)
tolerance <- .001
cat("\nNLS parameters and common MSE target:\n")
print(coef(ref))
print(c(mse_nls = mse_nls, target_mse = mse_nls + tolerance))

fit_full <- gd_exp(t, y, mse_nls, C0_init = 8, k_init = .2,
                   step_size = .001, batch_size = length(t),
                   tolerance = tolerance, max_epochs = 50000)
set.seed(123)
fit_mini <- gd_exp(t, y, mse_nls, C0_init = 8, k_init = .2,
                   step_size = .001, batch_size = 4,
                   tolerance = tolerance, max_epochs = 50000)
row_for <- function(fit) {
  data.frame(Method = fit$method, Batch = fit$batch_size,
             C0 = fit$C0, k = fit$k, MSE = fit$mse,
             Target = fit$target_mse, Epochs = fit$epochs,
             Updates = fit$iterations, Seconds = fit$fit_time,
             Converged = fit$converged, Reason = fit$stop_reason)
}
results <- rbind(row_for(fit_full), row_for(fit_mini))
cat("\nGD results:\n")
print(results, row.names = FALSE, digits = 6)

# Verify that the MSE was computed from the returned parameters.
for (f in list(fit_full, fit_mini)) {
  stopifnot(isTRUE(all.equal(f$mse, mean((y - f$C0 * exp(-f$k * t))^2))))
}
# Display actual output on your machine, not hard-coded values.
if (interactive()) {
  old_par <- par(mfrow = c(1, 2))
  plot(t, y, pch = 19, xlab = "Time", ylab = "Concentration", main = "Fitted curves")
  tt <- seq(0, max(t), length.out = 200)
  lines(tt, coef(ref)["C0"] * exp(-coef(ref)["k"] * tt), lty = 2)
  lines(tt, fit_full$C0 * exp(-fit_full$k * tt), col = "blue")
  lines(tt, fit_mini$C0 * exp(-fit_mini$k * tt), col = "darkgreen")
  legend("topright", c("NLS", "Full", "Mini"), col = c("black", "blue", "darkgreen"), lty = c(2, 1, 1), bty = "n")
  histories <- c(fit_full$mse_history, fit_mini$mse_history, mse_nls + tolerance)
  plot(seq_along(fit_full$mse_history)-1, fit_full$mse_history, type = "l", col = "blue",
       xlim = c(0, max(1, fit_full$epochs, fit_mini$epochs)), ylim = range(histories[is.finite(histories)]),
       xlab = "Completed epochs", ylab = "Training MSE", main = "Convergence history")
  lines(seq_along(fit_mini$mse_history)-1, fit_mini$mse_history, col = "darkgreen")
  abline(h = mse_nls + tolerance, lty = 2)
  legend("topright", c("Full", "Mini", "Target"), col = c("blue", "darkgreen", "black"), lty = c(1, 1, 2), bty = "n")
  par(old_par)
}
