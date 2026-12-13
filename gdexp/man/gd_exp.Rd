\name{gd_exp}
\alias{gd_exp}
\title{Gradient Descent for Exponential Decay Regression}
\usage{
gd_exp(t, y, mse_nls, C0_init, k_init, step_size = 0.001,
       batch_size = length(t), tolerance = 0.001, max_epochs = 50000L)
}
\arguments{
  \item{t}{Nonempty finite numeric vector of nonnegative times.}
  \item{y}{Finite numeric vector of observations, paired with \code{t}. Negative observations are allowed under additive error.}
  \item{mse_nls}{Finite nonnegative reference training MSE from a converged, suitable NLS fit on these same observations, or a known minimum for a test.}
  \item{C0_init, k_init}{Finite strictly positive initial parameters.}
  \item{step_size}{Finite strictly positive fixed learning rate.}
  \item{batch_size}{Integer between one and the number of observations. Defaults to full-batch.}
  \item{tolerance}{Finite strictly positive additive MSE tolerance.}
  \item{max_epochs}{Positive integer maximum number of epochs, below the R integer limit.}
}
\description{Fits an exponential decay curve using independently implemented analytical gradients and full-batch or shuffled mini-batch gradient descent.}
\details{
The model is \eqn{Y_i=C_0\exp(-kt_i)+\epsilon_i}, with positive C0 and k.
The objective is mean squared error. The stopping target is
\code{mse_nls + tolerance}. The initial MSE and the full-data MSE after each
completed epoch are checked. A smaller batch size uses shuffled paired
indices, including the final incomplete batch. A batch of one is stochastic
GD (unless the dataset has one observation). An invalid parameter proposal
is rejected as a pair; optimization terminates with a warning, retaining the
last accepted parameters. Non-finite gradient or MSE also terminates with a
warning. The final MSE can be non-finite if computation overflows.

Convergence means reaching the specified MSE target; it does not imply an
exact or global optimum. The supplied reference cannot be independently
validated by the function. The learning rate is fixed within each fit;
choose a suitable value on pilot data. The illustrative defaults are not
universally appropriate. Set a random seed before running mini-batch GD.
No Gaussian-error assumption is required to compute MSE or its gradient.
}
\value{
A list with \code{C0}, \code{k} (estimates), \code{mse} (final full-data MSE),
\code{target_mse}, \code{mse_nls}, \code{epochs} (completed passes),
\code{iterations} (accepted updates), \code{fit_time} (elapsed optimization
seconds, excluding input checks), \code{converged}, \code{mse_history}
(initial MSE followed by completed-epoch MSEs), \code{stop_reason},
\code{batch_size}, and \code{method}. After interruption mid-epoch the final
MSE can differ from the last history entry. Runtime may be zero on very short runs.
}
\examples{
t <- c(0, 1, 2, 3, 4, 6, 8, 12)
y <- 10 * exp(-0.3 * t) + c(.1, -.15, .08, -.12, .05, .12, -.07, .03)
ref <- stats::nls(y ~ C0 * exp(-k * t), start = list(C0 = 10, k = .3))
mse_ref <- mean(stats::residuals(ref)^2)
fit <- gd_exp(t, y, mse_ref, C0_init = 9.9, k_init = .29)
fit[c("C0", "k", "mse", "target_mse", "converged")]
}
