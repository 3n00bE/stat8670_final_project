# Mean squared error on the supplied observations.
objective <- function(theta, t, y) {
  mean((y - theta[1L] * exp(-theta[2L] * t))^2)
}
