# Both components use the same old parameters and actual batch length.
analytical_gradient <- function(theta, t, y) {
  e <- exp(-theta[2L] * t)
  residual <- y - theta[1L] * e
  c(-2 * mean(residual * e),
     2 * mean(residual * (theta[1L] * (t * e))))
}
