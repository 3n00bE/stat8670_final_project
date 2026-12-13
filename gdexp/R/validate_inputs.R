validate_inputs <- function(t, y, mse_nls, C0_init, k_init, step_size,
                            batch_size, tolerance, max_epochs) {
  numeric_vector <- function(x) {
    is.numeric(x) && !is.complex(x) && !is.factor(x) && is.null(dim(x)) && length(x) > 0L && all(is.finite(x))
  }
  scalar <- function(x) numeric_vector(x) && length(x) == 1L
  positive <- function(x) scalar(x) && x > 0
  whole <- function(x) scalar(x) && x == floor(x)

  if (!numeric_vector(t)) stop("t must be a nonempty finite numeric vector.", call. = FALSE)
  if (!numeric_vector(y)) stop("y must be a nonempty finite numeric vector.", call. = FALSE)
  if (length(t) != length(y)) stop("t and y must have the same length.", call. = FALSE)
  if (any(t < 0)) stop("t must be nonnegative.", call. = FALSE)
  if (!scalar(mse_nls) || mse_nls < 0) stop("mse_nls must be a finite nonnegative scalar.", call. = FALSE)
  if (!positive(C0_init)) stop("C0_init must be a finite positive scalar.", call. = FALSE)
  if (!positive(k_init)) stop("k_init must be a finite positive scalar.", call. = FALSE)
  if (!positive(step_size)) stop("step_size must be a finite positive scalar.", call. = FALSE)
  if (!positive(tolerance)) stop("tolerance must be a finite positive scalar.", call. = FALSE)
  if (!is.finite(mse_nls + tolerance)) stop("mse_nls + tolerance must be finite.", call. = FALSE)
  if (!whole(batch_size) || batch_size < 1 || batch_size > length(t)) {
    stop("batch_size must be an integer between 1 and length(t).", call. = FALSE)
  }
  if (!whole(max_epochs) || max_epochs < 1 || max_epochs >= .Machine$integer.max) {
    stop("max_epochs must be a positive integer below the R integer limit.", call. = FALSE)
  }
  invisible(NULL)
}
