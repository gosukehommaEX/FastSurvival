#' Upper tail of the maximum of correlated standard normal variables
#'
#' For each simulated trial, the probability that the maximum of the
#' standard normal variables of the selected hypotheses exceeds \code{c}, when
#' the correlation of the variables of hypotheses i and j is
#' \code{lambda[i] * lambda[j]} (the correlation of Dunnett (1955) for
#' comparisons with a shared control). With \code{X_i = lambda_i U +
#' sqrt(1 - lambda_i^2) E_i} for independent standard normal \code{U} and
#' \code{E_i}, the probability is the integral over \code{U} of
#' \code{1 - prod_i pnorm((c - lambda_i u) / sqrt(1 - lambda_i^2))}, computed
#' with the Gauss-Hermite rule \code{gh} (128 points give errors below 1e-12
#' for allocation ratios up to 3, tools/combtest/dunnett_check.py). The
#' product is summed on the log scale and the complement taken by
#' \code{expm1()}, so that small probabilities keep their relative accuracy.
#' With one selected hypothesis the probability is \code{pnorm(c, lower.tail =
#' FALSE)}.
#'
#' @param c Thresholds, one per simulated trial.
#' @param lambda Factors of the correlations, one per hypothesis (below 1).
#' @param sel Logical matrix with one row per simulated trial and one column
#'   per hypothesis: the hypotheses whose variables enter the maximum (at
#'   least one per row).
#' @param gh Gauss-Hermite rule from \code{.gauss_hermite()}.
#' @return The probabilities, one per simulated trial.
#' @noRd
.dunnett_p <- function(c, lambda, sel, gh) {
  n <- length(c)
  q <- length(gh$x)
  acc <- matrix(0, n, q)
  for (j in seq_along(lambda)) {
    if (!any(sel[, j])) {
      next
    }
    s <- sqrt(1 - lambda[j]^2)
    arg <- (matrix(c, n, q) - matrix(lambda[j] * gh$x, n, q, byrow = TRUE)) / s
    acc <- acc + sel[, j] * stats::pnorm(arg, log.p = TRUE)
  }
  out <- as.vector(-expm1(acc) %*% gh$w)
  one <- rowSums(sel) == 1L
  out[one] <- stats::pnorm(c[one], lower.tail = FALSE)
  out
}
