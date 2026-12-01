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
#' A probability above 0.5 is instead computed as \code{1 - F} from the
#' integral \code{F} of the product, so that it never exceeds 1: the weights
#' add up to 1 only up to rounding (in a way that depends on the linear
#' algebra library), and for a very small \code{c} the sum of the complements
#' could exceed 1, which would make \code{qnorm()} return \code{NaN} (found by
#' inst/validation/validate_adapt.R). With one selected hypothesis the
#' probability is \code{pnorm(c, lower.tail = FALSE)}.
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
  low <- as.vector(exp(acc) %*% gh$w)
  big <- low < 0.5
  out[big] <- 1 - low[big]
  one <- rowSums(sel) == 1L
  out[one] <- stats::pnorm(c[one], lower.tail = FALSE)
  out
}
