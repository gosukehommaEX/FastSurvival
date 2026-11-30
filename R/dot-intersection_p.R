#' Stage-wise p-values of an intersection hypothesis
#'
#' For each simulated trial, the p-value of an intersection hypothesis at one
#' stage from the stage-wise p-values and statistics of its hypotheses that
#' are selected at that stage (Bauer and Kieser 1999), with \code{h} the number
#' of selected hypotheses: \code{"bonferroni"} \code{min(1, h min p)},
#' \code{"simes"} \code{min_j h p_(j) / j} over the ordered p-values (Simes
#' 1986), \code{"sidak"} \code{1 - (1 - min p)^h}, and \code{"dunnett"} the
#' probability that the maximum of the selected variables exceeds the largest
#' selected statistic (\code{.dunnett_p()}). These are the p-values of
#' \code{.performClosedCombinationTest()} of rpact 5.0.0. Rows without a
#' selected hypothesis get \code{NA}.
#'
#' @param p,z Matrices of the stage-wise p-values and statistics (benefit
#'   positive), one row per simulated trial and one column per hypothesis of
#'   the intersection.
#' @param sel Logical matrix of the same shape: the selected hypotheses.
#' @param test \code{"bonferroni"}, \code{"simes"}, \code{"sidak"} or
#'   \code{"dunnett"}.
#' @param lambda Factors of the correlations of the hypotheses (for
#'   \code{"dunnett"}).
#' @param gh Gauss-Hermite rule (for \code{"dunnett"}).
#' @return The p-values, one per simulated trial.
#' @noRd
.intersection_p <- function(p, z, sel, test, lambda = NULL, gh = NULL) {
  n <- nrow(p)
  h <- ncol(p)
  ns <- rowSums(sel)
  use <- ns > 0
  out <- rep(NA_real_, n)
  if (!any(use)) {
    return(out)
  }
  if (test == "dunnett") {
    zm <- z
    zm[!sel] <- -Inf
    top <- zm[, 1L]
    for (j in seq_len(h)[-1L]) {
      top <- pmax(top, zm[, j])
    }
    out[use] <- .dunnett_p(top[use], lambda, sel[use, , drop = FALSE], gh)
    return(out)
  }
  pm <- p
  pm[!sel] <- Inf
  if (test == "simes") {
    o <- order(row(pm), pm)
    srt <- matrix(pm[o], n, h, byrow = TRUE)
    v <- rep(Inf, n)
    for (j in seq_len(h)) {
      v <- pmin(v, ns / j * srt[, j])
    }
    out[use] <- v[use]
    return(out)
  }
  mn <- pm[, 1L]
  for (j in seq_len(h)[-1L]) {
    mn <- pmin(mn, pm[, j])
  }
  out[use] <- if (test == "bonferroni") {
    pmin(1, ns[use] * mn[use])
  } else {
    -expm1(ns[use] * log1p(-mn[use]))
  }
  out
}
