#' Check that efficacy bounds are nested in the level
#'
#' The sequentially rejective graphical procedure with group sequential tests
#' needs bounds that do not increase when the level increases, at every look
#' (Maurer and Bretz 2013, Section 3.1; Le, Yi and He 2026, equation 5).
#'
#' @param levels Levels at which the bounds of one hypothesis were computed.
#' @param bounds Matrix of the bounds, one row per level and one column per
#'   look.
#' @param name Name of the hypothesis, for the error message.
#' @return \code{TRUE} invisibly; an error otherwise.
#' @noRd
.check_nested_bounds <- function(levels, bounds, name) {
  o <- order(levels)
  bm <- bounds[o, , drop = FALSE]
  for (k in seq_len(ncol(bm))) {
    v <- bm[, k]
    fin <- is.finite(v)
    if (any(diff(v[fin]) > 1e-8)) {
      stop(sprintf(paste("The efficacy bound of %s at its look %d is larger at a larger",
                         "level, so that the bounds are not nested in the level (Maurer",
                         "and Bretz 2013, Section 3.1); use another spending function or",
                         "smaller levels."), name, k), call. = FALSE)
    }
  }
  invisible(TRUE)
}
