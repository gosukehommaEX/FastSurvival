#' Print Arguments of simdata_fast()
#'
#' @description
#' Prints the arguments of \code{\link{simdata_fast}} given by
#' \code{\link{pfsos_fast}} or \code{\link{pwexp_fast}}, and their details for
#' each group (and subgroup cell).
#'
#' @param x An object of class \code{"simargs_fast"}.
#' @param digits Number of significant digits.
#' @param ... Further arguments passed to \code{print.data.frame()}.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(pfsos_fast(median.pfs = 4, median.os = 12))
#'
#' @export
print.simargs_fast <- function(x, digits = 4, ...) {
  cat(sprintf("Arguments of simdata_fast() from %s\n", attr(x, "from")))
  for (nm in names(x)) {
    v <- x[[nm]]
    v <- if (is.list(v)) rapply(v, function(e) signif(e, digits), how = "replace") else
      signif(v, digits)
    cat(sprintf("  %s = %s\n", nm, paste(deparse(v), collapse = "")))
  }
  d <- attr(x, "details")
  if (!is.null(d)) {
    cat("\n")
    print(d, digits = digits, row.names = FALSE, ...)
  }
  invisible(x)
}
