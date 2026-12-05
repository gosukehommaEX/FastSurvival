#' Illness-Death Model from the Medians of PFS and OS
#'
#' @description
#' Gives the transition hazards of the illness-death model of
#' \code{\link{simdata_fast}} (\code{h01.hazard}, \code{h02.hazard} and
#' \code{h12.hazard}) that are constant and give PFS (the first endpoint) and
#' OS (the terminal endpoint) the given medians, for one or more groups and
#' subgroup cells. The value is a list of arguments of
#' \code{simdata_fast()} that can be combined with its other arguments.
#'
#' @details
#' With constant transition hazards \code{h01} (progression), \code{h02}
#' (death without progression) and \code{h12} (death after progression), PFS
#' is exponential with hazard \code{lambda = h01 + h02 = log(2) / median.pfs},
#' and the survival function of OS is
#' \code{S(t) = exp(-lambda t) + h01 (exp(-h12 t) - exp(-lambda t)) / (lambda - h12)}
#' (Meller, Beyersmann and Rufibach 2019, Appendix A.1), and
#' \code{exp(-lambda t) (1 + h01 t)} when \code{h12 = lambda}.
#'
#' With \code{model = "fleischer"} the hazard of death does not change at
#' progression (\code{h12 = h02}), as in the model of Fleischer,
#' Gaschler-Markefski and Bluhmki (2009). Then OS is exponential with hazard
#' \code{h02 = log(2) / median.os}, and \code{h01 = log(2) / median.pfs - h02}.
#' \code{h12.hazard} is not returned, since \code{simdata_fast()} uses
#' \code{h02.hazard} after progression when it is not given. The hazards are
#' those of \code{ms_fleischer()} of the DesignComplexSurvival package.
#'
#' With \code{model = "markov"} either \code{h12} is given, or it is found
#' from the Pearson correlation \code{corr} of PFS and OS; \code{h01} is the
#' value for which \code{S(median.os) = 1/2}, and
#' \code{h02 = lambda - h01}. With constant hazards the time of the first
#' event, the kind of the first event (progression with probability
#' \code{p = h01 / lambda}) and the time from progression to death
#' (exponential with hazard \code{h12}) are independent, so that OS is PFS
#' plus that time after a progression, and
#' \code{corr = (1 / lambda) / sqrt(1 / lambda^2 + (2 p - p^2) / h12^2)}.
#' The correlation increases with \code{h12} up to its value when no death
#' occurs before progression (\code{h02 = 0}), and \code{h12} is found by
#' \code{uniroot()}. The model with \code{h12 = h02} is the model of
#' \code{"fleischer"}, whose correlation is \code{median.pfs / median.os}.
#' The function \code{solveThreeStateModel()} of the TrialSimulator package
#' finds the hazards for a correlation by a grid of \code{h12} and Monte
#' Carlo correlations; here the correlation is computed by the formula, so
#' that the same input gives the same hazards.
#'
#' The medians and \code{corr} or \code{h12} are given as numbers (one per
#' group), or as a list with one element per group, in which an element can
#' be a list with one number per subgroup cell, as the hazards of
#' \code{simdata_fast()}. A single number is used for all groups and cells.
#' The hazards are returned with the same structure: a single number when
#' all arguments are single numbers, and otherwise a list with one element
#' per group (and cell).
#'
#' @param median.pfs,median.os Medians of PFS and OS (\code{median.os} not
#'   smaller than \code{median.pfs}).
#' @param model \code{"fleischer"} (default) or \code{"markov"}.
#' @param corr Pearson correlation of PFS and OS, for
#'   \code{model = "markov"} (give \code{corr} or \code{h12}).
#' @param h12 Hazard of death after progression, for
#'   \code{model = "markov"} (give \code{corr} or \code{h12}).
#'
#' @return An object of class \code{"simargs_fast"}: a named list of
#' arguments of \code{\link{simdata_fast}} (\code{h01.hazard},
#' \code{h02.hazard}, and \code{h12.hazard} for \code{"markov"}), with the
#' attribute \code{"details"}, a data frame with one row per group (and
#' subgroup cell): \code{group} and \code{cell} (when there are groups or
#' cells), the medians, \code{h01}, \code{h02}, \code{h12}, the Pearson
#' correlation \code{corr} of PFS and OS, and the probability
#' \code{prob.progression} that progression comes before death. Combine it
#' with the other arguments by \code{c()} (which drops the class), as in the
#' examples.
#'
#' @references
#' Fleischer F, Gaschler-Markefski B, Bluhmki E (2009). A statistical model
#' for the dependence between progression-free survival and overall
#' survival. Statistics in Medicine 28:2669-2686.
#'
#' Meller M, Beyersmann J, Rufibach K (2019). Joint modeling of
#' progression-free and overall survival and computation of correlation
#' measures. Statistics in Medicine 38:4270-4289.
#'
#' @seealso \code{\link{simdata_fast}}, \code{\link{pwexp_fast}},
#'   \code{\link{mixexp_fast}}
#'
#' @examples
#' # Medians of PFS and OS of 4 and 12 months (control) and 6 and 16 months
#' x <- pfsos_fast(median.pfs = c(4, 6), median.os = c(12, 16))
#' x
#' d <- do.call(simdata_fast, c(list(nsim = 10, n = c(100, 100), a.time = c(0, 10),
#'                                   a.rate = 20, seed = 1), x))
#' # The same medians with a correlation of 0.5 between PFS and OS
#' pfsos_fast(c(4, 6), c(12, 16), model = "markov", corr = 0.5)
#'
#' @export
pfsos_fast <- function(median.pfs, median.os, model = c("fleischer", "markov"),
                       corr = NULL, h12 = NULL) {
  model <- match.arg(model)
  if (model == "fleischer" && (!is.null(corr) || !is.null(h12))) {
    stop("'corr' and 'h12' are used only with model = \"markov\".", call. = FALSE)
  }
  if (model == "markov" && is.null(corr) == is.null(h12)) {
    stop("Give one of 'corr' and 'h12' with model = \"markov\".", call. = FALSE)
  }
  args <- list(median.pfs = .tree_numbers(median.pfs, "median.pfs"),
               median.os = .tree_numbers(median.os, "median.os"))
  if (!is.null(corr)) {
    args$corr <- .tree_numbers(corr, "corr")
  }
  if (!is.null(h12)) {
    args$h12 <- .tree_numbers(h12, "h12")
  }
  leaf <- if (model == "fleischer") .pfsos_fleischer else .pfsos_markov
  tree <- .tree_map(leaf, args)
  out <- list(h01.hazard = .tree_pick(tree, "h01"), h02.hazard = .tree_pick(tree, "h02"))
  if (model == "markov") {
    out$h12.hazard <- .tree_pick(tree, "h12")
  }
  .simargs(out, .tree_rows(tree, function(v) as.data.frame(as.list(v))),
           sprintf("pfsos_fast(model = \"%s\")", model))
}
