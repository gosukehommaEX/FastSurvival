#' Bounds of a Group Sequential Design
#'
#' @description
#' Computes one-sided efficacy bounds by alpha spending and, optionally,
#' futility bounds that are fixed or obtained by beta spending, for a vector
#' of standardized statistics with a multivariate normal distribution. The
#' bounds can be applied to simulated trials with
#' \code{\link{simsummary_fast}} and with the graphical multiple testing
#' procedure of \code{\link{graphtest_fast}}, and their stopping
#' probabilities are computed
#' analytically by \code{\link{gsprob_fast}}.
#'
#' @details
#' The efficacy bound at look k solves, under the null hypothesis (mean 0,
#' correlation \code{corr}), the equation that the probability of continuing
#' to look k and then crossing the bound equals the alpha spent at look k.
#' With \code{binding = TRUE} the continuation region at the earlier looks
#' includes the futility bounds; with \code{binding = FALSE} the futility
#' bounds are ignored for the efficacy bounds.
#'
#' With \code{futility = "beta"}, the futility bound at look k solves, under
#' the alternative (mean \code{mean}, covariance \code{sigma.alt}), the
#' equation that the probability of continuing to look k and then falling
#' below the bound equals the beta spent at look k. The mean may take any
#' value at each look, so that non-proportional hazards are allowed. A
#' futility bound above the efficacy bound is set to the efficacy bound. At
#' the last look the futility bound equals the efficacy bound. With
#' \code{binding = TRUE}, a futility bound set to the efficacy bound at an
#' interim look stops every trial at that look, so that no alpha can be spent
#' at the later looks; the function then stops with an error that names that
#' look.
#'
#' The spending functions are those of \code{\link{gsspend_fast}}. In
#' addition, \code{sf.eff = "HP"} gives bounds of Haybittle-Peto type: the
#' efficacy bounds at the interim looks are the fixed nominal one-sided
#' p-value \code{param.eff}, and the bound at the last look spends the rest of
#' \code{alpha}. The cumulative proportions of \code{alpha} spent by the
#' interim bounds (without futility bounds) are computed first, and the
#' bounds are then obtained as with \code{sf.eff = "user"} and these
#' proportions. In a graphical multiple testing procedure the same
#' proportions are used at every level, as in the graphMTP application of Le,
#' Yi and He (2026).
#'
#' Fixed futility bounds can be given as hazard ratios
#' (\code{fut.scale = "hr"}). A hazard ratio \code{hr} at a look with
#' \code{d} events (\code{events}) is converted to \code{z = -log(hr)
#' sqrt(p0 p1 d)}, where \code{p0} and \code{p1} are the allocation
#' proportions of the control and the treatment group (\code{alloc}; the
#' Schoenfeld approximation, as \code{ms_test(fut_scale = "hr")} of
#' DesignComplexSurvival with the expected numbers of events). With
#' \code{events}, the result also gives the bounds as hazard ratios,
#' \code{exp(-z / sqrt(p0 p1 d))}, so that the efficacy bound is the largest
#' hazard ratio that crosses it.
#'
#' The statistics are on the scale on which a large value favors the
#' treatment, as in gsDesign and rpact. The log-rank statistic
#' \code{logrank.z} of \code{\link{analysis_fast}} is negative when the
#' treatment is better, so the bounds are applied to it with the opposite
#' sign, for example \code{simsummary_fast(res, eff.col = "logrank.z",
#' efficacy = -b$upper, direction = "lower")}, or to the one-sided p-values
#' (\code{side = 1}) with \code{p.col} and \code{alpha = b$nominal.p}.
#'
#' The probabilities are computed as in \code{\link{gsprob_fast}}: with the
#' Miwa algorithm for rectangles of at most three coordinates and for
#' covariance matrices of Markov sequences, such as the default \code{corr},
#' except for rectangles of nine or more coordinates with two finite limits
#' for some coordinate (nine or more looks with futility bounds at the earlier
#' looks), and with the Genz-Bretz algorithm otherwise.
#'
#' The computation is that of \code{gs_bounds()} of the DesignComplexSurvival
#' package (version 0.4.0), which has the same author; \code{"HP"} and the
#' class of the result are added here. The names of the arguments and of
#' the columns of the result are those of \code{gs_bounds()} with a dot in
#' place of the underscore (for example \code{info.frac}, \code{sf.eff}
#' and \code{fut.bound} for \code{info_frac}, \code{sf_eff} and
#' \code{fut_bound}, and the column \code{alpha.spent} for
#' \code{alpha_spent}).
#'
#' @param info.frac Information fractions used for spending (strictly
#'   increasing and ending at 1).
#' @param alpha One-sided type I error.
#' @param sf.eff,param.eff Alpha spending function and its parameter (see
#'   \code{\link{gsspend_fast}}), or \code{sf.eff = "HP"} with the nominal
#'   one-sided p-value of the interim bounds in \code{param.eff}.
#' @param futility \code{"none"}, \code{"fixed"} or \code{"beta"}.
#' @param fut.bound Fixed futility bounds at looks 1 to K - 1 (for
#'   \code{futility = "fixed"}), on the Z scale or, with
#'   \code{fut.scale = "hr"}, as hazard ratios.
#' @param sf.fut,param.fut Beta spending function and its parameter.
#' @param beta Total type II error for beta spending.
#' @param binding Whether the futility bounds are binding.
#' @param mean Mean vector of the statistics under the alternative (required
#'   for \code{futility = "beta"}).
#' @param corr Correlation matrix of the statistics under the null
#'   hypothesis. Defaults to \code{sqrt(t_j / t_k)} for j <= k with
#'   \code{t = info.frac}.
#' @param sigma.alt Covariance matrix of the statistics under the
#'   alternative. Defaults to \code{corr}.
#' @param fut.scale Scale of \code{fut.bound}: \code{"z"} (default) or
#'   \code{"hr"} (hazard ratios, for \code{futility = "fixed"}; requires
#'   \code{events}).
#' @param events Optional numbers of events at the looks, used to convert
#'   hazard ratios and to add the bounds as hazard ratios to the result.
#' @param alloc Allocation ratio (control, treatment) for the hazard ratio
#'   scale.
#'
#' @return An object of class \code{c("gsbound_fast", "data.frame")} with one
#'   row per look: \code{look}, \code{info.frac}, cumulative
#'   \code{alpha.spent} and \code{beta.spent}, the efficacy bound
#'   \code{upper}, the futility bound \code{lower} (\code{-Inf} when there is
#'   none) and the one-sided nominal p-value of the efficacy bound
#'   \code{nominal.p}. With \code{events}, the columns \code{events},
#'   \code{hr.upper} and \code{hr.lower} (the bounds as hazard ratios;
#'   \code{NA} where there is no futility bound) follow. The attribute
#'   \code{method} is \code{"normal"}.
#'
#' @references
#' Haybittle JL (1971). Repeated assessment of results in clinical trials of
#' cancer treatment. British Journal of Radiology 44:793-797.
#'
#' Lan KKG, DeMets DL (1983). Discrete sequential boundaries for clinical
#' trials. Biometrika 70:659-663.
#'
#' Le V, Yi M, He P (2026). graphMTP: an R Shiny interface for graphical
#' multiple testing and interim monitoring. arXiv:2611.27052.
#'
#' @seealso \code{\link{gsspend_fast}}, \code{\link{gsprob_fast}},
#'   \code{\link{simbound_fast}}, \code{\link{simsummary_fast}}
#'
#' @examples
#' # O'Brien-Fleming type efficacy bounds at 50, 75 and 100 percent
#' gsbound_fast(c(0.5, 0.75, 1))
#'
#' # Non-binding futility by beta spending with a delayed effect
#' gsbound_fast(c(0.5, 0.75, 1), futility = "beta", sf.fut = "HSD",
#'              param.fut = -2, mean = c(0.8, 1.9, 2.8))
#'
#' # Haybittle-Peto type: nominal p-value 0.001 at the interim looks
#' gsbound_fast(c(0.5, 0.75, 1), sf.eff = "HP", param.eff = 0.001)
#'
#' # Futility bounds as hazard ratios (1 and 0.9) at 100 and 150 of 200
#' # events, allocation 1:1
#' gsbound_fast(c(0.5, 0.75, 1), futility = "fixed", fut.bound = c(1, 0.9),
#'              fut.scale = "hr", events = c(100, 150, 200))
#'
#' @export
gsbound_fast <- function(info.frac, alpha = 0.025, sf.eff = "OF", param.eff = NULL,
                         futility = c("none", "fixed", "beta"), fut.bound = NULL,
                         sf.fut = "OF", param.fut = NULL, beta = 0.1,
                         binding = FALSE, mean = NULL, corr = NULL,
                         sigma.alt = NULL, fut.scale = c("z", "hr"), events = NULL,
                         alloc = c(1, 1)) {
  futility <- match.arg(futility)
  fut.scale <- match.arg(fut.scale)
  k_all <- length(info.frac)
  if (!is.null(events) && (!is.numeric(events) || length(events) != k_all ||
                           anyNA(events) || any(events <= 0))) {
    stop("'events' must have one positive value per look.", call. = FALSE)
  }
  if (!is.numeric(alloc) || length(alloc) != 2L || anyNA(alloc) || any(alloc <= 0)) {
    stop("'alloc' must be two positive numbers.", call. = FALSE)
  }
  p <- alloc / sum(alloc)
  if (fut.scale == "hr") {
    if (futility != "fixed") {
      stop("fut.scale = \"hr\" applies to futility = \"fixed\".", call. = FALSE)
    }
    if (is.null(events)) {
      stop("'events' must be given for fut.scale = \"hr\".", call. = FALSE)
    }
    if (!is.numeric(fut.bound) || length(fut.bound) != k_all - 1L || anyNA(fut.bound)) {
      stop("'fut.bound' must have one value per interim look.", call. = FALSE)
    }
    if (any(fut.bound <= 0)) {
      stop("'fut.bound' must be positive on the hazard ratio scale.", call. = FALSE)
    }
    fut.bound <- -log(fut.bound) * sqrt(p[1L] * p[2L] * events[seq_len(k_all - 1L)])
  }
  if (identical(sf.eff, "HP")) {
    .check_info_frac(info.frac)
    .check_prob(alpha, "alpha")
    k_max <- length(info.frac)
    corr_hp <- corr
    if (is.null(corr_hp)) {
      corr_hp <- sqrt(outer(info.frac, info.frac, pmin) /
                        outer(info.frac, info.frac, pmax))
    }
    .check_sigma(corr_hp, k_max, "corr")
    param.eff <- .hp_props(alpha, param.eff, corr_hp)
    sf.eff <- "user"
  }
  out <- .gs_bounds(info.frac, alpha = alpha, sf.eff = sf.eff,
                    param.eff = param.eff, futility = futility,
                    fut.bound = fut.bound, sf.fut = sf.fut,
                    param.fut = param.fut, beta = beta, binding = binding,
                    mean = mean, corr = corr, sigma.alt = sigma.alt)
  if (!is.null(events)) {
    root <- sqrt(p[1L] * p[2L] * events)
    out$events <- as.numeric(events)
    out$hr.upper <- exp(-out$upper / root)
    out$hr.lower <- ifelse(is.finite(out$lower), exp(-out$lower / root), NA_real_)
  }
  attr(out, "method") <- "normal"
  class(out) <- c("gsbound_fast", "data.frame")
  out
}
