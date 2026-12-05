#' Graphical Multiple Testing in Simulated Group Sequential Trials
#'
#' @description
#' Applies a Bonferroni-based graphical multiple testing procedure (Bretz et
#' al. 2009) with group sequential tests of the hypotheses (Maurer and Bretz
#' 2013) to every simulated trial, and estimates the probabilities of
#' rejecting each hypothesis, at least one and all of them. The hypotheses
#' can be the comparisons of several endpoints, of several experimental arms
#' with a common control (\code{\link{pairwise_fast}}), or of several
#' populations, each analyzed with its own statistic and its own analyses.
#' With the statistics of one observed trial, the same function gives the
#' decisions of the procedure for that trial.
#'
#' @details
#' Each hypothesis \code{H_i} is tested at its looks with group sequential
#' efficacy bounds obtained by alpha spending at its current local level
#' \code{alpha w_i(J)}, where \code{J} is the set of hypotheses not yet
#' rejected and \code{w(J)} are the weights of the graph after the removal of
#' the rejected hypotheses (\code{\link{graph_fast}}). The bounds at a level
#' are computed over the whole planned schedule of the hypothesis
#' (\code{info.frac}) with the spending function of the hypothesis, as in
#' \code{\link{gsbound_fast}}; with \code{sf.eff = "HP"}, the proportions of
#' the level spent at the looks are those of the initial level, at every
#' level. The bounds of each level are computed once and used for all
#' simulated trials.
#'
#' In each trial the analyses are taken in the order of their calendar times
#' (the column \code{cutoff} of the analysis output; looks with the same
#' calendar time form one analysis, and a look that was not reached comes
#' last). At each analysis the hypotheses not yet rejected that have a look at
#' the analysis are compared with their bounds at their current levels. When a
#' hypothesis is rejected, its level is passed on along the graph, and the
#' remaining hypotheses are tested again at the same analysis with their new
#' levels. A hypothesis whose level is 0 is not tested until it receives a
#' level. With \code{look.back = FALSE} (the default, as in the graphMTP
#' application and in DesignComplexSurvival) a hypothesis is compared only
#' with its statistic at its current look. With \code{look.back = TRUE} the
#' statistics of its earlier looks are also compared with the bounds of the
#' new level at those looks, which can reject more (Maurer and Bretz 2013,
#' Section 3.3;
#' the \code{look_back} option of the graphicalMCP package).
#'
#' The procedure controls the familywise error rate when, within each
#' hypothesis, the statistics at the looks are jointly normal with the
#' correlation \code{sqrt(t_j / t_k)} of \code{info.frac}, and the bounds are
#' nested in the level: a larger level gives bounds that are not larger at
#' every look (Maurer and Bretz 2013, Section 3.1; Le, Yi and He 2026,
#' equation 5). The function checks the nesting for the levels that were used
#' and stops with an error otherwise. The spending functions of
#' \code{\link{gsspend_fast}} other than \code{"OF"} are proportional to the
#' level and have this property; \code{"OF"} has it for levels up to about
#' 0.3173. No assumption is made about the dependence between the
#' hypotheses. For statistics whose looks are not jointly normal with this
#' correlation (for example the max-combo test), the type I error of each
#' hypothesis should be checked by simulation under the null hypothesis.
#'
#' The futility rule (\code{futility}) stops the trial at an interim look of
#' the given hypothesis at which it has not been rejected and its statistic
#' is below the futility bound, after the tests of that analysis; the
#' rejections made before stay. The futility bounds are non-binding for the
#' efficacy bounds, as in DesignComplexSurvival. Futility bounds given as
#' hazard ratios (\code{scale = "hr"}) are converted in each trial at each
#' look with the observed number of events \code{d} of the hypothesis there
#' (its column \code{n.event}), \code{z = -log(hr) sqrt(p0 p1 d)}, where
#' \code{p0} and \code{p1} are the allocation proportions of \code{alloc},
#' since the rule is applied to the data of the trial; at a look driven by
#' the events of the hypothesis this is the conversion of
#' \code{ms_test(fut_scale = "hr")} of DesignComplexSurvival with the
#' planned number of events.
#'
#' The arguments \code{sf.eff}, \code{param.eff} and \code{info.frac} are
#' \code{sf_eff} and \code{param_eff} of \code{ms_test()} and
#' \code{info_frac} of \code{gs_bounds()} of DesignComplexSurvival.
#'
#' @param data A named list with one element per hypothesis of \code{graph}:
#'   the analysis output of that hypothesis, from \code{\link{analysis_fast}}
#'   or one arm of \code{\link{pairwise_fast}} (one population), with the
#'   columns \code{sim}, \code{look}, \code{cutoff} (calendar time of the
#'   look; without this column the looks with the same number are taken as
#'   one analysis) and the statistic. All elements must hold the same
#'   simulated trials. The output of \code{\link{pairwise_fast}} with two or
#'   more arms gives one hypothesis per arm, named by the arm (\code{"2"},
#'   \code{"3"}); in a named list, an element with two or more arms gives
#'   hypotheses named \code{"<name>.<arm>"}. For the output of
#'   \code{\link{combtest_fast}} without bounds, \code{col},
#'   \code{direction} and \code{info.frac} default to \code{"comb.z"},
#'   \code{"upper"} and its attribute \code{info.frac}.
#' @param graph An object of class \code{"graph_fast"}.
#' @param alpha One-sided familywise error rate.
#' @param col Name of the column of the statistic, one value or one per
#'   hypothesis. Defaults to \code{"logrank.z"}, or to \code{"comb.z"} for the
#'   output of \code{\link{combtest_fast}} (see \code{data}).
#' @param scale \code{"z"} for a statistic or \code{"p"} for a one-sided
#'   p-value in the direction of benefit, one value or one per hypothesis.
#' @param direction For \code{scale = "z"}: \code{"lower"} (default; the
#'   treatment is better when the statistic is small, as for
#'   \code{logrank.z}) or \code{"upper"}, one value or one per hypothesis;
#'   \code{"upper"} by default for the output of \code{\link{combtest_fast}}.
#' @param sf.eff,param.eff Alpha spending function and its parameter for each
#'   hypothesis (see \code{\link{gsbound_fast}}): \code{sf.eff} has one value
#'   or one per hypothesis, and \code{param.eff} is \code{NULL}, one number
#'   for all hypotheses, or a list with one element per hypothesis.
#' @param info.frac Information fractions of the looks of each hypothesis
#'   (strictly increasing and ending at 1): \code{NULL}, a numeric vector for
#'   all hypotheses, or a list with one element per hypothesis. The default
#'   for a hypothesis is its column \code{look.value} divided by its value at
#'   the last look (event-driven looks; for looks at calendar times it must
#'   be given), or for the output of
#'   \code{\link{combtest_fast}} its attribute \code{info.frac}.
#' @param look.back Whether a hypothesis that receives a level is also
#'   tested with its statistics at its earlier looks.
#' @param futility \code{NULL}, or a list with the elements \code{hypothesis}
#'   (a name of \code{graph}) and \code{bound} (futility bounds at its interim
#'   looks; \code{NA} for none at a look), and optionally \code{scale}
#'   (\code{"z"}, the default, for bounds on the scale on which a large value
#'   favors the treatment, or \code{"hr"} for hazard ratios; see Details)
#'   and \code{alloc} (allocation ratio of the control and the treatment
#'   group for \code{scale = "hr"}; default \code{c(1, 1)}).
#'
#' @return An object of class \code{"graphtest_fast"}: a list with
#' \describe{
#'   \item{\code{decisions}}{A data frame with one row per simulated trial
#'     and hypothesis: \code{sim}, \code{hypothesis}, \code{rejected},
#'     \code{look} (the look whose statistic crossed the bound),
#'     \code{cutoff} (the calendar time of the analysis at which the
#'     hypothesis was rejected), \code{level} (its local level then) and
#'     \code{bound} (the bound that was crossed, on the benefit-positive Z
#'     scale); \code{NA} for a hypothesis that was not rejected.}
#'   \item{\code{trials}}{A data frame with one row per simulated trial:
#'     \code{sim}, \code{n.rejected}, \code{stop.futility} and
#'     \code{stop.cutoff} (the calendar time of the futility stop).}
#'   \item{\code{summary}}{A data frame with the probability of rejecting
#'     each hypothesis, at least one (\code{"any"}) and all (\code{"all"}),
#'     and of stopping for futility, with their Monte Carlo standard errors.}
#'   \item{\code{bounds}}{The bounds that were computed: one row per
#'     hypothesis, level and look.}
#'   \item{\code{nsim}, \code{alpha}, \code{look.back}, \code{graph}}{The
#'     number of simulated trials and the settings.}
#' }
#'
#' @references
#' Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
#' sequentially rejective multiple test procedures. Statistics in Medicine
#' 28:586-604.
#'
#' Maurer W, Bretz F (2013). Multiple testing in group sequential trials
#' using graphical approaches. Statistics in Biopharmaceutical Research
#' 5:311-320.
#'
#' Le V, Yi M, He P (2026). graphMTP: an R Shiny interface for graphical
#' multiple testing and interim monitoring. arXiv:2611.27052.
#'
#' @seealso \code{\link{graph_fast}}, \code{\link{gsbound_fast}},
#'   \code{\link{analysis_fast}}, \code{\link{pairwise_fast}}
#'
#' @examples
#' # PFS and OS of an illness-death model, both analyzed at the calendar
#' # times of the 150th and the 250th PFS event
#' d <- simdata_fast(nsim = 200, n = c(200, 200), a.time = c(0, 12),
#'                   a.rate = 400 / 12, h01.median = list(6, 9),
#'                   h02.median = list(24, 30), seed = 1)
#' cut <- cutoff_fast(d, event.looks = c(150, 250), tte.col = "e1_tte",
#'                    event.col = "e1_event")
#' pfs <- analysis_fast(d, control = 1, cutoff.looks = cut,
#'                      tte.col = "e1_tte", event.col = "e1_event")
#' os <- analysis_fast(d, control = 1, cutoff.looks = cut,
#'                     tte.col = "e2_tte", event.col = "e2_event")
#' g <- graph_fast(c(PFS = 0.8, OS = 0.2), matrix(c(0, 1, 1, 0), 2))
#' # OS is tested at the same calendar times with planned information
#' # fractions
#' res <- graphtest_fast(list(PFS = pfs, OS = os), g,
#'                       info.frac = list(c(0.6, 1), c(0.5, 1)))
#' res
#'
#' @export
graphtest_fast <- function(data, graph, alpha = 0.025, col = "logrank.z",
                           scale = "z", direction = "lower", sf.eff = "OF",
                           param.eff = NULL, info.frac = NULL, look.back = FALSE,
                           futility = NULL) {
  if (!inherits(graph, "graph_fast")) {
    stop("'graph' must be an object of class \"graph_fast\" (see graph_fast()).",
         call. = FALSE)
  }
  .check_prob(alpha, "alpha")
  # The output of combtest_fast() without bounds (for a chain with |>): its
  # combined statistics, their direction and their information fractions
  # are the defaults
  if (is.list(data) && !is.data.frame(data) && !is.null(attr(data, "info.frac")) &&
      !is.null(attr(data, "weights"))) {
    if (missing(col)) {
      col <- "comb.z"
    }
    if (missing(direction)) {
      direction <- "upper"
    }
    if (is.null(info.frac)) {
      info.frac <- attr(data, "info.frac")
    }
  }
  # The output of pairwise_fast(): one hypothesis per arm
  data <- .split_arms(data)
  hyp_names <- names(graph$weights)
  m <- length(hyp_names)
  if (!is.list(data) || is.data.frame(data) || is.null(names(data)) ||
      !setequal(names(data), hyp_names) || length(data) != m) {
    stop("'data' must be a list with one element per hypothesis of 'graph', named as in ",
         "'graph'.", call. = FALSE)
  }
  data <- data[hyp_names]
  if (!is.logical(look.back) || length(look.back) != 1L || is.na(look.back)) {
    stop("'look.back' must be TRUE or FALSE.", call. = FALSE)
  }
  recycle <- function(x, name, ok) {
    if (!is.character(x) || !(length(x) %in% c(1L, m)) || anyNA(x) || !all(x %in% ok)) {
      stop(sprintf("'%s' must have one value or one value per hypothesis, from: %s.",
                   name, paste(ok, collapse = ", ")), call. = FALSE)
    }
    rep_len(x, m)
  }
  scale <- recycle(scale, "scale", c("z", "p"))
  direction <- recycle(direction, "direction", c("lower", "upper"))
  sf.eff <- recycle(sf.eff, "sf.eff", c("OF", "Pocock", "HSD", "power", "user", "HP"))
  if (!is.character(col) || !(length(col) %in% c(1L, m)) || anyNA(col)) {
    stop("'col' must have one value or one value per hypothesis.", call. = FALSE)
  }
  col <- rep_len(col, m)
  if (is.null(param.eff) || !is.list(param.eff)) {
    param.eff <- rep(list(param.eff), m)
  } else if (length(param.eff) != m) {
    stop("'param.eff' must be NULL, one number, or a list with one element per hypothesis.",
         call. = FALSE)
  }
  if (!is.null(info.frac) && !is.list(info.frac)) {
    info.frac <- rep(list(info.frac), m)
  } else if (is.null(info.frac)) {
    info.frac <- vector("list", m)
  } else if (length(info.frac) != m) {
    stop("'info.frac' must be NULL, one numeric vector, or a list with one element per ",
         "hypothesis.", call. = FALSE)
  }

  # Statistics (benefit-positive scale) and calendar times of the looks
  sims <- NULL
  z_list <- vector("list", m)
  t_list <- vector("list", m)
  for (i in seq_len(m)) {
    d <- data[[i]]
    lab <- hyp_names[i]
    if (!is.data.frame(d) || !all(c("sim", "look", col[i]) %in% names(d))) {
      stop(sprintf("The data of %s must be a data frame with the columns 'sim', 'look' and '%s'.",
                   lab, col[i]), call. = FALSE)
    }
    for (v in intersect(c("population", "arm"), names(d))) {
      if (length(unique(d[[v]])) > 1L) {
        stop(sprintf("The data of %s must hold one population and one comparison.", lab),
             call. = FALSE)
      }
    }
    if (anyDuplicated(d[, c("sim", "look")]) > 0L) {
      stop(sprintf("The data of %s must have at most one row per simulation and look.", lab),
           call. = FALSE)
    }
    s_i <- sort(unique(d$sim))
    if (is.null(sims)) {
      sims <- s_i
    } else if (!identical(s_i, sims)) {
      stop("All hypotheses must hold the same simulated trials.", call. = FALSE)
    }
    looks <- sort(unique(d$look))
    if (!identical(as.numeric(looks), as.numeric(seq_along(looks)))) {
      stop(sprintf("The looks of %s must be numbered 1, 2, ...", lab), call. = FALSE)
    }
    rr <- match(d$sim, sims)
    kk <- match(d$look, looks)
    zi <- matrix(NA_real_, length(sims), length(looks))
    zi[cbind(rr, kk)] <- as.numeric(d[[col[i]]])
    if (scale[i] == "p") {
      zi <- stats::qnorm(zi, lower.tail = FALSE)
    } else if (direction[i] == "lower") {
      zi <- -zi
    }
    ti <- matrix(NA_real_, length(sims), length(looks))
    ti[cbind(rr, kk)] <- if ("cutoff" %in% names(d)) as.numeric(d$cutoff) else
      as.numeric(d$look)
    ti[is.na(ti)] <- Inf
    z_list[[i]] <- zi
    t_list[[i]] <- ti
    if (is.null(info.frac[[i]])) {
      if (!("look.value" %in% names(d))) {
        stop(sprintf("'info.frac' must be given for %s (its data have no column 'look.value').",
                     lab), call. = FALSE)
      }
      if (.calendar_looks(d)) {
        stop(sprintf(paste0("'info.frac' must be given for %s: its looks are at calendar ",
                            "times (its 'look.value' is the cutoff), not at numbers of events."),
                     lab), call. = FALSE)
      }
      lv <- as.numeric(d$look.value[match(looks, d$look)])
      info.frac[[i]] <- lv / lv[length(lv)]
    }
    if (length(info.frac[[i]]) != length(looks)) {
      stop(sprintf("'info.frac' of %s must have one value per look.", lab), call. = FALSE)
    }
    .check_info_frac(info.frac[[i]])
  }
  nlook <- vapply(z_list, ncol, integer(1))
  hyp0 <- rep(seq_len(m) - 1L, nlook)
  look0 <- unlist(lapply(nlook, function(k) seq_len(k) - 1L))
  z <- do.call(cbind, z_list)
  tm <- do.call(cbind, t_list)
  nsim <- length(sims)

  # Futility rule: the bounds of each trial at the looks of the hypothesis
  fut_hyp <- -1L
  fut.bound <- matrix(numeric(0), 0L, 0L)
  if (!is.null(futility)) {
    if (!is.list(futility) || !all(c("hypothesis", "bound") %in% names(futility)) ||
        !is.character(futility$hypothesis) || length(futility$hypothesis) != 1L ||
        !(futility$hypothesis %in% hyp_names)) {
      stop("'futility' must be a list with a hypothesis of 'graph' and its bounds.",
           call. = FALSE)
    }
    extra <- setdiff(names(futility), c("hypothesis", "bound", "scale", "alloc"))
    if (length(extra) > 0L) {
      stop(sprintf("Unknown elements of 'futility': %s.", paste(extra, collapse = ", ")),
           call. = FALSE)
    }
    f <- match(futility$hypothesis, hyp_names)
    fb <- futility$bound
    if (!is.numeric(fb) && !all(is.na(fb))) {
      stop("The futility bounds must be numeric.", call. = FALSE)
    }
    if (length(fb) != nlook[f] - 1L) {
      stop(sprintf("'futility$bound' must have one value per interim look of %s (%d).",
                   hyp_names[f], nlook[f] - 1L), call. = FALSE)
    }
    fscale <- if (is.null(futility[["scale"]])) "z" else futility[["scale"]]
    if (!is.character(fscale) || length(fscale) != 1L || is.na(fscale) ||
        !(fscale %in% c("z", "hr"))) {
      stop("'futility$scale' must be \"z\" or \"hr\".", call. = FALSE)
    }
    falloc <- if (is.null(futility[["alloc"]])) c(1, 1) else futility[["alloc"]]
    if (!is.numeric(falloc) || length(falloc) != 2L || anyNA(falloc) || any(falloc <= 0)) {
      stop("'futility$alloc' must be two positive numbers.", call. = FALSE)
    }
    fb <- as.numeric(fb)
    fut_hyp <- f - 1L
    fut.bound <- matrix(-Inf, nsim, nlook[f])
    if (fscale == "z") {
      fb[is.na(fb)] <- -Inf
      fut.bound[, seq_len(nlook[f] - 1L)] <- rep(fb, each = nsim)
    } else {
      if (any(fb <= 0, na.rm = TRUE)) {
        stop("The futility bounds must be positive on the hazard ratio scale.",
             call. = FALSE)
      }
      d_fut <- data[[f]]
      if (!("n.event" %in% names(d_fut))) {
        stop(sprintf(paste0("The data of %s must have the column 'n.event' for ",
                            "futility$scale = \"hr\"."), hyp_names[f]), call. = FALSE)
      }
      lk_fut <- sort(unique(d_fut$look))
      ev_fut <- matrix(NA_real_, nsim, nlook[f])
      ev_fut[cbind(match(d_fut$sim, sims), match(d_fut$look, lk_fut))] <-
        as.numeric(d_fut$n.event)
      p_fut <- falloc / sum(falloc)
      for (k in seq_len(nlook[f] - 1L)) {
        if (!is.na(fb[k])) {
          zb <- -log(fb[k]) * sqrt(p_fut[1L] * p_fut[2L] * ev_fut[, k])
          zb[is.na(zb)] <- -Inf
          fut.bound[, k] <- zb
        }
      }
    }
  }

  # Bounds of a hypothesis at a level, computed once
  cache <- new.env(parent = emptyenv())
  hp_props <- vector("list", m)
  sf_use <- sf.eff
  par_use <- param.eff
  for (i in which(sf.eff == "HP")) {
    lev0 <- alpha * graph$weights[[i]]
    if (!(lev0 > 0)) {
      stop(sprintf("sf.eff = \"HP\" needs a positive initial weight (%s).", hyp_names[i]),
           call. = FALSE)
    }
    tt <- info.frac[[i]]
    corr <- sqrt(outer(tt, tt, pmin) / outer(tt, tt, pmax))
    sf_use[i] <- "user"
    par_use[[i]] <- .hp_props(lev0, param.eff[[i]], corr)
  }
  bound_at <- function(i, level) {
    key <- sprintf("%d|%.17g", i, level)
    b <- cache[[key]]
    if (is.null(b)) {
      b <- if (level > 0) {
        .gs_bounds(info.frac[[i]], alpha = level, sf.eff = sf_use[i],
                   param.eff = par_use[[i]])$upper
      } else {
        rep(Inf, nlook[i])
      }
      assign(key, b, envir = cache)
    }
    b
  }
  weights_of <- function(key) {
    set <- bitwAnd(as.integer(key), as.integer(2^(seq_len(m) - 1L))) > 0L
    .graph_weights(graph$weights, graph$transition, set)
  }

  # Sets J with their bounds, added as the trials need them
  keys <- numeric(0)
  rows_b <- list()
  add_set <- function(key) {
    w <- weights_of(key)
    set <- bitwAnd(as.integer(key), as.integer(2^(seq_len(m) - 1L))) > 0L
    b <- numeric(length(hyp0))
    for (cc in seq_along(hyp0)) {
      i <- hyp0[cc] + 1L
      b[cc] <- if (set[i]) bound_at(i, alpha * w[i])[look0[cc] + 1L] else Inf
    }
    keys <<- c(keys, key)
    rows_b[[length(rows_b) + 1L]] <<- b
  }
  add_set(2^m - 1)
  rej_col <- matrix(-1L, nsim, m)
  rej_at <- matrix(-1L, nsim, m)
  rej_set <- matrix(-1, nsim, m)
  fut_col <- rep(-1L, nsim)
  todo <- seq_len(nsim)
  repeat {
    res <- graphtest_core(z, tm, hyp0, look0, nlook, keys, do.call(rbind, rows_b),
                          look.back, fut_hyp, fut.bound, todo - 1L)
    done <- res$missing < 0
    rej_col[todo[done], ] <- res$rej_col[done, , drop = FALSE]
    rej_at[todo[done], ] <- res$rej_at[done, , drop = FALSE]
    rej_set[todo[done], ] <- res$rej_set[done, , drop = FALSE]
    fut_col[todo[done]] <- res$fut_col[done]
    if (all(done)) {
      break
    }
    for (key in unique(res$missing[!done])) {
      add_set(key)
    }
    todo <- todo[!done]
  }

  # Nested bounds: a larger level must not give a larger bound at any look
  for (i in seq_len(m)) {
    pre <- sprintf("%d|", i)
    ks <- ls(cache)
    ks <- ks[startsWith(ks, pre)]
    if (length(ks) > 1L) {
      lev <- as.numeric(substring(ks, nchar(pre) + 1L))
      .check_nested_bounds(lev, do.call(rbind, lapply(ks, function(k) cache[[k]])),
                           hyp_names[i])
    }
  }

  # Decisions
  w_cache <- list()
  level_of <- function(key, i) {
    k <- format(key, scientific = FALSE)
    if (is.null(w_cache[[k]])) {
      w_cache[[k]] <<- weights_of(key)
    }
    alpha * w_cache[[k]][i]
  }
  dec <- vector("list", m)
  for (i in seq_len(m)) {
    rj <- rej_col[, i] >= 0L
    cc <- rej_col[, i] + 1L
    lk <- ifelse(rj, look0[pmax(cc, 1L)] + 1L, NA_integer_)
    at <- rej_at[, i] + 1L
    cut <- rep(NA_real_, nsim)
    cut[rj] <- tm[cbind(which(rj), at[rj])]
    lev <- rep(NA_real_, nsim)
    bnd <- rep(NA_real_, nsim)
    if (any(rj)) {
      # levels and bounds of the distinct sets at the rejections
      key_rj <- rej_set[rj, i]
      uk <- unique(key_rj)
      lev_uk <- vapply(uk, function(k) level_of(k, i), numeric(1))
      lev[rj] <- lev_uk[match(key_rj, uk)]
      ul <- unique(lev[rj])
      bl <- do.call(rbind, lapply(ul, function(l) bound_at(i, l)))
      bnd[rj] <- bl[cbind(match(lev[rj], ul), lk[rj])]
    }
    dec[[i]] <- data.frame(sim = sims, hypothesis = hyp_names[i], rejected = rj,
                           look = lk, cutoff = cut, level = lev, bound = bnd,
                           stringsAsFactors = FALSE)
  }
  decisions <- do.call(rbind, dec)
  decisions <- decisions[order(match(decisions$sim, sims),
                               match(decisions$hypothesis, hyp_names)), ]
  rownames(decisions) <- NULL
  n_rej <- rowSums(rej_col >= 0L)
  stop_fut <- fut_col >= 0L
  stop_cut <- rep(NA_real_, nsim)
  stop_cut[stop_fut] <- tm[cbind(which(stop_fut), fut_col[stop_fut] + 1L)]
  trials <- data.frame(sim = sims, n.rejected = n_rej, stop.futility = stop_fut,
                       stop.cutoff = stop_cut)
  p <- c(colMeans(rej_col >= 0L), mean(n_rej > 0L), mean(n_rej == m), mean(stop_fut))
  summ <- data.frame(quantity = c(hyp_names, "any", "all", "futility"),
                     probability = unname(p),
                     se = unname(sqrt(p * (1 - p) / nsim)),
                     stringsAsFactors = FALSE)
  ks <- ls(cache)
  bl <- lapply(ks, function(k) {
    parts <- strsplit(k, "|", fixed = TRUE)[[1L]]
    i <- as.integer(parts[1L])
    b <- cache[[k]]
    data.frame(hypothesis = hyp_names[i], level = as.numeric(parts[2L]),
               look = seq_along(b), info.frac = info.frac[[i]], upper = b,
               nominal.p = stats::pnorm(b, lower.tail = FALSE),
               stringsAsFactors = FALSE)
  })
  bounds <- do.call(rbind, bl)
  bounds <- bounds[order(match(bounds$hypothesis, hyp_names), bounds$level, bounds$look), ]
  rownames(bounds) <- NULL
  structure(list(decisions = decisions, trials = trials, summary = summ, bounds = bounds,
                 nsim = nsim, alpha = alpha, look.back = look.back, graph = graph),
            class = "graphtest_fast")
}
