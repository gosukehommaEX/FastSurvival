#' Generation in one enrollment stream per simulated trial
#'
#' Called by \code{simdata_fast()} with \code{adaptable = TRUE}, and for more
#' than two groups with the illness-death model or subgroups. The patients of
#' a simulated trial are enrolled in one stream and allocated to the groups
#' (see the section on the generation in one enrollment stream of
#' \code{?simdata_fast}); the kernel is \code{simdata_core_trial()}, whose
#' random numbers come from generators of each simulated trial made from
#' \code{seed} and \code{stream}, not from the dqrng stream of the session.
#' The specifications follow the rules of \code{simdata_fast()} with
#' \code{K = length(n)} groups: a specification is shared (not a list) or a
#' list with one element per group, and the element of a group is shared or a
#' list with one element per subgroup cell; with one group a list is per cell.
#'
#' @inheritParams simdata_fast
#' @param alloc_given \code{TRUE} when \code{alloc} was given in the call of
#'   \code{simdata_fast()}.
#' @return The data frame returned by \code{simdata_fast()}. With
#'   \code{adaptable = TRUE} it has the attribute \code{"generator"}, a list
#'   with the \code{seed} and \code{stream} used, the group sizes \code{n},
#'   and the arguments \code{args} of the call.
#' @noRd
simdata_fast_trial <- function(nsim, n, alloc, alloc_given,
                               a.time, a.rate, a.prop,
                               e.hazard, e.median, e.time,
                               e.dist, e.shape, e.scale,
                               d.hazard, d.median, d.time,
                               seed, stream, prevalence, fixed.alloc,
                               h01.hazard, h01.median, h01.time,
                               h02.hazard, h02.median, h02.time,
                               h12.hazard, h12.median, h12.time,
                               switch.prop,
                               h12.switch.hazard, h12.switch.median,
                               h12.switch.time, switch.clock,
                               h1s.hazard, h1s.median, h1s.time,
                               h12.switch.clock, switch.aft.factor,
                               h0s.hazard, h0s.median, h0s.time,
                               h01.switch.hazard, h01.switch.median,
                               h01.switch.time,
                               h02.switch.hazard, h02.switch.median,
                               h02.switch.time, e1.censor.switch,
                               d1.hazard, d1.median, d1.time, switch.start,
                               alloc.method, adaptable) {
  # The arguments of the call, kept with the data for adapt_fast().
  gen_args <- as.list(environment())
  idm <- !is.null(h01.hazard) || !is.null(h01.median) ||
    !is.null(h02.hazard) || !is.null(h02.median)

  # ---- Specifications of the model ----------------------------------------
  if (idm) {
    if (!is.null(e.hazard) || !is.null(e.median) || !is.null(e.time) ||
        !is.null(e.shape) || !is.null(e.scale) ||
        !identical(e.dist, "exponential")) {
      stop("Specify the illness-death model with 'h01.*' / 'h02.*', not ",
           "'e.hazard' / 'e.median' / 'e.dist'.")
    }
    a <- id_hazard_args(
      h01.hazard = h01.hazard, h01.median = h01.median,
      h02.hazard = h02.hazard, h02.median = h02.median,
      h12.hazard = h12.hazard, h12.median = h12.median,
      h12.switch.hazard = h12.switch.hazard,
      h12.switch.median = h12.switch.median, switch.clock = switch.clock,
      h12.switch.clock = h12.switch.clock, e1.censor.switch = e1.censor.switch,
      h1s.hazard = h1s.hazard, h1s.median = h1s.median,
      h0s.hazard = h0s.hazard, h0s.median = h0s.median,
      h01.switch.hazard = h01.switch.hazard,
      h01.switch.median = h01.switch.median,
      h02.switch.hazard = h02.switch.hazard,
      h02.switch.median = h02.switch.median,
      switch.aft.factor = switch.aft.factor, d.hazard = d.hazard,
      d.median = d.median, d1.hazard = d1.hazard, d1.median = d1.median,
      d1.time = d1.time, switch.start = switch.start)
    h01.hazard        <- a$h01.hazard
    h02.hazard        <- a$h02.hazard
    h12.hazard        <- a$h12.hazard
    h12.switch.hazard <- a$h12.switch.hazard
    h1s.hazard        <- a$h1s.hazard
    h0s.hazard        <- a$h0s.hazard
    h01.switch.hazard <- a$h01.switch.hazard
    h02.switch.hazard <- a$h02.switch.hazard
    d.hazard          <- a$d.hazard
    d1.hazard         <- a$d1.hazard
    has_dropout       <- a$has_dropout
    spec_args <- list(h01.hazard = h01.hazard, h02.hazard = h02.hazard,
                      h12.hazard = h12.hazard,
                      h12.switch.hazard = h12.switch.hazard,
                      switch.prop = switch.prop, d.hazard = d.hazard,
                      h1s.hazard = h1s.hazard, h0s.hazard = h0s.hazard,
                      h01.switch.hazard = h01.switch.hazard,
                      h02.switch.hazard = h02.switch.hazard,
                      switch.aft.factor = switch.aft.factor,
                      d1.hazard = d1.hazard)
    code <- 0L
  } else {
    id_only <- list(h12.hazard, h12.median, h12.time, switch.prop,
                    h12.switch.hazard, h12.switch.median, h12.switch.time,
                    h1s.hazard, h1s.median, h1s.time, switch.aft.factor,
                    h0s.hazard, h0s.median, h0s.time,
                    h01.switch.hazard, h01.switch.median, h01.switch.time,
                    h02.switch.hazard, h02.switch.median, h02.switch.time,
                    d1.hazard, d1.median, d1.time)
    if (!all(vapply(id_only, is.null, logical(1L))) ||
        !identical(switch.clock, "reset") ||
        !identical(h12.switch.clock, "switch") ||
        !identical(e1.censor.switch, FALSE) || switch.start > 0) {
      stop("The arguments of the transitions and the switching rules ",
           "('h12.*', 'switch.*', 'h1s.*', 'h0s.*', 'h01.switch.*', ",
           "'h02.switch.*', 'e1.censor.switch', 'd1.*', 'switch.start') are ",
           "used only with the illness-death model ('h01.*' / 'h02.*')")
    }
    code <- match(e.dist, c("exponential", "weibull", "lognormal",
                            "loglogistic")) - 1L
    if (code > 0L) {
      if (!is.null(e.hazard) || !is.null(e.median) || !is.null(e.time)) {
        stop("With 'e.dist = \"", e.dist, "\"', give 'e.shape' and ",
             "'e.scale' instead of 'e.hazard', 'e.median', and 'e.time'")
      }
      if (is.null(e.shape) || is.null(e.scale)) {
        stop("'e.shape' and 'e.scale' must be supplied with 'e.dist = \"",
             e.dist, "\"'")
      }
    } else {
      if (!is.null(e.shape) || !is.null(e.scale)) {
        stop("'e.shape' and 'e.scale' are used with 'e.dist' other than ",
             "\"exponential\"")
      }
      if (!is.null(e.hazard) && !is.null(e.median)) {
        stop("Specify exactly one of 'e.hazard' and 'e.median', not both")
      }
      if (is.null(e.hazard) && is.null(e.median)) {
        stop("One of 'e.hazard' or 'e.median' must be supplied")
      }
      if (!is.null(e.median)) e.hazard <- convert_median_to_hazard(e.median)
    }
    if (!is.null(d.hazard) && !is.null(d.median)) {
      stop("Specify exactly one of 'd.hazard' and 'd.median', not both")
    }
    if (!is.null(d.median)) d.hazard <- convert_median_to_hazard(d.median)
    has_dropout <- !is.null(d.hazard)
    spec_args <- list(e.hazard = e.hazard, d.hazard = d.hazard,
                      e.shape = e.shape, e.scale = e.scale)
  }

  # ---- Groups ---------------------------------------------------------------
  use_sub <- !is.null(prevalence)
  gs_prev <- use_sub && is_group_specific_prev(prevalence)
  if (length(n) >= 2L) {
    n_grp <- n
  } else if (alloc_given) {
    if (!is.numeric(alloc) || length(alloc) < 2L || any(!is.finite(alloc)) ||
        any(alloc <= 0)) {
      stop("'alloc' must be a numeric vector of at least two positive values")
    }
    n_grp <- accrual_cell_counts(as.integer(n), alloc / sum(alloc))
  } else {
    # Two groups when a specification is per group, as in the paths of 2.0.0:
    # without subgroups any list, with subgroups a length-two list with a list
    # element (per-cell values within a group) or a group-specific prevalence.
    any_list   <- any(vapply(spec_args, is.list, logical(1L)))
    any_nested <- any(vapply(spec_args, function(x) {
      is.list(x) && length(x) == 2L && any(vapply(x, is.list, logical(1L)))
    }, logical(1L)))
    two <- if (use_sub) gs_prev || any_nested else any_list
    n_grp <- if (two) split_total(n, alloc) else n
  }
  n_grp <- as.integer(round(n_grp))
  G <- length(n_grp)
  check_output_size(nsim, n_grp)
  nsim <- round(nsim)
  N <- sum(n_grp)

  # ---- Subgroups ------------------------------------------------------------
  if (gs_prev) {
    if (G != 2L) {
      stop("A group-specific 'prevalence' (control and treatment) requires ",
           "two groups")
    }
    specs <- list(build_prevalence_spec(prevalence[["control"]]),
                  build_prevalence_spec(prevalence[["treatment"]]))
    lev_c <- apply(specs[[1L]]$level_table, 2L, max)
    lev_t <- apply(specs[[2L]]$level_table, 2L, max)
    if (specs[[1L]]$n_cell != specs[[2L]]$n_cell ||
        length(lev_c) != length(lev_t) || any(lev_c != lev_t)) {
      stop("'control' and 'treatment' prevalence must use the same ",
           "number of factors and the same number of levels per factor")
    }
  } else if (use_sub) {
    specs <- rep(list(build_prevalence_spec(prevalence)), G)
  } else {
    specs <- NULL
  }
  n_cell <- if (use_sub) specs[[1L]]$n_cell else 1L
  level_table <- if (use_sub) {
    matrix(as.integer(specs[[1L]]$level_table),
           nrow = nrow(specs[[1L]]$level_table))
  } else {
    matrix(integer(0), nrow = 1L, ncol = 0L)
  }
  sub_names <- if (use_sub) specs[[1L]]$sub_names else character(0)
  cum_prev  <- lapply(seq_len(G), function(g) {
    if (use_sub) as.numeric(specs[[g]]$cum_prev) else 1
  })
  cell_prob <- lapply(seq_len(G), function(g) {
    if (use_sub) as.numeric(specs[[g]]$cell_prob) else 1
  })

  # ---- Cell specifications --------------------------------------------------
  pick_g <- function(x, g, nm) {
    if (G >= 2L && is.list(x)) {
      if (length(x) != G) {
        stop("For a simulation with ", G, " groups, ", spec_arg_label(nm),
             " must be a single (shared) specification or a list with one ",
             "element per group; it is a list of length ", length(x), ".")
      }
      return(x[[g]])
    }
    x
  }
  pick_c <- function(x, cc, nm) {
    if (!is.list(x)) return(x)
    if (length(x) != n_cell) {
      stop("A per-cell list for ", spec_arg_label(nm),
           " must have one element per subgroup cell (", n_cell,
           " here) but has ", length(x), ".")
    }
    x[[cc]]
  }
  cell_spec <- function(x, g, cc, nm) pick_c(pick_g(x, g, nm), cc, nm)

  empty_spec <- list(hazard = 1, fin_time = numeric(0), cum_haz = numeric(0))
  if (idm) {
    cells <- lapply(seq_len(G), function(g) {
      id_group_cells(
        g = g, n_cell = n_cell, cell_spec = cell_spec, h01.hazard = h01.hazard,
        h01.time = h01.time, h02.hazard = h02.hazard, h02.time = h02.time,
        h12.hazard = h12.hazard, h12.time = h12.time,
        switch.prop = switch.prop, h12.switch.hazard = h12.switch.hazard,
        h12.switch.time = h12.switch.time, has_dropout = has_dropout,
        d.hazard = d.hazard, d.time = d.time, h1s.hazard = h1s.hazard,
        h1s.time = h1s.time, h0s.hazard = h0s.hazard, h0s.time = h0s.time,
        h01.switch.hazard = h01.switch.hazard,
        h01.switch.time = h01.switch.time,
        h02.switch.hazard = h02.switch.hazard,
        h02.switch.time = h02.switch.time,
        switch.aft.factor = switch.aft.factor, switch.clock = switch.clock,
        h12.switch.clock = h12.switch.clock,
        e1.censor.switch = e1.censor.switch, d1.hazard = d1.hazard,
        d1.time = d1.time, switch.start = switch.start)
    })
  } else {
    cells <- lapply(seq_len(G), function(g) {
      par <- dist_cell_par(pick_g(e.shape, g, "e.shape"),
                           pick_g(e.scale, g, "e.scale"), n_cell, code)
      lapply(seq_len(n_cell), function(cc) {
        e <- if (code == 0L) {
          piecewise_precompute(cell_spec(e.hazard, g, cc, "e.hazard"),
                               cell_spec(e.time, g, cc, "e.time"), "e")
        } else {
          empty_spec
        }
        d <- if (has_dropout) {
          piecewise_precompute(cell_spec(d.hazard, g, cc, "d.hazard"),
                               cell_spec(d.time, g, cc, "d.time"), "d")
        } else {
          empty_spec
        }
        list(e_haz = e$hazard, e_fin = e$fin_time, e_cum = e$cum_haz,
             dist = as.integer(code), shape = par[[cc]][1L],
             scale = par[[cc]][2L],
             d_haz = d$hazard, d_fin = d$fin_time, d_cum = d$cum_haz)
      })
    })
  }

  # ---- Accrual: the expected cumulative number enrolled -------------------
  acc <- resolve_karm_accrual(N, a.time, a.rate, a.prop)
  a_time_full <- acc$a.time_full
  # With rates the expected numbers come from the rates, so that they do not
  # depend on N (only the end of an open last interval does).
  acc_cum <- if (!is.null(a.rate)) {
    c(0, cumsum(a.rate * diff(a_time_full)))
  } else {
    N * c(0, cumsum(acc$a_int_prob))
  }
  acc_cum[length(acc_cum)] <- N

  # ---- Allocation ----------------------------------------------------------
  cum_alloc <- cumsum(n_grp) / N
  cum_alloc[G] <- 1

  # ---- Seed ----------------------------------------------------------------
  if (is.null(seed)) {
    # A seed from the current state of the dqrng generator.
    seed   <- floor(dqrng::dqrunif(1L) * 2^52)
    stream <- 0
  } else if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
             abs(seed - round(seed)) > 1e-8 || abs(seed) > 2^53) {
    stop("'seed' must be a single whole number")
  }
  seed <- round(seed)
  if (is.null(stream)) stream <- 0

  out <- simdata_core_trial(
    as.integer(nsim), n_grp, as.numeric(a_time_full), as.numeric(acc_cum),
    if (identical(alloc.method, "simple")) 1L else 0L, as.numeric(cum_alloc),
    as.integer(n_cell), cum_prev, cell_prob, isTRUE(fixed.alloc),
    level_table, as.character(sub_names), if (idm) 1L else 0L, cells,
    has_dropout, idm && !is.null(d1.hazard), as.numeric(switch.start),
    as.numeric(seed), as.numeric(stream), list())
  if (isTRUE(adaptable)) {
    attr(out, "generator") <- list(seed = seed, stream = stream, n = n_grp,
                                   args = gen_args)
  }
  out
}
