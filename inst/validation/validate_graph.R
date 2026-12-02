# Validation of the graphical multiple testing procedure of graphtest_fast()
# (FastSurvival 2.1.0) against graphicalMCP, lrstat, gMCPLite,
# DesignComplexSurvival and an independent implementation in Python.
#
# Run from the package root with the version to be validated installed (for
# example after devtools::install()) or loaded with devtools::load_all():
#   source("inst/validation/validate_graph.R")
# The run takes about 15 minutes, about 7 of them for graphicalMCP (the time
# of each part is reported). It writes to inst/validation/results/:
#   validate_graph_results.csv     one row per comparison
#   validate_graph_mismatches.csv  the trials whose decisions differ from a
#                                  reference (only the header when none do)
#   validate_graph_summary.md      summary, generated from the results
#
# Designs: inst/validation/reference/graph_designs.csv and
# graph_transition.csv. They and the other reference files were written by
# tools/graphtest/make_validation_reference.py of the development repository;
# their MD5 are checked against graph_reference_info.txt. D1 to D5 are group
# sequential designs: PFS and OS with a futility rule on PFS (D1), the graph
# of the case study of Maurer and Bretz (2013) with four spending functions
# (D2), hypotheses with different analyses (D3), three arms on two endpoints
# (D4) and Haybittle-Peto type bounds (D5). F1 and F2 are fixed designs. The
# statistics are on the benefit-positive scale (direction = "upper"), and the
# analyses are numbered 1, 2, ... (the column cutoff).
#
# 1. Decisions in each simulated trial (PASS when no trial differs):
#    a. Python (the shared set: 300 trials of each group sequential design
#       and 500 of each fixed design, graph_z.csv): the decisions of the
#       independent implementation of tools/graphtest/graph_reference.py
#       (the graph is updated along the path of the rejections) with bounds
#       from the recursion of tools/dcs_port/py/gsref.py
#       (graph_reference_decisions.csv): the analysis at which each
#       hypothesis is rejected, the look whose statistic crossed, and the
#       analysis of a futility stop, with look_back = FALSE and TRUE.
#    b. graphicalMCP::graph_test_shortcut_gsd() with look_back = FALSE and
#       TRUE, for a few trials of the shared set (n_gm below), taken in the
#       order used for the column gmcp of the reference: first the trials
#       whose decisions in the reference depend on look_back, then those
#       with some but not all hypotheses rejected. graphicalMCP finds each
#       repeated p-value by root finding over the bounds, which takes about
#       3 seconds at the third look of a hypothesis (2026-11-29: the 100
#       trials of D1 with both settings of look_back took 677 seconds).
#       graphicalMCP::graph_test_shortcut() is used for all trials of the
#       fixed designs. Compared: the analysis at which each hypothesis is
#       rejected.
#    c. lrstat::fseqbon() with lookback = FALSE (the analysis at which each
#       hypothesis is rejected) and TRUE (whether it is rejected), for the
#       shared set and for 2000 further trials of each of D1, D2 and D4 drawn
#       in R. fseqbon() computes the bounds in each trial (about 1 ms per
#       trial with two hypotheses: 1.2 million trials took about 20 minutes
#       in inst/validation/compare_graph_lrstat.R of DesignComplexSurvival,
#       and more with more hypotheses). The decisions are compared up to the
#       last analysis k1 up to which every hypothesis has a look at every
#       analysis (D1: analyses 1 and 2, as PFS has no look at analysis 3),
#       given to fseqbon() as its argument k1. In lrstat 0.3.4, fseqbon()
#       passes the information and spending times of a hypothesis with fewer
#       looks than the analyses up to k1 to getBoundcpp() with missing
#       values (src/multiplicity.cpp), and getBoundcpp() then replaces both
#       by equally spaced values with the current look as the last one
#       (src/generic_design.cpp), so that the whole level of PFS of D1 would
#       be spent at its first look (seen on 2026-11-29 when D1 was compared
#       up to analysis 3). D3 is not compared (fseqbon() needs weights that
#       add up to 1) and D5 neither (lrstat has no Haybittle-Peto type
#       spending).
#    d. gMCPLite::graphTest() for the fixed designs: whether each hypothesis
#       is rejected.
#    graphicalMCP, lrstat and gMCPLite have no futility rule. For D1 the
#    futility stop of graphtest_fast() is applied to their decisions
#    afterwards (the decisions up to an analysis depend only on the
#    statistics up to that analysis), except for lrstat with lookback = TRUE,
#    whose result is the first look at which a bound is crossed and which is
#    compared with graphtest_fast() without the futility rule.
#    A trial whose decisions differ is EXPLAINED (E6 of
#    inst/validation/explained.csv) when one of its statistics lies within
#    the tolerance of the reference (Python 1e-6, graphicalMCP 5e-4, lrstat
#    1e-5, gMCPLite 1e-8) of a bound of its hypothesis at a level of the
#    graph (graph_reference_bounds.csv) or of its futility bound, and, for a
#    trial of the shared set, the Python reference agrees with
#    graphtest_fast(). A comparison is EXPLAINED when all its differing
#    trials are, and FAIL otherwise.
# 2. Bounds (Python): the bounds of graphtest_fast() at every level it used
#    (component bounds) and at the rejections (columns level and bound of
#    the decisions) against the bounds of the reference at the same level
#    (PASS within 1e-6; a level that is not a level of the graph is FAIL).
# 3. DesignComplexSurvival::gs_prob_mtp() (two hypotheses with recycling of
#    the level): the probabilities of rejecting each hypothesis at each
#    analysis, of rejecting the first, the second, both and at least one,
#    and of stopping for futility at each interim analysis, against the
#    proportions of 100000 simulated trials with the statistics drawn from
#    the same multivariate normal distribution, under the alternative, the
#    global null hypothesis and with one of the two hypotheses true (PASS
#    within 4 standard errors).
#      M1  D1
#      M2  both hypotheses at three analyses, weights 0.6 and 0.4, fractions
#          0.5 and 1 of the level passed on, Hwang-Shih-DeCani (gamma -4) and
#          O'Brien-Fleming type spending
#      M3  the first hypothesis at analyses 1 and 3 with a futility rule, the
#          second at analyses 2 and 3, full recycling, power (rho 2) and
#          Pocock type spending
# 4. Familywise error rate: for D1, D2 and D3 and every nonempty set of true
#    null hypotheses (the other hypotheses with mean 8 at their first look,
#    independent hypotheses), the proportion of 50000 simulated trials that
#    reject a true null hypothesis, with look_back = FALSE and TRUE (PASS
#    when at most alpha + 4 sqrt(alpha (1 - alpha) / 50000)).
# 5. Speed (INFO): the median time of five calls of graphtest_fast() for six
#    hypotheses with three looks and 10000 trials (target: 1 second).
# A package that is not installed is reported as INFO.
#
# Self-check: (1) at least one comparison is PASS; (2) with the rejections of
# graphtest_fast() negated, every comparison of decisions that was PASS or
# EXPLAINED is FAIL; (3) without the tolerance of E6, every comparison that
# was EXPLAINED is FAIL; (4) with the bounds of graphtest_fast() increased by
# 1e-5 and its probabilities by 0.02, every comparison of bounds and of
# probabilities with DesignComplexSurvival that was PASS is FAIL; (5) for
# each design of 4, graphtest_fast() at the level 2 alpha, applied to the
# trials of the set of true null hypotheses with the largest familywise error
# rate, gives a familywise error rate above the limit of 4.

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
stopifnot(exists("graphtest_fast", envir = asNamespace("FastSurvival")))

res_dir <- file.path("inst", "validation", "results")
ref_dir <- file.path("inst", "validation", "reference")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
has <- function(pkg) requireNamespace(pkg, quietly = TRUE)
ver <- function(p) {
  if (has(p)) as.character(utils::packageVersion(p)) else "not installed"
}
t0 <- proc.time()[["elapsed"]]
elapsed <- function() proc.time()[["elapsed"]] - t0
explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"),
                             stringsAsFactors = FALSE)
explained <- explained[explained$script == "validate_graph.R", ]
stopifnot(identical(explained$id, "E6"))
tol_near <- c(Python = 1e-6, graphicalMCP = 5e-4, lrstat = 1e-5, gMCPLite = 1e-8)
tol_bound <- 1e-6
n_lrstat <- 2000L
n_dcs <- 100000L
n_fwer <- 50000L
# Trials compared with graphicalMCP::graph_test_shortcut_gsd() for each
# design and setting of look_back (about 6 to 9 minutes in all)
n_gm <- list(`FALSE` = c(D1 = 10L, D2 = 4L, D3 = 10L, D4 = 20L, D5 = 4L),
             `TRUE` = c(D1 = 10L, D2 = 6L, D3 = 15L, D4 = 20L, D5 = 6L))

# Reference files ------------------------------------------------------------
info_lines <- readLines(file.path(ref_dir, "graph_reference_info.txt"))
md5_lines <- grep("^MD5 ", info_lines, value = TRUE)
md5_ref <- sub("^MD5 ([0-9a-f]{32}) .*$", "\\1", md5_lines)
md5_files <- sub("^MD5 [0-9a-f]{32} ", "", md5_lines)
md5_now <- unname(tools::md5sum(file.path(ref_dir, md5_files)))
if (length(md5_files) != 5L || !identical(md5_now, md5_ref)) {
  stop("The reference files in ", ref_dir, " do not match graph_reference_info.txt.",
       call. = FALSE)
}
rd <- function(f, ...) {
  utils::read.csv(file.path(ref_dir, f), stringsAsFactors = FALSE, ...)
}
des_tab <- rd("graph_designs.csv", colClasses = "character")
tr_tab <- rd("graph_transition.csv")
z_tab <- rd("graph_z.csv")
dec_tab <- rd("graph_reference_decisions.csv")
bnd_tab <- rd("graph_reference_bounds.csv")

num <- function(x) {
  if (!nzchar(x)) NULL else as.numeric(strsplit(x, ";", fixed = TRUE)[[1L]])
}
make_design <- function(dn) {
  d <- des_tab[des_tab$design == dn, ]
  d <- d[order(as.integer(d$hypothesis)), ]
  m <- nrow(d)
  hyps <- lapply(seq_len(m), function(i) {
    list(name = d$name[i], w = as.numeric(d$weight[i]), sf = d$sf[i],
         param = num(d$param[i]), analyses = as.integer(num(d$analyses[i])),
         info = num(d$info_frac[i]), theta = as.numeric(d$theta[i]),
         load = as.numeric(d$loading[i]), futility = num(d$futility[i]))
  })
  g <- tr_tab[tr_tab$design == dn, ]
  G <- matrix(0, m, m)
  G[cbind(g$from, g$to)] <- g$g
  list(name = dn, type = d$type[1L], alpha = as.numeric(d$alpha[1L]),
       n_sim = as.integer(d$n_sim[1L]), seed = as.integer(d$seed[1L]), hyps = hyps,
       w = vapply(hyps, function(h) h$w, numeric(1)), G = G, names = d$name)
}
designs <- lapply(unique(des_tab$design), make_design)
names(designs) <- unique(des_tab$design)

# Helpers ----------------------------------------------------------------------
# Columns of the statistics: hypothesis, look within the hypothesis, analysis
des_cols <- function(des) {
  nl <- vapply(des$hyps, function(h) length(h$analyses), integer(1))
  list(hyp = rep(seq_along(nl), nl), look = unlist(lapply(nl, seq_len)),
       analysis = unlist(lapply(des$hyps, function(h) h$analyses)), nl = nl)
}
shared_z <- function(des) {
  zz <- z_tab[z_tab$design == des$name, ]
  zz <- zz[order(zz$sim), ]
  stopifnot(nrow(zz) == des$n_sim)
  z <- as.matrix(zz[, paste0("z", seq_len(sum(des_cols(des)$nl))), drop = FALSE])
  storage.mode(z) <- "double"
  unname(z)
}
rowcum <- function(x) {
  if (ncol(x) > 1L) {
    for (j in 2:ncol(x)) {
      x[, j] <- x[, j - 1L] + x[, j]
    }
  }
  x
}
# Statistics of n trials drawn in R as in make_validation_reference.py: the
# score of hypothesis i is theta_i t + sqrt(l_i) W_0(t) + sqrt(1 - l_i) W_i(t)
# on its information fractions t
draw_z <- function(des, n, theta = NULL, load = NULL) {
  hs <- des$hyps
  if (is.null(theta)) theta <- vapply(hs, function(h) h$theta, numeric(1))
  if (is.null(load)) load <- vapply(hs, function(h) h$load, numeric(1))
  tall <- sort(unique(unlist(lapply(hs, function(h) h$info))))
  w0 <- rowcum(matrix(stats::rnorm(n * length(tall)), n) *
                 rep(sqrt(diff(c(0, tall))), each = n))
  out <- lapply(seq_along(hs), function(i) {
    tt <- hs[[i]]$info
    k <- length(tt)
    wi <- rowcum(matrix(stats::rnorm(n * k), n) * rep(sqrt(diff(c(0, tt))), each = n))
    s <- matrix(theta[i] * tt, n, k, byrow = TRUE) +
      sqrt(load[i]) * w0[, match(tt, tall), drop = FALSE] + sqrt(1 - load[i]) * wi
    s / matrix(sqrt(tt), n, k, byrow = TRUE)
  })
  do.call(cbind, out)
}
# Mean and covariance of the statistics of draw_z()
z_moments <- function(des, theta = NULL, load = NULL) {
  hs <- des$hyps
  if (is.null(theta)) theta <- vapply(hs, function(h) h$theta, numeric(1))
  if (is.null(load)) load <- vapply(hs, function(h) h$load, numeric(1))
  cs <- des_cols(des)
  tt <- unlist(lapply(hs, function(h) h$info))
  r <- sqrt(outer(tt, tt, pmin) / outer(tt, tt, pmax))
  ld <- sqrt(outer(load[cs$hyp], load[cs$hyp]))
  list(mean = theta[cs$hyp] * sqrt(tt),
       sigma = r * ifelse(outer(cs$hyp, cs$hyp, "=="), 1, ld))
}

# graphtest_fast()
fs_data <- function(des, z) {
  cs <- des_cols(des)
  n <- nrow(z)
  dat <- lapply(seq_along(des$hyps), function(i) {
    cc <- which(cs$hyp == i)
    k <- length(cc)
    data.frame(sim = rep(seq_len(n), each = k), look = rep(seq_len(k), n),
               cutoff = rep(as.numeric(des$hyps[[i]]$analyses), n),
               z = as.vector(t(z[, cc, drop = FALSE])))
  })
  names(dat) <- des$names
  dat
}
fs_futility <- function(des) {
  f <- which(vapply(des$hyps, function(h) !is.null(h$futility), logical(1)))
  if (!length(f)) NULL else list(hypothesis = des$names[f], bound = des$hyps[[f]]$futility)
}
fs_call <- function(des, dat, look_back, futility = TRUE, alpha = des$alpha) {
  graphtest_fast(dat, graph_fast(des$w, des$G, names = des$names), alpha = alpha,
                 col = "z", direction = "upper",
                 sf.eff = vapply(des$hyps, function(h) h$sf, character(1)),
                 param.eff = lapply(des$hyps, function(h) h$param),
                 info.frac = lapply(des$hyps, function(h) h$info),
                 look.back = look_back, futility = if (futility) fs_futility(des))
}
# Decisions as matrices: analysis of the rejection and look whose statistic
# crossed (0 for none), and analysis of the futility stop (0 for none)
fs_run <- function(des, z, look_back, futility = TRUE, alpha = des$alpha) {
  r <- fs_call(des, fs_data(des, z), look_back, futility, alpha)
  n <- nrow(z)
  m <- length(des$hyps)
  d <- r$decisions
  list(res = r,
       a = matrix(ifelse(d$rejected, as.integer(round(d$cutoff)), 0L), n, m, byrow = TRUE),
       k = matrix(ifelse(d$rejected, as.integer(d$look), 0L), n, m, byrow = TRUE),
       fut = ifelse(r$trials$stop.futility, as.integer(round(r$trials$stop.cutoff)), 0L))
}

# Python reference
py_dec <- function(des, look_back) {
  d <- dec_tab[dec_tab$design == des$name & dec_tab$look_back == as.integer(look_back), ]
  d <- d[order(d$sim), ]
  stopifnot(nrow(d) == des$n_sim)
  m <- length(des$hyps)
  list(a = unname(as.matrix(d[, paste0("a", seq_len(m)), drop = FALSE])),
       k = unname(as.matrix(d[, paste0("k", seq_len(m)), drop = FALSE])),
       fut = d$fut, gmcp = d$gmcp == 1L)
}
py_agree <- function(des, look_back, fsr) {
  py <- py_dec(des, look_back)
  rowSums(cbind(fsr$a, fsr$k, fsr$fut) != cbind(py$a, py$k, py$fut)) == 0L
}

# Trials with a statistic within tol of a bound of its hypothesis at a level
# of the graph (reference bounds) or of its futility bound
near_trials <- function(des, z, tol) {
  cs <- des_cols(des)
  b <- bnd_tab[bnd_tab$design == des$name, ]
  near <- rep(FALSE, nrow(z))
  for (cc in seq_along(cs$hyp)) {
    i <- cs$hyp[cc]
    bb <- b$bound[b$hypothesis == i & b$look == cs$look[cc]]
    fb <- des$hyps[[i]]$futility
    if (!is.null(fb) && cs$look[cc] <= length(fb)) {
      bb <- c(bb, fb[cs$look[cc]])
    }
    bb <- bb[is.finite(bb)]
    if (length(bb)) {
      dmin <- apply(abs(outer(z[, cc], bb, "-")), 1L, min)
      near <- near | (!is.na(dmin) & dmin <= tol)
    }
  }
  near
}

# Futility stop of the design applied to decisions without a futility rule
# (matrix a of the analyses of the rejections)
post_futility <- function(des, a, z) {
  fut <- rep(0L, nrow(a))
  f <- which(vapply(des$hyps, function(h) !is.null(h$futility), logical(1)))
  if (length(f)) {
    cs <- des_cols(des)
    fb <- des$hyps[[f]]$futility
    for (k in seq_along(fb)) {
      an <- des$hyps[[f]]$analyses[k]
      cc <- which(cs$hyp == f & cs$look == k)
      hit <- fut == 0L & (a[, f] == 0L | a[, f] > an) & !is.na(fb[k]) & z[, cc] < fb[k]
      fut[hit] <- an
    }
    stop_at <- ifelse(fut > 0L, fut, .Machine$integer.max)
    a[a > stop_at] <- 0L
  }
  list(a = a, fut = fut)
}

# Results ------------------------------------------------------------------------
rows <- list()
dec_store <- list()
bound_store <- list()
mism <- list()
add_row <- function(source, design, look_back = "", set = "", quantity, n = NA_integer_,
                    mismatches = NA_integer_, near = NA_integer_, value = NA_real_,
                    reference_value = NA_real_, se = NA_real_, criterion = "",
                    verdict, note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    source = source, design = design, look_back = as.character(look_back), set = set,
    quantity = quantity, n = as.integer(n), mismatches = as.integer(mismatches),
    near = as.integer(near), value = as.numeric(value),
    reference_value = as.numeric(reference_value), se = as.numeric(se),
    criterion = criterion, verdict = verdict, note = note, stringsAsFactors = FALSE)
}
judge_dec <- function(fs, ref, near, agree) {
  mis <- rowSums(fs != ref) > 0L
  ok <- near & agree
  v <- if (!any(mis)) "PASS" else if (all(ok[mis])) "EXPLAINED" else "FAIL"
  list(mis = mis, verdict = v)
}
add_dec <- function(source, des, look_back, set, quantity, fs, ref, z, near,
                    agree = NULL, sims = seq_len(nrow(fs))) {
  if (is.null(agree)) agree <- rep(TRUE, nrow(fs))
  j <- judge_dec(fs, ref, near, agree)
  add_row(source, des$name, look_back, set, quantity, n = nrow(fs),
          mismatches = sum(j$mis), near = sum(j$mis & near), value = mean(j$mis),
          reference_value = 0,
          criterion = sprintf("trials:0 (E6: %g)", tol_near[[source]]), verdict = j$verdict)
  dec_store[[length(dec_store) + 1L]] <<- list(row = length(rows), fs = fs, ref = ref,
                                               near = near, agree = agree)
  if (any(j$mis)) {
    w <- which(j$mis)
    mism[[length(mism) + 1L]] <<- data.frame(
      source = source, design = des$name, look_back = as.character(look_back), set = set,
      quantity = quantity, sim = sims[w], near = near[w], python_agrees = agree[w],
      graphtest_fast = apply(fs[w, , drop = FALSE], 1L, paste, collapse = " "),
      reference = apply(ref[w, , drop = FALSE], 1L, paste, collapse = " "),
      z = apply(z[w, , drop = FALSE], 1L, function(v) paste(format(v, digits = 8),
                                                          collapse = " ")),
      stringsAsFactors = FALSE)
  }
}

# 1a. Python ---------------------------------------------------------------------
message("1. Decisions against the Python reference ...")
fs_shared <- list()
for (dn in names(designs)) {
  des <- designs[[dn]]
  z <- shared_z(des)
  near_py <- near_trials(des, z, tol_near[["Python"]])
  for (lb in if (des$type == "fixed") FALSE else c(FALSE, TRUE)) {
    r <- fs_run(des, z, lb)
    fs_shared[[paste(dn, lb)]] <- r
    py <- py_dec(des, lb)
    add_dec("Python", des, lb, "shared", "analysis, look and futility stop",
            cbind(r$a, r$k, r$fut), cbind(py$a, py$k, py$fut), z, near_py)
  }
}

# 2. Bounds against the Python reference
for (dn in names(designs)) {
  des <- designs[[dn]]
  b_py <- bnd_tab[bnd_tab$design == dn, ]
  cand <- NULL
  for (lb in if (des$type == "fixed") FALSE else c(FALSE, TRUE)) {
    r <- fs_shared[[paste(dn, lb)]]$res
    bt <- r$bounds[r$bounds$level > 0, c("hypothesis", "level", "look", "upper")]
    dd <- r$decisions[r$decisions$rejected, c("hypothesis", "level", "look", "bound")]
    names(dd)[4L] <- "upper"
    cand <- rbind(cand, bt, dd)
  }
  hyp <- match(cand$hypothesis, des$names)
  diffs <- vapply(seq_len(nrow(cand)), function(q) {
    s <- b_py[b_py$hypothesis == hyp[q] & b_py$look == cand$look[q], ]
    if (!nrow(s)) {
      return(NA_real_)
    }
    j <- which.min(abs(s$level - cand$level[q]))
    if (abs(s$level[j] - cand$level[q]) > 1e-12 * cand$level[q]) NA_real_ else
      cand$upper[q] - s$bound[j]
  }, numeric(1))
  bad <- sum(is.na(diffs))
  add_row("Python", dn, "", "shared", "bounds", n = length(diffs),
          value = if (bad < length(diffs)) max(abs(diffs), na.rm = TRUE) else NA_real_,
          reference_value = 0, criterion = sprintf("abs:%g", tol_bound),
          verdict = if (bad == 0L && all(abs(diffs) <= tol_bound)) "PASS" else "FAIL",
          note = if (bad > 0L) sprintf("%d levels are not levels of the graph", bad) else "")
  bound_store[[length(bound_store) + 1L]] <- list(row = length(rows), diffs = diffs)
}

# 1b. graphicalMCP ---------------------------------------------------------------
# Cumulative proportions of the level spent by the Haybittle-Peto type bounds
# at the initial level lev0 (fixed interim bounds qnorm(1 - p1))
hp_props_mvn <- function(tt, lev0, p1) {
  k <- length(tt)
  b <- stats::qnorm(p1, lower.tail = FALSE)
  corr <- sqrt(outer(tt, tt, pmin) / outer(tt, tt, pmax))
  cum <- vapply(seq_len(k - 1L), function(j) {
    if (j == 1L) {
      stats::pnorm(b, lower.tail = FALSE)
    } else {
      1 - mvtnorm::pmvnorm(upper = rep(b, j), corr = corr[seq_len(j), seq_len(j)],
                           algorithm = mvtnorm::TVPACK(abseps = 1e-12))[[1L]]
    }
  }, numeric(1))
  c(cum / lev0, 1)
}
gm_spending <- function(h, alpha0) {
  switch(h$sf,
    OF = graphicalMCP::spending_of,
    Pocock = graphicalMCP::spending_pocock,
    HSD = local({
      g <- h$param
      function(alpha, info_frac) graphicalMCP::spending_hsd(alpha, info_frac, gamma = g)
    }),
    power = local({
      rho <- h$param
      function(alpha, info_frac) alpha * pmin(info_frac, 1)^rho
    }),
    HP = local({
      props <- hp_props_mvn(h$info, alpha0 * h$w, h$param)
      tt <- h$info
      function(alpha, info_frac) alpha * props[match(info_frac, tt)]
    }),
    stop("No graphicalMCP spending function for sf = ", h$sf, call. = FALSE))
}
# Trials in the order used for the column gmcp of the reference: first those
# whose analyses of the rejections in the reference differ between the two
# settings of look_back, then those with some but not all hypotheses rejected
# (look_back = FALSE), then the others, each group in the order of the trials
gm_order <- function(des) {
  m <- length(des$hyps)
  p0 <- py_dec(des, FALSE)
  p1 <- py_dec(des, TRUE)
  nr <- rowSums(p0$a > 0L)
  score <- ifelse(rowSums(p0$a != p1$a) > 0L, 0L, ifelse(nr > 0L & nr < m, 1L, 2L))
  order(score, seq_len(des$n_sim))
}
gm_time <- NA_real_
if (has("graphicalMCP")) {
  message("1b. Decisions against graphicalMCP (the longest part) ...")
  t_gm <- elapsed()
  for (dn in names(designs)) {
    t_d <- elapsed()
    des <- designs[[dn]]
    m <- length(des$hyps)
    cs <- des_cols(des)
    z <- shared_z(des)
    gmg <- graphicalMCP::graph_create(des$w, des$G, hyp_names = des$names)
    if (des$type == "fixed") {
      sel <- which(py_dec(des, FALSE)$gmcp)
      zs <- z[sel, , drop = FALSE]
      near_gm <- near_trials(des, zs, tol_near[["graphicalMCP"]])
      rj <- t(vapply(sel, function(s) {
        out <- graphicalMCP::graph_test_shortcut(gmg, p = stats::pnorm(z[s, ], lower.tail = FALSE),
                                                 alpha = des$alpha)
        as.integer(out$outputs$rejected)
      }, integer(m)))
      fsr <- fs_shared[[paste(dn, FALSE)]]
      add_dec("graphicalMCP", des, FALSE, "shared", "rejected",
              (fsr$a[sel, , drop = FALSE] > 0L) * 1L, rj, zs, near_gm,
              py_agree(des, FALSE, fsr)[sel], sims = sel)
    } else {
      kmax <- max(cs$analysis)
      info_mat <- matrix(NA_real_, m, kmax)
      info_mat[cbind(cs$hyp, cs$analysis)] <- unlist(lapply(des$hyps, function(h) h$info))
      sfl <- lapply(des$hyps, gm_spending, alpha0 = des$alpha)
      for (lb in c(FALSE, TRUE)) {
        sel <- utils::head(gm_order(des), n_gm[[as.character(lb)]][[dn]])
        # the trials are among those of the column gmcp of the reference
        stopifnot(all(py_dec(des, FALSE)$gmcp[sel]))
        zs <- z[sel, , drop = FALSE]
        near_gm <- near_trials(des, zs, tol_near[["graphicalMCP"]])
        t_lb <- elapsed()
        a <- matrix(0L, length(sel), m)
        for (q in seq_along(sel)) {
          p <- matrix(NA_real_, m, kmax)
          p[cbind(cs$hyp, cs$analysis)] <- stats::pnorm(zs[q, ], lower.tail = FALSE)
          # the Genz-Bretz algorithm of graphicalMCP uses the random number
          # generator
          set.seed(des$seed + sel[q])
          out <- graphicalMCP::graph_test_shortcut_gsd(gmg, p, alpha = des$alpha,
                                                       info_frac = info_mat,
                                                       spending_fn = sfl,
                                                       look_back = lb)$outputs
          a[q, ] <- ifelse(out$rejected, as.integer(out$decision_at), 0L)
        }
        ph <- post_futility(des, a, zs)
        fsr <- fs_shared[[paste(dn, lb)]]
        add_dec("graphicalMCP", des, lb, "shared", "analysis and futility stop",
                cbind(fsr$a, fsr$fut)[sel, , drop = FALSE], cbind(ph$a, ph$fut), zs,
                near_gm, py_agree(des, lb, fsr)[sel], sims = sel)
        message(sprintf("   %s, look_back = %s: %d trials in %.0f seconds", dn, lb,
                        length(sel), elapsed() - t_lb))
      }
    }
    message(sprintf("   %s: %.0f seconds", dn, elapsed() - t_d))
  }
  gm_time <- elapsed() - t_gm
} else {
  add_row("graphicalMCP", "all", quantity = "decisions", verdict = "INFO",
          note = "graphicalMCP is not installed")
}

# 1c. lrstat -------------------------------------------------------------------------
lr_type <- c(OF = "sfOF", Pocock = "sfP", HSD = "sfHSD", power = "sfKD")
# Decisions of lrstat::fseqbon(): the first look at which each hypothesis is
# rejected (0 for none). At an analysis at which a hypothesis has no look, its
# information and spending time are those of its previous look (or of its
# first look), as in inst/validation/compare_graph_lrstat.R of
# DesignComplexSurvival. Only the analyses up to k1 (lr_k1()) are given.
lr_run <- function(des, z, lookback, k1) {
  cs <- des_cols(des)
  m <- length(des$hyps)
  kmax <- max(cs$analysis)
  n <- nrow(z)
  types <- unname(lr_type[vapply(des$hyps, function(h) h$sf, character(1))])
  pars <- vapply(des$hyps, function(h) if (is.null(h$param)) NA_real_ else h$param,
                 numeric(1))
  incid <- matrix(FALSE, kmax, m)
  info_a <- matrix(NA_real_, kmax, m)
  for (i in seq_len(m)) {
    an <- des$hyps[[i]]$analyses
    incid[an, i] <- TRUE
    for (a in seq_len(kmax)) {
      k <- max(c(0L, which(an <= a)))
      if (k == 0L) {
        k <- 1L
      }
      info_a[a, i] <- des$hyps[[i]]$info[k]
    }
  }
  pm <- matrix(1, n * k1, m)
  for (cc in which(cs$analysis <= k1)) {
    pm[(seq_len(n) - 1L) * k1 + cs$analysis[cc], cs$hyp[cc]] <-
      stats::pnorm(z[, cc], lower.tail = FALSE)
  }
  fs <- function(pp) {
    nb <- nrow(pp) / k1
    lrstat::fseqbon(w = des$w, G = des$G, alpha = des$alpha, kMax = kmax,
                    typeAlphaSpending = types, parameterAlphaSpending = pars,
                    maxInformation = rep(1, m), incidenceMatrix = incid, k1 = k1,
                    p = pp, information = info_a[rep(seq_len(k1), nb), , drop = FALSE],
                    spendingTime = info_a[rep(seq_len(k1), nb), , drop = FALSE],
                    lookback = lookback)
  }
  res <- fs(pm)
  # shape of the result: checked against single-trial calls
  nchk <- min(20L, n)
  chk <- t(vapply(seq_len(nchk), function(s) {
    as.numeric(fs(pm[(s - 1L) * k1 + seq_len(k1), , drop = FALSE]))
  }, numeric(m)))
  cand <- list(if (is.matrix(res) && nrow(res) == n && ncol(res) == m) res,
               if (length(res) == m * n) matrix(res, ncol = m, byrow = TRUE),
               if (length(res) == m * n) matrix(res, ncol = m))
  ok <- vapply(cand, function(x) {
    !is.null(x) && all(x[seq_len(nchk), , drop = FALSE] == chk)
  }, logical(1))
  if (!any(ok)) {
    stop("Cannot match the result of lrstat::fseqbon() for ", n,
         " trials with single-trial calls (design ", des$name, ").", call. = FALSE)
  }
  matrix(as.integer(cand[[which(ok)[1L]]]), n, m)
}
# Last analysis up to which every hypothesis has a look at every analysis
# (see 1c of the header)
lr_k1 <- function(des) {
  kmax <- max(des_cols(des)$analysis)
  full <- vapply(seq_len(kmax), function(a) {
    all(vapply(des$hyps, function(h) a %in% h$analyses, logical(1)))
  }, logical(1))
  as.integer(sum(cumprod(full)))
}
# Decisions of graphtest_fast() up to analysis k1
truncate_dec <- function(fsr, k1) {
  fsr$a[fsr$a > k1] <- 0L
  fsr$fut[fsr$fut > k1] <- 0L
  fsr
}
if (has("lrstat") && all(c("k1", "lookback") %in% names(formals(lrstat::fseqbon)))) {
  message("1c. Decisions against lrstat ...")
  for (dn in c("D1", "D2", "D4")) {
    des <- designs[[dn]]
    has_fut <- !is.null(fs_futility(des))
    k1 <- lr_k1(des)
    qa <- if (k1 < max(des_cols(des)$analysis)) sprintf(" (analyses 1 to %d)", k1) else ""
    for (set in c("shared", "generated")) {
      if (set == "shared") {
        z <- shared_z(des)
      } else {
        set.seed(des$seed + 1000L)
        z <- draw_z(des, n_lrstat)
      }
      near_lr <- near_trials(des, z, tol_near[["lrstat"]])
      for (lb in c(FALSE, TRUE)) {
        t_lr <- elapsed()
        lr <- tryCatch(lr_run(des, z, lb, k1), error = function(e) e)
        if (inherits(lr, "error")) {
          add_row("lrstat", dn, lb, set, "decisions", verdict = "INFO",
                  note = paste("lrstat::fseqbon() failed:", conditionMessage(lr)))
          message("   ", dn, ": lrstat::fseqbon() failed: ", conditionMessage(lr))
          next
        }
        if (!lb) {
          fsr <- if (set == "shared") fs_shared[[paste(dn, lb)]] else fs_run(des, z, lb)
          agree <- if (set == "shared") py_agree(des, lb, fsr)
          ft <- truncate_dec(fsr, k1)
          ph <- post_futility(des, lr, z)
          add_dec("lrstat", des, lb, set, paste0("analysis and futility stop", qa),
                  cbind(ft$a, ft$fut), cbind(ph$a, ph$fut), z, near_lr, agree)
        } else {
          same <- set == "shared" && !has_fut
          fsr <- if (same) fs_shared[[paste(dn, lb)]] else fs_run(des, z, lb, futility = FALSE)
          agree <- if (same) py_agree(des, lb, fsr)
          ft <- truncate_dec(fsr, k1)
          add_dec("lrstat", des, lb, set,
                  paste0(if (has_fut) "rejected (without the futility rule)" else "rejected",
                         qa),
                  (ft$a > 0L) * 1L, (lr > 0L) * 1L, z, near_lr, agree)
        }
        message(sprintf("   %s, %s set, lookback = %s: %d trials in %.0f seconds", dn, set,
                        lb, nrow(z), elapsed() - t_lr))
      }
    }
  }
  add_row("lrstat", "D3", quantity = "decisions", verdict = "INFO",
          note = "not compared: lrstat::fseqbon() needs weights that add up to 1 (0.9 in D3)")
  add_row("lrstat", "D5", quantity = "decisions", verdict = "INFO",
          note = "not compared: lrstat has no Haybittle-Peto type spending")
} else {
  add_row("lrstat", "all", quantity = "decisions", verdict = "INFO",
          note = "lrstat (0.3.4 or later, fseqbon() with k1 and lookback) is not installed")
}

# 1d. gMCPLite ---------------------------------------------------------------------
if (has("gMCPLite")) {
  message("1d. Decisions against gMCPLite ...")
  for (dn in c("F1", "F2")) {
    des <- designs[[dn]]
    m <- length(des$hyps)
    z <- shared_z(des)
    P <- stats::pnorm(z, lower.tail = FALSE)
    out <- gMCPLite::graphTest(P, weights = des$w, alpha = des$alpha, G = des$G)
    nchk <- min(20L, nrow(P))
    chk <- t(vapply(seq_len(nchk), function(s) {
      as.numeric(gMCPLite::graphTest(P[s, ], weights = des$w, alpha = des$alpha, G = des$G))
    }, numeric(m)))
    cand <- list(if (is.matrix(out) && nrow(out) == nrow(P) && ncol(out) == m) out,
                 if (is.matrix(out) && ncol(out) == nrow(P) && nrow(out) == m) t(out))
    ok <- vapply(cand, function(x) {
      !is.null(x) && all(x[seq_len(nchk), , drop = FALSE] == chk)
    }, logical(1))
    if (!any(ok)) {
      stop("Cannot match the result of gMCPLite::graphTest() with single-trial calls ",
           "(design ", dn, ").", call. = FALSE)
    }
    rj <- matrix(as.integer(cand[[which(ok)[1L]]]), nrow(P), m)
    fsr <- fs_shared[[paste(dn, FALSE)]]
    add_dec("gMCPLite", des, FALSE, "shared", "rejected", (fsr$a > 0L) * 1L, rj, z,
            near_trials(des, z, tol_near[["gMCPLite"]]), py_agree(des, FALSE, fsr))
  }
} else {
  add_row("gMCPLite", "all", quantity = "decisions", verdict = "INFO",
          note = "gMCPLite is not installed")
}

# 3. DesignComplexSurvival::gs_prob_mtp() --------------------------------------------
dcs_designs <- list(
  M1 = designs$D1,
  M2 = list(name = "M2", alpha = 0.025, seed = 20261229L, names = c("H1", "H2"),
            w = c(0.6, 0.4), G = rbind(c(0, 0.5), c(1, 0)),
            hyps = list(list(name = "H1", w = 0.6, sf = "HSD", param = -4,
                             analyses = 1:3, info = c(1 / 3, 2 / 3, 1), theta = 2.5,
                             load = 0.6, futility = NULL),
                        list(name = "H2", w = 0.4, sf = "OF", param = NULL,
                             analyses = 1:3, info = c(1 / 3, 2 / 3, 1), theta = 2.2,
                             load = 0.6, futility = NULL))),
  M3 = list(name = "M3", alpha = 0.025, seed = 20261230L, names = c("H1", "H2"),
            w = c(0.5, 0.5), G = rbind(c(0, 1), c(1, 0)),
            hyps = list(list(name = "H1", w = 0.5, sf = "power", param = 2,
                             analyses = c(1L, 3L), info = c(0.5, 1), theta = 2.4,
                             load = 0.5, futility = -0.2),
                        list(name = "H2", w = 0.5, sf = "Pocock", param = NULL,
                             analyses = c(2L, 3L), info = c(0.6, 1), theta = 2.6,
                             load = 0.5, futility = NULL))))
dcs_designs$M1$name <- "M1"
add_prob <- function(des, cfg, quantity, fs_value, ref_value) {
  se <- sqrt(max(ref_value * (1 - ref_value), 1 / n_dcs) / n_dcs)
  add_row("DesignComplexSurvival", des$name, FALSE, cfg, quantity, n = n_dcs,
          value = fs_value, reference_value = ref_value, se = se, criterion = "4se",
          verdict = if (abs(fs_value - ref_value) <= 4 * se) "PASS" else "FAIL")
}
if (has("DesignComplexSurvival")) {
  message("3. Probabilities against DesignComplexSurvival::gs_prob_mtp() ...")
  for (des in dcs_designs) {
    t_d <- elapsed()
    h1 <- des$hyps[[1L]]
    h2 <- des$hyps[[2L]]
    bnd <- function(h, level) {
      DesignComplexSurvival::gs_bounds(h$info, alpha = level, sf_eff = h$sf,
                                       param_eff = h$param)$upper
    }
    a0 <- des$alpha
    up <- list(bnd(h1, a0 * des$w[1L]), bnd(h2, a0 * des$w[2L]))
    upr <- list(bnd(h1, a0 * (des$w[1L] + des$w[2L] * des$G[2L, 1L])),
                bnd(h2, a0 * (des$w[2L] + des$w[1L] * des$G[1L, 2L])))
    lower <- if (is.null(h1$futility)) NULL else c(h1$futility, -Inf)
    mo <- z_moments(des)
    cs <- des_cols(des)
    cfgs <- list(alternative = mo$mean, null = 0 * mo$mean,
                 null_first = replace(mo$mean, cs$hyp == 1L, 0),
                 null_second = replace(mo$mean, cs$hyp == 2L, 0))
    ch <- chol(mo$sigma)
    for (ic in seq_along(cfgs)) {
      cfg <- names(cfgs)[ic]
      gp <- DesignComplexSurvival::gs_prob_mtp(up, lower = lower, mean = cfgs[[ic]],
                                               sigma = mo$sigma,
                                               analysis = list(h1$analyses, h2$analyses),
                                               mtp = "bonferroni", upper_recycled = upr)
      set.seed(des$seed + 10L * ic)
      z <- matrix(stats::rnorm(n_dcs * length(mo$mean)), n_dcs) %*% ch
      z <- sweep(z, 2L, cfgs[[ic]], "+")
      fsr <- fs_run(des, z, FALSE)
      lk <- gp$looks
      for (q in seq_len(nrow(lk))) {
        j <- lk$endpoint[q]
        an <- lk$analysis[q]
        add_prob(des, cfg, sprintf("reject %s at analysis %d", des$names[j], an),
                 mean(fsr$a[, j] == an), lk$prob_upper[q])
        if (j == 1L && !is.null(lower) && lk$look[q] < length(h1$analyses)) {
          add_prob(des, cfg, sprintf("futility stop at analysis %d", an),
                   mean(fsr$fut == an), lk$prob_lower[q])
        }
      }
      sim <- c(first = mean(fsr$a[, 1L] > 0L), second = mean(fsr$a[, 2L] > 0L),
               both = mean(fsr$a[, 1L] > 0L & fsr$a[, 2L] > 0L),
               any = mean(fsr$a[, 1L] > 0L | fsr$a[, 2L] > 0L))
      for (q in names(sim)) {
        add_prob(des, cfg, paste("reject", q), sim[[q]], gp$reject[[q]])
      }
    }
    message(sprintf("   %s: %.0f seconds", des$name, elapsed() - t_d))
  }
} else {
  add_row("DesignComplexSurvival", "all", quantity = "probabilities", verdict = "INFO",
          note = "DesignComplexSurvival is not installed")
}

# 4. Familywise error rate -----------------------------------------------------------
message("4. Familywise error rate ...")
fwer_check <- list()
for (dn in c("D1", "D2", "D3")) {
  t_d <- elapsed()
  des <- designs[[dn]]
  m <- length(des$hyps)
  first_t <- vapply(des$hyps, function(h) h$info[1L], numeric(1))
  se0 <- sqrt(des$alpha * (1 - des$alpha) / n_fwer)
  limit <- des$alpha + 4 * se0
  worst <- NULL
  for (key in seq_len(2L^m - 1L)) {
    null <- bitwAnd(as.integer(key), as.integer(2^(seq_len(m) - 1L))) > 0L
    theta <- ifelse(null, 0, 8 / sqrt(first_t))
    set.seed(des$seed + 2000L + key)
    z <- draw_z(des, n_fwer, theta, rep(0, m))
    for (lb in c(FALSE, TRUE)) {
      fsr <- fs_run(des, z, lb)
      v <- mean(rowSums(fsr$a[, null, drop = FALSE] > 0L) > 0L)
      add_row("FWER", dn, lb, paste(des$names[null], collapse = "+"),
              "familywise error rate", n = n_fwer, value = v,
              reference_value = des$alpha, se = se0,
              criterion = "<= alpha + 4se", verdict = if (v <= limit) "PASS" else "FAIL")
      if (!lb && (is.null(worst) || v > worst$v)) {
        worst <- list(v = v, z = z, null = null)
      }
    }
  }
  fs2 <- fs_run(des, worst$z, FALSE, alpha = 2 * des$alpha)
  fwer_check[[dn]] <- mean(rowSums(fs2$a[, worst$null, drop = FALSE] > 0L) > 0L) > limit
  message(sprintf("   %s: %d sets of true null hypotheses in %.0f seconds", dn,
                  2L^m - 1L, elapsed() - t_d))
}

# 5. Speed -----------------------------------------------------------------------------
message("5. Speed ...")
speed <- local({
  des <- designs$D4
  for (i in seq_along(des$hyps)) {
    des$hyps[[i]]$analyses <- 1:3
    des$hyps[[i]]$info <- c(1 / 3, 2 / 3, 1)
  }
  set.seed(20261129L)
  dat <- fs_data(des, draw_z(des, 10000L))
  invisible(fs_call(des, dat, FALSE))
  stats::median(vapply(1:5, function(i) {
    system.time(fs_call(des, dat, FALSE))[["elapsed"]]
  }, numeric(1)))
})
add_row("speed", "D4 with three looks", FALSE, "", "seconds for 10000 trials",
        n = 10000L, value = speed, reference_value = 1, criterion = "target 1 second",
        verdict = "INFO")

# Verdicts and self-check --------------------------------------------------------------
res <- do.call(rbind, rows)
res$explained_id <- ifelse(res$verdict == "EXPLAINED", "E6", "")
negated_fail <- vapply(dec_store, function(s) {
  if (!(res$verdict[s$row] %in% c("PASS", "EXPLAINED"))) {
    return(TRUE)
  }
  judge_dec((s$fs == 0L) * 1L, s$ref, s$near, s$agree)$verdict == "FAIL"
}, logical(1))
nonear_fail <- vapply(dec_store, function(s) {
  if (res$verdict[s$row] != "EXPLAINED") {
    return(TRUE)
  }
  judge_dec(s$fs, s$ref, rep(FALSE, length(s$near)), s$agree)$verdict == "FAIL"
}, logical(1))
shift_bound_fail <- vapply(bound_store, function(s) {
  if (res$verdict[s$row] != "PASS") {
    return(TRUE)
  }
  any(abs(s$diffs + 1e-5) > tol_bound)
}, logical(1))
pb <- which(res$source == "DesignComplexSurvival" & res$verdict == "PASS")
shift_prob_fail <- abs(res$value[pb] + 0.02 - res$reference_value[pb]) > 4 * res$se[pb]
self_check <- c(some_pass = any(res$verdict == "PASS"),
                negated_fail = all(negated_fail),
                explained_needs_tolerance = all(nonear_fail),
                shifted_fail = all(shift_bound_fail) && all(shift_prob_fail),
                double_level_fail = all(unlist(fwer_check)))
self_check_ok <- all(self_check)

utils::write.csv(res, file.path(res_dir, "validate_graph_results.csv"), row.names = FALSE)
mm <- if (length(mism)) do.call(rbind, mism) else
  data.frame(source = character(0), design = character(0), look_back = character(0),
             set = character(0), quantity = character(0), sim = integer(0),
             near = logical(0), python_agrees = logical(0),
             graphtest_fast = character(0), reference = character(0), z = character(0))
utils::write.csv(mm, file.path(res_dir, "validate_graph_mismatches.csv"), row.names = FALSE)

# Summary ------------------------------------------------------------------------------
tab <- table(res$source, factor(res$verdict, levels = c("PASS", "EXPLAINED", "FAIL", "INFO")))
dec_rows <- vapply(dec_store, function(s) s$row, integer(1))
dec_lines <- vapply(sort(unique(res$source[dec_rows])), function(s) {
  r <- res[dec_rows[res$source[dec_rows] == s], ]
  sprintf(paste("Decisions, %s: %d comparisons, %d trial decisions; %d trials differ",
                "(%d of them with a statistic at a bound within the tolerance of E6)."),
          s, nrow(r), sum(r$n), sum(r$mismatches), sum(r$near))
}, character(1))
rb <- res[res$source == "Python" & res$quantity == "bounds", ]
rp <- res[res$source == "DesignComplexSurvival" & !is.na(res$se), ]
rf <- res[res$source == "FWER", ]
info_rows <- res[res$verdict == "INFO" & nzchar(res$note), ]
md <- c(
  "# Validation of graphtest_fast()",
  "",
  sprintf("Generated by inst/validation/validate_graph.R on %s with %s (%.1f minutes).",
          format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string, elapsed() / 60),
  "",
  sprintf(paste("Versions: FastSurvival %s, graphicalMCP %s, lrstat %s, gMCPLite %s,",
                "DesignComplexSurvival %s, mvtnorm %s."),
          ver("FastSurvival"), ver("graphicalMCP"), ver("lrstat"), ver("gMCPLite"),
          ver("DesignComplexSurvival"), ver("mvtnorm")),
  "",
  sprintf("Python reference: %s", paste(info_lines[2:4], collapse = "; ")),
  "",
  "| Reference | PASS | EXPLAINED | FAIL | INFO |",
  "|---|---|---|---|---|",
  vapply(rownames(tab), function(r) {
    sprintf("| %s | %d | %d | %d | %d |", r, tab[r, "PASS"], tab[r, "EXPLAINED"],
            tab[r, "FAIL"], tab[r, "INFO"])
  }, character(1)),
  "",
  unname(dec_lines),
  if (nrow(rb)) {
    sprintf("Bounds against the Python reference: %d values, largest absolute difference %.2e.",
            sum(rb$n), suppressWarnings(max(rb$value, na.rm = TRUE)))
  },
  if (nrow(rp)) {
    sprintf(paste("DesignComplexSurvival::gs_prob_mtp(): %d probabilities, largest absolute",
                  "difference %.4f, largest difference divided by its standard error %.2f."),
            nrow(rp), max(abs(rp$value - rp$reference_value)),
            max(abs(rp$value - rp$reference_value) / rp$se))
  },
  if (nrow(rf)) {
    sprintf(paste("Familywise error rate: largest %.4f (alpha %.3f, limit %.4f) over %d sets",
                  "of true null hypotheses and both settings of look_back."),
            max(rf$value), rf$reference_value[1L], rf$reference_value[1L] + 4 * rf$se[1L],
            nrow(rf) / 2L)
  },
  sprintf(paste("Speed: %.3f seconds for six hypotheses, three looks and 10000 trials",
                "(median of five calls; target 1 second)."), speed),
  if (!is.na(gm_time)) {
    sprintf("Time of the comparison with graphicalMCP: %.1f minutes.", gm_time / 60)
  },
  if (any(res$verdict == "EXPLAINED")) {
    c("", sprintf("Comparisons EXPLAINED (%s of inst/validation/explained.csv): %s",
                  explained$id, explained$reason))
  },
  if (nrow(info_rows)) {
    c("", sprintf("INFO: %s %s: %s", info_rows$source, info_rows$design, info_rows$note))
  },
  "",
  sprintf(paste("Self-check: at least one comparison PASS: %s; with the rejections of",
                "graphtest_fast() negated, every comparison of decisions PASS or EXPLAINED",
                "is FAIL: %s; without the tolerance of E6, every comparison EXPLAINED is",
                "FAIL: %s; with the bounds increased by 1e-5 and the probabilities by 0.02,",
                "every comparison PASS is FAIL: %s; at the level 2 alpha, the familywise",
                "error rate is above the limit: %s. Overall: %s."),
          self_check[["some_pass"]], self_check[["negated_fail"]],
          self_check[["explained_needs_tolerance"]], self_check[["shifted_fail"]],
          self_check[["double_level_fail"]], if (self_check_ok) "OK" else "FAILED")
)
writeLines(md, file.path(res_dir, "validate_graph_summary.md"))
message(paste(md, collapse = "\n"))
if (!self_check_ok) stop("The self-check of validate_graph.R failed.", call. = FALSE)
if (any(res$verdict == "FAIL")) {
  stop(sum(res$verdict == "FAIL"), " comparisons failed; see ",
       file.path(res_dir, "validate_graph_results.csv"), " and ",
       file.path(res_dir, "validate_graph_mismatches.csv"), call. = FALSE)
}
