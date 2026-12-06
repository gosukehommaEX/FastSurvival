# Expected decisions: tools/graphtest/test_expected.py, which applies the
# independent implementation of tools/graphtest/graph_reference.py (the
# graph is updated along the path of the rejections) with bounds from the
# recursion of tools/dcs_port/py/gsref.py. The statistics are at least 0.01
# away from the bounds, so that the decisions do not depend on the last
# digits of the bounds.

# Analysis output of one hypothesis from statistics on the benefit-positive
# scale (one row per trial, one column per look)
gt_data <- function(z, times = seq_len(ncol(z)), look_value = NULL) {
  nsim <- nrow(z)
  k <- ncol(z)
  d <- data.frame(sim = rep(seq_len(nsim), each = k), look = rep(seq_len(k), nsim),
                  cutoff = rep(times, nsim), logrank.z = -as.vector(t(z)))
  if (!is.null(look_value)) {
    d$look.value <- rep(look_value, nsim)
  }
  d
}

test_that("graphtest_fast gives the decisions of the reference in a fixed design", {
  z <- rbind(c(2.5, 1.0, 3.0), c(2.3, 2.1, 1.9), c(2.3, 2.1, 2.2),
             c(1.0, 1.0, 3.5), c(2.1, 2.05, 2.5), c(2.0, 1.95, 1.0))
  g <- graph_fast(c(0.5, 0.5, 0), rbind(c(0, 0.5, 0.5), c(0.5, 0, 0.5), c(0, 1, 0)))
  dat <- list(H1 = gt_data(z[, 1, drop = FALSE]), H2 = gt_data(z[, 2, drop = FALSE]),
              H3 = gt_data(z[, 3, drop = FALSE]))
  r <- graphtest_fast(dat, g, info.frac = 1)
  expect_s3_class(r, "graphtest_fast")
  rej <- matrix(r$decisions$rejected, 6, 3, byrow = TRUE)
  expect_identical(rej, rbind(c(TRUE, FALSE, TRUE), c(TRUE, TRUE, FALSE),
                              c(TRUE, TRUE, TRUE), c(FALSE, FALSE, FALSE),
                              c(FALSE, FALSE, FALSE), c(FALSE, FALSE, FALSE)))
  lev <- matrix(r$decisions$level, 6, 3, byrow = TRUE)
  expect_equal(lev[1, ], c(0.0125, NA, 0.00625))
  expect_equal(lev[2, ], c(0.0125, 0.01875, NA))
  expect_equal(lev[3, ], c(0.0125, 0.01875, 0.025))
  expect_equal(r$decisions$bound[r$decisions$rejected],
               stats::qnorm(r$decisions$level[r$decisions$rejected], lower.tail = FALSE))
  expect_equal(r$summary$probability, c(3, 2, 2, 3, 1, 0) / 6)
  expect_identical(r$summary$quantity, c("H1", "H2", "H3", "any", "all", "futility"))
  expect_identical(r$trials$n.rejected, c(2, 2, 3, 0, 0, 0))
})

test_that("graphtest_fast tests again after recycling and looks back on request", {
  # Two hypotheses with two looks at the same analyses, Pocock type spending,
  # weights 0.5 and full recycling. Columns: H1 look 1, H1 look 2, H2 look 1,
  # H2 look 2.
  z <- rbind(c(2.8, 0.0, 2.3, 0.0), c(1.0, 2.6, 2.3, 1.0), c(2.0, 2.0, 2.0, 2.0),
             c(2.8, 0.0, 2.0, 2.3), c(1.0, 3.0, 1.0, 3.0))
  dat <- list(H1 = gt_data(z[, 1:2], look_value = c(50, 100)),
              H2 = gt_data(z[, 3:4], look_value = c(50, 100)))
  g <- graph_fast(c(0.5, 0.5), matrix(c(0, 1, 1, 0), 2))
  r <- graphtest_fast(dat, g, sf.eff = "Pocock")
  d <- r$decisions
  look <- matrix(d$look, 5, 2, byrow = TRUE)
  cut <- matrix(d$cutoff, 5, 2, byrow = TRUE)
  expect_identical(look, rbind(c(1L, 1L), c(2L, NA), c(NA, NA), c(1L, 2L), c(2L, 2L)))
  expect_equal(cut, rbind(c(1, 1), c(2, NA), c(NA, NA), c(1, 2), c(2, 2)))
  expect_equal(d$level[d$hypothesis == "H1" & d$rejected], rep(0.0125, 4))
  expect_equal(d$level[d$hypothesis == "H2" & d$rejected], rep(0.025, 3))
  # The bounds used are those of gsbound_fast() at the levels
  b1 <- gsbound_fast(c(0.5, 1), alpha = 0.0125, sf.eff = "Pocock")$upper
  b2 <- gsbound_fast(c(0.5, 1), alpha = 0.025, sf.eff = "Pocock")$upper
  expect_equal(d$bound[d$rejected], c(b1[1], b2[1], b1[2], b1[1], b2[2], b1[2], b2[2]))
  # Reference bounds (tools/graphtest/test_expected.py)
  expect_lt(max(abs(b1 - c(2.4204136051575347, 2.480918688516894))), 1e-5)
  expect_lt(max(abs(b2 - c(2.1569992183446822, 2.2009769671580295))), 1e-5)
  # With look back, H2 is rejected in trial 2 at analysis 2 with its
  # statistic of look 1
  rb <- graphtest_fast(dat, g, sf.eff = "Pocock", look.back = TRUE)
  db <- rb$decisions
  expect_identical(matrix(db$look, 5, 2, byrow = TRUE),
                   rbind(c(1L, 1L), c(2L, 1L), c(NA, NA), c(1L, 2L), c(2L, 2L)))
  expect_equal(db$cutoff[db$sim == 2], c(2, 2))
})

test_that("graphtest_fast stops for futility", {
  z <- rbind(c(1.0, 3.0, 1.0, 3.0), c(2.0, 2.0, 2.0, 2.0))
  dat <- list(H1 = gt_data(z[, 1:2], look_value = c(50, 100)),
              H2 = gt_data(z[, 3:4], look_value = c(50, 100)))
  g <- graph_fast(c(0.5, 0.5), matrix(c(0, 1, 1, 0), 2))
  r <- graphtest_fast(dat, g, sf.eff = "Pocock",
                      futility = list(hypothesis = "H1", bound = 1.5))
  expect_identical(r$trials$stop.futility, c(TRUE, FALSE))
  expect_equal(r$trials$stop.cutoff, c(1, NA))
  expect_identical(r$trials$n.rejected, c(0, 0))
  expect_equal(r$summary$probability[r$summary$quantity == "futility"], 0.5)
  r0 <- graphtest_fast(dat, g, sf.eff = "Pocock")
  expect_identical(r0$trials$n.rejected, c(2, 0))
  expect_error(graphtest_fast(dat, g, futility = list(hypothesis = "H3", bound = 1)),
               "a hypothesis of 'graph'")
  expect_error(graphtest_fast(dat, g, futility = list(hypothesis = "H1", bound = c(1, 2))),
               "one value per interim look")
})

test_that("graphtest_fast orders the analyses by calendar time in each trial", {
  # H2 is analysed before H1 in trial 1 and after it in trial 2. H2 has
  # weight 1; when it is rejected, H1 receives the level.
  z1 <- matrix(c(2.0, 2.0), 2, 1)
  z2 <- matrix(c(2.0, 2.0), 2, 1)
  d1 <- gt_data(z1, times = 1)
  d1$cutoff <- c(5, 1)
  d2 <- gt_data(z2, times = 1)
  d2$cutoff <- c(1, 5)
  g <- graph_fast(c(H1 = 0, H2 = 1), matrix(c(0, 1, 0, 0), 2))
  r <- graphtest_fast(list(H1 = d1, H2 = d2), g, info.frac = 1)
  d <- r$decisions
  # Trial 1: H2 at time 1, then H1 at time 5 with the level 0.025; trial 2:
  # H1 at time 1 with level 0 (not tested), then H2 at time 5
  expect_identical(d$rejected, c(TRUE, TRUE, FALSE, TRUE))
  expect_equal(d$cutoff, c(5, 1, NA, 5))
})

test_that("graphtest_fast agrees with gs_prob_mtp() of DesignComplexSurvival", {
  skip_if_not_installed("DesignComplexSurvival", "0.4.0")
  # The example of ?gs_prob_mtp: two endpoints with looks at information
  # fractions 0.5 and 1, correlation 0.5 between the endpoints, weights 0.5
  # and full recycling
  tt <- c(0.5, 1)
  rr <- sqrt(outer(tt, tt, pmin) / outer(tt, tt, pmax))
  sigma <- rbind(cbind(rr, 0.5 * rr), cbind(0.5 * rr, rr))
  h1 <- DesignComplexSurvival::gs_bounds(tt, alpha = 0.0125, sf_eff = "OF")$upper
  h2 <- DesignComplexSurvival::gs_bounds(tt, alpha = 0.0125, sf_eff = "Pocock")$upper
  b1 <- DesignComplexSurvival::gs_bounds(tt, alpha = 0.025, sf_eff = "OF")$upper
  b2 <- DesignComplexSurvival::gs_bounds(tt, alpha = 0.025, sf_eff = "Pocock")$upper
  g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
  nsim <- 40000L
  for (mu in list(c(2, 2.9, 1.5, 2.1), c(0, 0, 0, 0), c(2, 2.9, 0, 0))) {
    ref <- DesignComplexSurvival::gs_prob_mtp(list(h1, h2), mean = mu, sigma = sigma,
                                              mtp = "bonferroni",
                                              upper_recycled = list(b1, b2))$reject
    set.seed(31)
    z <- mvtnorm::rmvnorm(nsim, mean = mu, sigma = sigma)
    dat <- list(H1 = gt_data(z[, 1:2]), H2 = gt_data(z[, 3:4]))
    r <- graphtest_fast(dat, g, sf.eff = c("OF", "Pocock"), info.frac = tt)
    rej <- matrix(r$decisions$rejected, nsim, 2, byrow = TRUE)
    est <- c(first = mean(rej[, 1]), second = mean(rej[, 2]),
             both = mean(rej[, 1] & rej[, 2]), any = mean(rej[, 1] | rej[, 2]))
    se <- sqrt(ref * (1 - ref) / nsim)
    expect_true(all(abs(est - ref[names(est)]) <= 4 * se + 1e-12))
  }
})

test_that("graphtest_fast accepts one-sided p-values", {
  z <- rbind(c(2.5, 1.0), c(1.0, 2.5))
  dz <- list(H1 = gt_data(z[, 1, drop = FALSE]), H2 = gt_data(z[, 2, drop = FALSE]))
  dp <- lapply(dz, function(d) {
    d$logrank.p <- stats::pnorm(d$logrank.z)
    d
  })
  g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
  rz <- graphtest_fast(dz, g, info.frac = 1)
  rp <- graphtest_fast(dp, g, col = "logrank.p", scale = "p", info.frac = 1)
  expect_identical(rz$decisions$rejected, rp$decisions$rejected)
})

test_that("graphtest_fast checks its input", {
  z <- matrix(c(2, 1), 2, 1)
  d <- gt_data(z)
  g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
  expect_error(graphtest_fast(list(H1 = d, H2 = d), list()), "graph_fast")
  expect_error(graphtest_fast(list(H1 = d), g), "one element per hypothesis")
  expect_error(graphtest_fast(list(H1 = d, H3 = d), g), "one element per hypothesis")
  expect_error(graphtest_fast(list(H1 = d, H2 = d), g), "'info.frac' must be given")
  expect_error(graphtest_fast(list(H1 = d, H2 = d[1, ]), g, info.frac = 1),
               "same simulated trials")
  expect_error(graphtest_fast(list(H1 = d, H2 = d), g, info.frac = c(0.5, 1)),
               "one value per look")
  expect_error(graphtest_fast(list(H1 = d, H2 = d), g, scale = "x", info.frac = 1),
               "'scale'")
  expect_error(graphtest_fast(list(H1 = d, H2 = d), g, col = "cox.z", info.frac = 1),
               "columns 'sim', 'look' and 'cox.z'")
  expect_error(graphtest_fast(list(H1 = rbind(d, d), H2 = d), g, info.frac = 1),
               "at most one row")
  expect_error(graphtest_fast(list(H1 = d, H2 = d), graph_fast(c(H1 = 0, H2 = 1),
                                                               matrix(0, 2, 2)),
                              sf.eff = "HP", param.eff = 0.001, info.frac = 1),
               "positive initial weight")
})

test_that("graphtest_fast takes the outputs of pairwise_fast() and combtest_fast()", {
  d <- simdata_fast(nsim = 20, n = c(60, 60, 60), a.time = c(0, 8), a.rate = 22.5,
                    e.median = list(8, 11, 13), seed = 71)
  r <- pairwise_fast(d, control = 1, cutoff.looks = cutoff_fast(d, event.looks = c(50, 100)))
  by_arm <- list("2" = r[r$arm == 2, ], "3" = r[r$arm == 3, ])
  g <- graph_fast(c("2" = 0.5, "3" = 0.5), matrix(c(0, 1, 1, 0), 2))
  expect_identical(r |> graphtest_fast(g), graphtest_fast(by_arm, g))
  # A named list: one hypothesis per element and arm; an element with one arm
  # keeps its name
  g4 <- graph_fast(c(A.2 = 0.25, A.3 = 0.25, B.2 = 0.25, B.3 = 0.25),
                   rbind(c(0, 0.5, 0.5, 0), c(0.5, 0, 0, 0.5),
                         c(0.5, 0, 0, 0.5), c(0, 0.5, 0.5, 0)))
  ref4 <- graphtest_fast(list(A.2 = by_arm[["2"]], A.3 = by_arm[["3"]],
                              B.2 = by_arm[["2"]], B.3 = by_arm[["3"]]), g4)
  expect_identical(list(A = r, B = r) |> graphtest_fast(g4), ref4)
  expect_identical(list(A = r, B.2 = by_arm[["2"]], B.3 = by_arm[["3"]]) |>
                     graphtest_fast(g4), ref4)
  # The combined statistics of combtest_fast() without bounds; with weights
  # 1 and 3 the information fractions are 0.1 and 1, not those of the events
  cs <- combtest_fast(by_arm, weights = c(1, 3))
  ref_c <- graphtest_fast(cs, g, col = "comb.z", direction = "upper",
                          info.frac = attr(cs, "info.frac"))
  expect_identical(cs |> graphtest_fast(g), ref_c)
  expect_identical(r |> combtest_fast(weights = c(1, 3)) |> graphtest_fast(g), ref_c)
  expect_equal(sort(unique(ref_c$bounds$info.frac)), c(0.1, 1))
  expect_false(identical(ref_c$bounds, graphtest_fast(by_arm, g)$bounds))
  # Values given are used
  expect_identical(graphtest_fast(cs, g, col = "logrank.z", direction = "lower",
                                  info.frac = c(0.5, 1)),
                   graphtest_fast(by_arm, g, info.frac = c(0.5, 1)))
})

test_that("graphtest_fast keeps the proportions of the initial level with sf.eff = 'HP'", {
  # Expected bounds: tools/graphtest/test_expected_hp.py (bivariate normal
  # probabilities in Python). The initial level is 0.0125 and the interim
  # nominal p-value 0.001, so that 0.08 of each level is spent at look 1.
  hp1 <- c(3.090232306167813, 2.254993250672145)
  hp2 <- c(2.878161739095483, 1.9723648290380649)
  # Columns: H1 look 1, H1 look 2, H2 look 1, H2 look 2 (benefit-positive),
  # at least 0.02 away from the bounds
  z <- rbind(c(3.2, 0.0, 2.95, 0.0), c(2.95, 2.3, 2.0, 2.1),
             c(2.95, 2.2, 3.0, 2.0), c(1.0, 2.0, 1.0, 2.3))
  dat <- list(H1 = gt_data(z[, 1:2], look_value = c(50, 100)),
              H2 = gt_data(z[, 3:4], look_value = c(50, 100)))
  g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
  r <- graphtest_fast(dat, g, sf.eff = "HP", param.eff = 0.001)
  d <- r$decisions
  expect_identical(matrix(d$rejected, 4, 2, byrow = TRUE),
                   rbind(c(TRUE, TRUE), c(TRUE, TRUE), c(FALSE, FALSE), c(TRUE, TRUE)))
  expect_identical(matrix(d$look, 4, 2, byrow = TRUE),
                   rbind(c(1L, 1L), c(2L, 2L), c(NA, NA), c(2L, 2L)))
  expect_equal(matrix(d$level, 4, 2, byrow = TRUE),
               rbind(c(0.0125, 0.025), c(0.0125, 0.025), c(NA, NA), c(0.025, 0.0125)))
  expect_lt(max(abs(d$bound[d$rejected] -
                      c(hp1[1], hp2[1], hp1[2], hp2[2], hp2[2], hp1[2]))), 1e-5)
})

test_that("graphtest_fast asks for info.frac when the looks are at calendar times", {
  d <- simdata_fast(nsim = 100, n = c(60, 60), a.time = c(0, 12), a.rate = 10,
                    e.median = list(12, 12), seed = 3)
  r <- analysis_fast(d, control = 1, time.looks = c(9, 30))
  g1 <- graph_fast(c(H1 = 1))
  expect_error(graphtest_fast(list(H1 = r), g1), "for H1: its looks are at calendar times")
  x <- graphtest_fast(list(H1 = r), g1, info.frac = c(0.3, 1))
  expect_equal(sort(unique(x$bounds$info.frac)), c(0.3, 1))
})

test_that("graphtest_fast converts futility hazard ratios with the events of each trial", {
  # Expected decisions: tools/graphtest/test_expected_hr.py. H1 has 100, 144,
  # 196 and 64 events at look 1 in the four trials and the same statistics;
  # the bound of hazard ratio 0.9 is 0.527, 0.632, 0.738 and 0.421 with
  # allocation 1:1, and 0.497, 0.596, 0.695 and 0.397 with 1:2.
  z <- matrix(c(0.62, 3.0, 1.0, 1.0), 4, 4, byrow = TRUE)
  h1 <- gt_data(z[, 1:2], look_value = c(50, 100))
  h1$n.event <- as.vector(rbind(c(100, 144, 196, 64), 200))
  dat <- list(H1 = h1, H2 = gt_data(z[, 3:4], look_value = c(50, 100)))
  g <- graph_fast(c(0.5, 0.5), matrix(c(0, 1, 1, 0), 2))
  r <- graphtest_fast(dat, g, sf.eff = "Pocock",
                      futility = list(hypothesis = "H1", bound = 0.9, scale = "hr"))
  expect_identical(r$trials$stop.futility, c(FALSE, TRUE, TRUE, FALSE))
  expect_equal(r$trials$stop.cutoff, c(NA, 1, 1, NA))
  expect_identical(r$trials$n.rejected, c(1, 0, 0, 1))
  expect_equal(r$decisions$level[r$decisions$rejected], c(0.0125, 0.0125))
  r12 <- graphtest_fast(dat, g, sf.eff = "Pocock",
                        futility = list(hypothesis = "H1", bound = 0.9, scale = "hr",
                                        alloc = c(1, 2)))
  expect_identical(r12$trials$stop.futility, c(FALSE, FALSE, TRUE, FALSE))
  expect_identical(r12$trials$n.rejected, c(1, 1, 0, 1))
  # With the same number of events in every trial, the rule is that of the
  # converted bound on the Z scale (0.632 for 144 events)
  h1c <- h1
  h1c$n.event <- 144
  dc <- list(H1 = h1c, H2 = dat$H2)
  rc <- graphtest_fast(dc, g, sf.eff = "Pocock",
                       futility = list(hypothesis = "H1", bound = 0.9, scale = "hr"))
  rz <- graphtest_fast(dc, g, sf.eff = "Pocock",
                       futility = list(hypothesis = "H1", bound = 0.6321630939469577))
  expect_identical(rc$trials$stop.futility, rep(TRUE, 4))
  expect_identical(rc[c("decisions", "trials", "summary", "bounds")],
                   rz[c("decisions", "trials", "summary", "bounds")])
  # NA: no futility bound at the look
  rn <- graphtest_fast(dat, g, sf.eff = "Pocock",
                       futility = list(hypothesis = "H1", bound = NA, scale = "hr"))
  expect_false(any(rn$trials$stop.futility))
})

test_that("graphtest_fast checks the futility rule on the hazard ratio scale", {
  z <- matrix(c(0.62, 3.0, 1.0, 1.0), 4, 4, byrow = TRUE)
  h1 <- gt_data(z[, 1:2], look_value = c(50, 100))
  h1$n.event <- as.vector(rbind(c(100, 144, 196, 64), 200))
  dat <- list(H1 = h1, H2 = gt_data(z[, 3:4], look_value = c(50, 100)))
  g <- graph_fast(c(0.5, 0.5), matrix(c(0, 1, 1, 0), 2))
  expect_error(graphtest_fast(dat, g, futility = list(hypothesis = "H1", bound = 0.9,
                                                      scale = "or")),
               "must be \"z\" or \"hr\"")
  expect_error(graphtest_fast(dat, g, futility = list(hypothesis = "H1", bound = 0.9,
                                                      scale = "hr", alloc = 1)),
               "two positive numbers")
  expect_error(graphtest_fast(dat, g, futility = list(hypothesis = "H1", bound = 0,
                                                      scale = "hr")),
               "positive on the hazard ratio scale")
  expect_error(graphtest_fast(dat, g, futility = list(hypothesis = "H1", bound = 0.9,
                                                      sacle = "hr")),
               "Unknown elements of 'futility': sacle")
  dat_ne <- list(H1 = gt_data(z[, 1:2], look_value = c(50, 100)), H2 = dat$H2)
  expect_error(graphtest_fast(dat_ne, g, futility = list(hypothesis = "H1", bound = 0.9,
                                                         scale = "hr")),
               "column 'n.event'")
})

test_that("graphtest_fast with info.type = 'observed' uses the bounds of each trial", {
  # Looks at calendar times: the numbers of events, and so the bounds, differ
  # between the trials. The decisions are those of the graphical procedure
  # with two hypotheses (weights 1/2, full transfer) written out below, one
  # rejection at a time in the order of the hypotheses, with the bounds of
  # gsbound_fast() at the numbers of events of each trial (mvtnorm in R;
  # graphtest_fast() integrates on a grid in C++). PFS passes its maximum
  # information (150 events) at look 2 in most trials, so that its look 3
  # spends nothing (bound Inf).
  d <- simdata_fast(nsim = 30, n = c(100, 100), a.time = c(0, 10), a.rate = 20,
                    h01.median = list(5, 9), h02.median = list(20, 36), seed = 15)
  an <- function(e) {
    analysis_fast(d, control = 1, time.looks = c(12, 24, 36), tte.col = paste0(e, "_tte"),
                  event.col = paste0(e, "_event"))
  }
  dat <- list(PFS = an("e1"), OS = an("e2"))
  im <- c(PFS = 150, OS = 90)
  g <- graph_fast(c(PFS = 0.5, OS = 0.5), matrix(c(0, 1, 1, 0), 2))
  r <- graphtest_fast(dat, g, info.type = "observed", info.max = im)
  dec <- r$decisions
  n_inf <- 0
  for (s in seq_len(30)) {
    z <- vapply(dat, function(x) -x$logrank.z[x$sim == s], numeric(3))
    ev <- vapply(dat, function(x) x$n.event[x$sim == s], numeric(3))
    bl <- list()
    bnd <- function(h, lev) {
      key <- paste(h, lev)
      if (is.null(bl[[key]])) {
        bl[[key]] <<- gsbound_fast(info = ev[, h], info.max = im[[h]], alpha = lev)$upper
      }
      bl[[key]]
    }
    lev <- c(PFS = 0.0125, OS = 0.0125)
    rej <- c(PFS = FALSE, OS = FALSE)
    at <- c(PFS = NA_integer_, OS = NA_integer_)
    lv <- c(PFS = NA_real_, OS = NA_real_)
    bd <- lv
    for (k in 1:3) {
      repeat {
        hit <- NA_character_
        for (h in names(lev)) {
          if (!rej[[h]] && z[k, h] >= bnd(h, lev[[h]])[k]) {
            hit <- h
            break
          }
        }
        if (is.na(hit)) break
        rej[[hit]] <- TRUE
        at[[hit]] <- k
        lv[[hit]] <- lev[[hit]]
        bd[[hit]] <- bnd(hit, lev[[hit]])[k]
        lev[!rej] <- 0.025
      }
    }
    n_inf <- n_inf + is.infinite(bnd("PFS", 0.0125)[3])
    ds <- dec[dec$sim == s, ]
    expect_identical(ds$hypothesis, c("PFS", "OS"))
    expect_identical(ds$rejected, unname(rej))
    expect_identical(ds$look, unname(at))
    expect_equal(ds$level, unname(lv))
    expect_lt(max(abs(ds$bound - unname(bd)), 0, na.rm = TRUE), 1e-5)
    expect_identical(is.na(ds$bound), is.na(unname(bd)))
  }
  expect_gt(n_inf, 15)
  expect_gt(sum(dec$rejected & dec$level == 0.025), 5)
  expect_null(r$bounds)
  expect_identical(r$info.type, "observed")
  expect_identical(r$levels$hypothesis, c("PFS", "PFS", "OS", "OS"))
  expect_equal(r$levels$info.max, c(150, 150, 90, 90))
  out <- capture.output(print(r))
  expect_true(any(grepl("Bounds at the observed information of each trial, at 4 levels", out,
                        fixed = TRUE)))
  # info.col: the information in another column, here the numbers of events
  # divided by 4 with the maximum information divided by 4 (the bounds
  # depend on the ratios of the information only)
  dat4 <- lapply(dat, function(x) transform(x, info4 = n.event / 4))
  r4 <- graphtest_fast(dat4, g, info.type = "observed", info.max = im / 4, info.col = "info4")
  expect_identical(r4$decisions[c("rejected", "look", "level")],
                   r$decisions[c("rejected", "look", "level")])
  expect_equal(r4$decisions$bound, r$decisions$bound, tolerance = 1e-10)
})

test_that("graphtest_fast with info.type = 'observed' equals the planned bounds at the planned events", {
  # Event-driven looks reached in every trial: the numbers of events are the
  # planned ones, and info.max is by default the number of events of the
  # last look
  d <- simdata_fast(nsim = 40, n = c(150, 150), a.time = c(0, 10), a.rate = 30,
                    e.median = list(10, 14), seed = 5)
  a <- analysis_fast(d, control = 1, cutoff.looks = cutoff_fast(d, event.looks = c(60, 120)))
  expect_true(all(a$n.event == a$look.value))
  g1 <- graph_fast(c(H1 = 1))
  p <- graphtest_fast(list(H1 = a), g1)
  o <- graphtest_fast(list(H1 = a), g1, info.type = "observed")
  keep <- c("sim", "hypothesis", "rejected", "look", "cutoff", "level")
  expect_identical(o$decisions[keep], p$decisions[keep])
  expect_gt(sum(o$decisions$rejected), 5)
  expect_lt(max(abs(o$decisions$bound - p$decisions$bound), na.rm = TRUE), 1e-5)
  expect_identical(o$summary, p$summary)
  expect_equal(o$levels, data.frame(hypothesis = "H1", level = 0.025, info.max = 120))
  expect_identical(graphtest_fast(list(H1 = a), g1, info.type = "observed", info.max = 120),
                   o)
})

test_that("graphtest_fast checks the arguments of info.type = 'observed'", {
  z <- rbind(c(1, 2), c(2, 3))
  h1 <- gt_data(z, look_value = c(50, 100))
  h1$n.event <- c(50, 100, 50, 100)
  g1 <- graph_fast(c(H1 = 1))
  ok <- graphtest_fast(list(H1 = h1), g1, info.type = "observed")
  expect_equal(ok$levels$info.max, 100)
  expect_error(graphtest_fast(list(H1 = h1), g1, info.type = "observed", info.frac = c(0.5, 1)),
               "'info.frac' is not used with info.type = \"observed\"", fixed = TRUE)
  expect_error(graphtest_fast(list(H1 = h1), g1, info.type = "observed", sf.eff = "HP"),
               "sf.eff = \"HP\" is not available with info.type = \"observed\"", fixed = TRUE)
  expect_error(graphtest_fast(list(H1 = h1), g1, info.max = 100),
               "'info.max' and 'info.col' are used only with info.type = \"observed\"",
               fixed = TRUE)
  expect_error(graphtest_fast(list(H1 = h1), g1, info.col = "events"),
               "'info.max' and 'info.col' are used only with info.type = \"observed\"",
               fixed = TRUE)
  expect_error(graphtest_fast(list(H1 = h1), g1, info.type = "observed", info.max = c(1, 2)),
               "'info.max' must be NULL, one number, or one number per hypothesis.",
               fixed = TRUE)
  expect_error(graphtest_fast(list(H1 = h1), g1, info.type = "observed", info.max = -1),
               "'info.max' of H1 must be a positive number.", fixed = TRUE)
  expect_error(graphtest_fast(list(H1 = h1), g1, info.type = "observed", info.col = NA),
               "'info.col' must be the name of a column.", fixed = TRUE)
  expect_error(graphtest_fast(list(H1 = h1), g1, info.type = "observed", info.col = "events"),
               "The data of H1 must have the column 'events' for info.type = \"observed\".",
               fixed = TRUE)
  hn <- h1
  hn$n.event[2] <- -1
  expect_error(graphtest_fast(list(H1 = hn), g1, info.type = "observed"),
               "The column 'n.event' of H1 must not be negative.", fixed = TRUE)
  # looks at calendar times (look.value equal to the cutoff): no default
  hc <- gt_data(z, times = c(12, 24), look_value = c(12, 24))
  hc$n.event <- c(40, 90, 45, 95)
  expect_error(graphtest_fast(list(H1 = hc), g1, info.type = "observed"),
               "'info.max' must be given for H1: its looks are not at its own numbers of events",
               fixed = TRUE)
  expect_s3_class(graphtest_fast(list(H1 = hc), g1, info.type = "observed", info.max = 100),
                  "graphtest_fast")
})
