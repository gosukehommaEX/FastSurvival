# Expected values: tools/combtest/test_expected.py, which applies the
# independent implementation of tools/combtest/combtest_reference.py (one
# trial at a time, the intersections enumerated with itertools, the Dunnett
# probabilities by adaptive quadrature). tools/combtest/mutation_check.py
# checks that eleven errors of an implementation change these values.

# Analysis output of one hypothesis from statistics on the benefit-positive
# scale and events (one row per trial, one column per look)
ct_data <- function(z, d = NULL, look_value = NULL, cutoff = NULL) {
  nsim <- nrow(z)
  k <- ncol(z)
  x <- data.frame(sim = rep(seq_len(nsim), each = k), look = rep(seq_len(k), nsim),
                  logrank.z = -as.vector(t(z)))
  if (!is.null(d)) {
    x$n.event <- as.vector(t(d))
  }
  if (!is.null(look_value)) {
    x$look.value <- rep(look_value, nsim)
  }
  if (!is.null(cutoff)) {
    x$cutoff <- as.vector(t(cutoff))
  }
  x
}

# Case 1 of test_expected.py: three hypotheses, three looks, six trials,
# hypotheses dropped after looks 1 and 2
case1_data <- function() {
  z1 <- c(@@case1.H1.z@@)
  z2 <- c(@@case1.H2.z@@)
  z3 <- c(@@case1.H3.z@@)
  d1 <- c(@@case1.H1.d@@)
  d2 <- c(@@case1.H2.d@@)
  d3 <- c(@@case1.H3.d@@)
  lv <- c(@@case1.planned@@)
  list(H1 = ct_data(matrix(z1, 6, 3, byrow = TRUE), matrix(d1, 6, 3, byrow = TRUE), lv),
       H2 = ct_data(matrix(z2, 6, 3, byrow = TRUE), matrix(d2, 6, 3, byrow = TRUE), lv),
       H3 = ct_data(matrix(z3, 6, 3, byrow = TRUE), matrix(d3, 6, 3, byrow = TRUE), lv))
}
case1_selected <- function() {
  s2 <- c(@@case1.selected.look2@@)
  s3 <- c(@@case1.selected.look3@@)
  list(matrix(s2, 6, 3, byrow = TRUE), matrix(s3, 6, 3, byrow = TRUE))
}

test_that("combtest_fast gives the Bonferroni closed test of the reference", {
  dat <- case1_data()
  r <- combtest_fast(dat, bounds = c(@@case1.upper@@), selected = case1_selected(),
                     details = TRUE)
  expect_s3_class(r, "combtest_fast")
  expect_identical(r$decisions$look, c(@@case1.bonferroni.look:int@@))
  zr <- c(@@case1.bonferroni.z@@)
  expect_identical(is.na(r$intersections$z), is.na(zr))
  expect_lt(max(abs(r$intersections$z - zr), na.rm = TRUE), 1e-12)
  pr <- c(@@case1.bonferroni.p@@)
  expect_lt(max(abs(r$intersections$p - pr), na.rm = TRUE), 1e-14)
  expect_identical(nrow(r$intersections), 6L * 7L * 3L)
  expect_identical(r$decisions$rejected, !is.na(r$decisions$look))
  expect_equal(r$weights, sqrt(c(100, 80, 120)))
  expect_equal(r$info.frac, c(100, 180, 300) / 300)
  # the numbers tested at each look are the numbers of selected hypotheses
  i1 <- r$intersections[r$intersections$intersection == "H1,H2,H3", ]
  expect_identical(i1$n.tested, c(3L, 3L, 3L, 3L, 2L, 2L, 3L, 1L, 1L, 3L, 3L, 1L,
                                  3L, 0L, 0L, 3L, 2L, 1L))
  expect_identical(r$trials$n.selected, c(3L, 2L, 1L, 1L, 0L, 1L))
  expect_identical(r$trials$n.rejected, as.integer(rowSums(matrix(r$decisions$rejected, 6, 3,
                                                                    byrow = TRUE))))
})

test_that("combtest_fast gives the Simes, Sidak and Dunnett closed tests of the reference", {
  dat <- case1_data()
  sel <- case1_selected()
  up <- c(@@case1.upper@@)
  rs <- combtest_fast(dat, bounds = up, selected = sel, intersection = "simes", details = TRUE)
  expect_identical(rs$decisions$look, c(@@case1.simes.look:int@@))
  zr <- c(@@case1.simes.z@@)
  expect_identical(is.na(rs$intersections$z), is.na(zr))
  expect_lt(max(abs(rs$intersections$z - zr), na.rm = TRUE), 1e-12)
  rk <- combtest_fast(dat, bounds = up, selected = sel, intersection = "sidak", details = TRUE)
  expect_identical(rk$decisions$look, c(@@case1.sidak.look:int@@))
  zr <- c(@@case1.sidak.z@@)
  expect_identical(is.na(rk$intersections$z), is.na(zr))
  expect_lt(max(abs(rk$intersections$z - zr), na.rm = TRUE), 1e-12)
  rd <- combtest_fast(dat, bounds = up, selected = sel, intersection = "dunnett",
                      alloc = c(1, 2, 0.5), details = TRUE)
  expect_identical(rd$decisions$look, c(@@case1.dunnett.look:int@@))
  zr <- c(@@case1.dunnett.z@@)
  expect_identical(is.na(rd$intersections$z), is.na(zr))
  expect_lt(max(abs(rd$intersections$z - zr), na.rm = TRUE), 1e-11)
  pr <- c(@@case1.dunnett.p@@)
  expect_lt(max(abs(rd$intersections$p - pr), na.rm = TRUE), 1e-12)
  expect_identical(rd$alloc, c(1, 2, 0.5))
  # Simes, Sidak and Dunnett are not more conservative than Bonferroni
  rb <- combtest_fast(dat, bounds = up, selected = sel, details = TRUE)
  pb <- rb$intersections$p
  expect_true(all(rs$intersections$p <= pb + 1e-15, na.rm = TRUE))
  expect_true(all(rk$intersections$p <= pb + 1e-15, na.rm = TRUE))
  expect_true(all(rd$intersections$p <= pb + 1e-12, na.rm = TRUE))
})

test_that("combtest_fast gives the p-value 1 to statistics that cannot be computed, with a warning", {
  z <- list(H1 = c(@@case2.H1.z@@),
            H2 = c(@@case2.H2.z@@))
  d <- list(H1 = c(@@case2.H1.d@@),
            H2 = c(@@case2.H2.d@@))
  dat <- lapply(c(H1 = "H1", H2 = "H2"), function(h) {
    ct_data(matrix(z[[h]], 3, 3, byrow = TRUE), matrix(d[[h]], 3, 3, byrow = TRUE))
  })
  expect_warning(r <- combtest_fast(dat, weights = c(1, 1, 2)),
                 "^3 stage-wise statistics of selected hypotheses could not be computed")
  e1 <- c(@@case2.H1.stage_z@@)
  e2 <- c(@@case2.H2.stage_z@@)
  expect_equal(r$H1$stage.z, e1, tolerance = 1e-13)
  expect_equal(r$H2$stage.z, e2, tolerance = 1e-13)
  e1 <- c(@@case2.H1.comb_z@@)
  e2 <- c(@@case2.H2.comb_z@@)
  expect_equal(r$H1$comb.z, e1, tolerance = 1e-13)
  expect_equal(r$H2$comb.z, e2, tolerance = 1e-13)
  expect_identical(which(is.na(r$H1$stage.z)), c(6L, 9L))
  expect_identical(which(is.na(r$H1$comb.z)), c(6L, 9L))
  expect_identical(which(is.na(r$H2$stage.z)), 6L)
  expect_identical(which(is.na(r$H2$comb.z)), 6L)
  expect_equal(attr(r, "info.frac"), c(1, 2, 6) / 6)
  expect_identical(names(r$H1), c(names(dat$H1), "stage.z", "comb.z"))
  sel3 <- matrix(c(@@case2.selected.look3@@), 3, 2, byrow = TRUE)
  expect_warning(rb <- combtest_fast(dat, bounds = c(@@case2.upper@@), weights = c(1, 1, 2),
                                     selected = list(c(TRUE, TRUE), sel3), details = TRUE),
                 "^2 stage-wise statistics")
  expect_identical(rb$decisions$look, c(@@case2.bonferroni.look:int@@))
  zr <- c(@@case2.bonferroni.z@@)
  expect_identical(is.na(rb$intersections$z), is.na(zr))
  expect_lt(max(abs(rb$intersections$z - zr), na.rm = TRUE), 1e-12)
})

test_that("a look without new events adds no evidence at that look or later", {
  # Expected values from the formulas, with the stage-wise statistic
  # -qnorm(1e-100, lower.tail = FALSE) (p-value 1) at look 2; with the
  # statistic 0 instead, the closed test would reject at look 3
  # (combined statistic 2.53), and the Fisher test at look 2 (product 0.003)
  qmax <- qnorm(1e-100, lower.tail = FALSE)
  x <- data.frame(sim = 1L, look = 1:3, logrank.z = -c(2.9, 2.9, 3.1), n.event = c(50, 50, 100))
  s3 <- (sqrt(100) * 3.1 - sqrt(50) * 2.9) / sqrt(50)
  expect_warning(r <- combtest_fast(x, weights = c(1, 1, 1)),
                 "^1 stage-wise statistic of selected hypotheses could not be computed")
  expect_equal(r$H1$stage.z, c(2.9, NA, s3), tolerance = 1e-14)
  expect_equal(r$H1$comb.z, c(2.9, NA, (2.9 - qmax + s3) / sqrt(3)), tolerance = 1e-14)
  expect_warning(rb <- combtest_fast(x, bounds = c(2.96, 2.4, 2.0), weights = c(1, 1, 1),
                                     details = TRUE), "was given the p-value 1.", fixed = TRUE)
  expect_equal(rb$intersections$p, pnorm(c(2.9, -qmax, s3), lower.tail = FALSE),
               tolerance = 1e-14)
  expect_equal(rb$intersections$z, c(2.9, (2.9 - qmax) / sqrt(2), (2.9 - qmax + s3) / sqrt(3)),
               tolerance = 1e-13)
  expect_false(any(rb$intersections$rejected))
  expect_identical(rb$decisions$look, NA_integer_)
  p1 <- 0.006
  x2 <- data.frame(sim = 1L, look = 1:2, logrank.z = rep(qnorm(p1), 2), n.event = c(50, 50))
  expect_warning(rf <- combtest_fast(x2, bounds = data.frame(alpha.spent = c(0.005, 0.025),
                                                             info.frac = c(0.5, 1)),
                                     combination = "fisher", details = TRUE), "^1 stage-wise")
  expect_equal(rf$intersections$p, c(p1, 1), tolerance = 1e-12)
  expect_equal(rf$intersections$product, c(p1, p1), tolerance = 1e-12)
  expect_false(any(rf$intersections$rejected))
  # without bounds, graphtest_fast() does not test the look of a dropped group
  dat <- list(H1 = data.frame(sim = 1L, look = 1:2, logrank.z = c(-3.5, -3.6),
                              n.event = c(50, 100)),
              H2 = data.frame(sim = 1L, look = 1:2, logrank.z = c(-2.9, NA), n.event = c(50, NA)))
  expect_warning(cmb <- combtest_fast(dat, weights = sqrt(c(0.5, 0.5))), "^1 stage-wise")
  expect_equal(cmb$H2$comb.z, c(2.9, NA), tolerance = 1e-14)
  expect_identical(is.na(cmb$H2$comb.z), c(FALSE, TRUE))
  g <- graph_fast(weights = c(H1 = 0.5, H2 = 0.5), transition = matrix(c(0, 1, 1, 0), 2))
  expect_identical(graphtest_fast(cmb, g)$decisions$rejected, c(TRUE, FALSE))
})

test_that("combtest_fast takes the statistics of the looks as stage-wise statistics on request", {
  z1 <- matrix(c(@@case3.H1.z@@), 4, 2, byrow = TRUE)
  z2 <- matrix(c(@@case3.H2.z@@), 4, 2, byrow = TRUE)
  r <- combtest_fast(list(H1 = ct_data(z1), H2 = ct_data(z2)), bounds = c(2.7, 2.0),
                     weights = sqrt(c(0.4, 0.6)), intersection = "simes",
                     increments = FALSE, details = TRUE)
  expect_identical(r$decisions$look, c(@@case3.simes.look:int@@))
  zr <- c(@@case3.simes.z@@)
  expect_lt(max(abs(r$intersections$z - zr)), 1e-12)
  # case 5: an intersection rejected at look 1 and not at look 2, and the
  # truncation of a very large statistic
  y1 <- matrix(c(@@case5.H1.z@@), 2, 2, byrow = TRUE)
  y2 <- matrix(c(@@case5.H2.z@@), 2, 2, byrow = TRUE)
  r5 <- combtest_fast(list(H1 = ct_data(y1), H2 = ct_data(y2)), bounds = c(2.9, 3.65),
                      weights = c(1, 1), increments = FALSE, details = TRUE)
  expect_identical(r5$decisions$look, c(@@case5.bonferroni.look:int@@))
  zr <- c(@@case5.bonferroni.z@@)
  expect_lt(max(abs(r5$intersections$z - zr)), 1e-12)
  i12 <- r5$intersections[r5$intersections$intersection == "H1,H2" & r5$intersections$sim == 1, ]
  expect_lt(i12$z[2L], 3.65)
  expect_identical(i12$rejected, c(TRUE, TRUE))
  # case 6: Dunnett with stage-wise statistics far below zero, whose
  # intersection statistics are the truncation and not NaN
  y1 <- matrix(c(@@case6.H1.z@@), 2, 2, byrow = TRUE)
  y2 <- matrix(c(@@case6.H2.z@@), 2, 2, byrow = TRUE)
  r6 <- combtest_fast(list(H1 = ct_data(y1), H2 = ct_data(y2)), bounds = c(2.9, 2.0),
                      weights = c(1, 1), intersection = "dunnett", increments = FALSE,
                      details = TRUE)
  # no rejection: every look is NA (integer)
  expect_identical(r6$decisions$look, as.integer(c(@@case6.dunnett.look:int@@)))
  expect_false(any(r6$decisions$rejected))
  zr <- c(@@case6.dunnett.z@@)
  expect_true(all(is.finite(r6$intersections$z)))
  expect_lt(max(abs(r6$intersections$z - zr)), 1e-12)
})

test_that("the Dunnett probabilities equal those of the reference", {
  lam <- c(@@case4.lambda@@)
  cc <- c(@@case4.c@@)
  sel <- matrix(c(@@case4.selected@@), 11, 4, byrow = TRUE)
  p <- .dunnett_p(cc, lam, sel, .gauss_hermite(128L))
  pr <- c(@@case4.p@@)
  expect_lt(max(abs(p - pr)), 1e-12)
  # thresholds far below zero: the probability is 1, not above it
  expect_true(all(p <= 1))
  expect_identical(p[cc < -8], c(1, 1))
  gh <- .gauss_hermite(128L)
  expect_equal(sum(gh$w), 1, tolerance = 1e-14)
  expect_equal(sum(gh$w * gh$x^2), 1, tolerance = 1e-12)
})

test_that("Dunnett probabilities with a shared allocation ratio equal those of the reference", {
  # hypotheses 1, 3 and 4 have the same allocation ratio, and hypothesis 1 is
  # selected in every trial
  lam <- c(@@case7.lambda@@)
  cc <- c(@@case7.c@@)
  sel <- matrix(c(@@case7.selected@@), 12, 4, byrow = TRUE)
  gh <- .gauss_hermite(128L)
  p <- .dunnett_p(cc, lam, sel, gh)
  pr <- c(@@case7.p@@)
  expect_lt(max(abs(p - pr)), 1e-12)
  expect_identical(p[cc < -8], 1)
  # hypothesis 4 is selected only in a trial with one selected hypothesis
  cb <- c(@@case7b.c@@)
  sb <- matrix(c(@@case7b.selected@@),
    6, 4, byrow = TRUE)
  pb <- .dunnett_p(cb, lam, sb, gh)
  pr <- c(@@case7b.p@@)
  expect_lt(max(abs(pb - pr)), 1e-12)
})

test_that("combined statistics equal the cumulative statistics at the planned events", {
  z <- rbind(c(1.2, 2.0, 2.4), c(-0.3, 0.8, 1.9))
  d <- matrix(c(100, 180, 300), 2, 3, byrow = TRUE)
  x <- ct_data(z, d, look_value = c(100, 180, 300))
  r <- combtest_fast(x)
  expect_identical(names(r), "H1")
  expect_equal(r$H1$comb.z, -x$logrank.z, tolerance = 1e-12)
  expect_equal(attr(r, "weights"), sqrt(c(100, 80, 120)))
  expect_equal(attr(r, "info.frac"), c(100, 180, 300) / 300)
  inc <- (sqrt(180) * z[, 2] - sqrt(100) * z[, 1]) / sqrt(80)
  expect_equal(r$H1$stage.z[c(2L, 5L)], inc, tolerance = 1e-12)
  expect_equal(r$H1$stage.z[c(1L, 4L)], z[, 1])
  # with other numbers of events the weights stay those of the plan
  x2 <- ct_data(z, d + matrix(c(0, 30, 60), 2, 3, byrow = TRUE), look_value = c(100, 180, 300))
  r2 <- combtest_fast(x2)
  expect_equal(attr(r2, "weights"), sqrt(c(100, 80, 120)))
  expect_false(isTRUE(all.equal(r2$H1$comb.z, -x2$logrank.z)))
})

test_that("a single hypothesis gives the group sequential test of graphtest_fast", {
  z <- matrix(c(3.1, 3.3, 3.2, 1.0, 2.5, 2.4, 0.5, 1.4, 2.2, 2.2, 2.6, 2.8,
                -0.4, 0.3, 1.1, 1.9, 2.4, 2.0), 6, 3, byrow = TRUE)
  d <- matrix(c(102, 175, 290, 98, 185, 310, 100, 178, 305, 97, 181, 296,
                104, 179, 300, 99, 183, 302), 6, 3, byrow = TRUE)
  x <- ct_data(z, d, look_value = c(100, 180, 300))
  b <- gsbound_fast(c(100, 180, 300) / 300)
  r <- combtest_fast(x, bounds = b)
  cs <- combtest_fast(x)
  g <- graph_fast(c(H1 = 1))
  gt <- graphtest_fast(cs, g, col = "comb.z", direction = "upper",
                       info.frac = attr(cs, "info.frac"))
  expect_identical(r$decisions$rejected, gt$decisions$rejected)
  expect_identical(r$decisions$look, gt$decisions$look)
  expect_true(any(r$decisions$rejected) && !all(r$decisions$rejected))
  # weights that give the information fractions of the bounds are accepted
  r2 <- combtest_fast(x, bounds = b, weights = 2 * sqrt(c(100, 80, 120)))
  expect_identical(r2$decisions, r$decisions)
  expect_error(combtest_fast(x, bounds = b, weights = c(1, 1, 1)),
               "do not give the information fractions of 'bounds'")
})

test_that("combtest_fast applies the closed test to adapted simulated trials", {
  d <- simdata_fast(nsim = 60, n = c(120, 120, 120), a.time = c(0, 12), a.rate = 30,
                    e.median = list(10, 14, 16), seed = 3, adaptable = TRUE)
  cut1 <- cutoff_fast(d, event.looks = 120)
  r1 <- pairwise_fast(d, control = 1, cutoff.looks = cut1)
  z2 <- r1$logrank.z[r1$arm == 2]
  z3 <- r1$logrank.z[r1$arm == 3]
  keep <- cbind(H2 = z2 <= z3, H3 = z3 < z2)
  a <- adapt_fast(d, cutoff = cut1, arms = cbind(TRUE, keep))
  cut <- cutoff_fast(a, event.looks = c(120, 240))
  r <- pairwise_fast(a, control = 1, cutoff.looks = cut)
  dat <- list(H2 = r[r$arm == 2, ], H3 = r[r$arm == 3, ])
  b <- gsbound_fast(c(0.5, 1))
  res <- combtest_fast(dat, bounds = b, selected = keep, intersection = "dunnett",
                       details = TRUE)
  expect_identical(nrow(res$decisions), 120L)
  expect_identical(res$trials$n.selected, rep(1L, 60))
  expect_equal(res$weights, sqrt(c(0.5, 0.5)))
  expect_identical(res$summary$quantity, c("H2", "H3", "any", "all"))
  expect_equal(res$summary$probability[3L], mean(res$trials$n.rejected > 0))
  # a dropped hypothesis is rejected only if its own test rejected at look 1
  it <- res$intersections
  for (h in c("H2", "H3")) {
    dr <- res$decisions[res$decisions$hypothesis == h, ]
    dropped <- !keep[, h] & dr$rejected
    own <- it[it$intersection == h & it$look == 1L, ]
    expect_true(all(own$rejected[dropped]))
    expect_true(all(is.na(it$z[it$intersection == h & it$look == 2L][!keep[, h]])))
  }
  # the calendar time of a rejection is the cutoff of its look
  rj <- res$decisions[res$decisions$rejected, ]
  expect_equal(rj$cutoff, cut[cbind(rj$sim, rj$look)])
})

test_that("combtest_fast stops with clear errors", {
  x <- ct_data(matrix(c(1, 2, 1, 2), 2, 2, byrow = TRUE),
               matrix(c(50, 100, 50, 100), 2, 2, byrow = TRUE), look_value = c(50, 100))
  expect_error(combtest_fast(list(x, x)), "'data' must be a data frame, or a list")
  expect_error(combtest_fast(list(H1 = x, H1 = x)), "distinct names")
  expect_error(combtest_fast(x, increments = NA), "'increments' must be TRUE or FALSE")
  expect_error(combtest_fast(x, bounds = c(3, 2), details = "yes"), "'details' must be TRUE")
  expect_error(combtest_fast(x, col = c("a", "b")), "'col' must have one value")
  expect_error(combtest_fast(x, direction = "down"), "'direction' must have one value")
  expect_error(combtest_fast(x, info.col = c("a", "b")), "'info.col' must be the name")
  expect_error(combtest_fast(x[, -4]), "the columns 'sim', 'look', 'logrank.z', 'n.event'")
  expect_error(combtest_fast(x[c(1, 1, 2, 3, 4), ]), "at most one row per simulation and look")
  expect_error(combtest_fast(list(H1 = x, H2 = x[x$sim == 1, ])), "the same simulated trials")
  x3 <- x
  x3$look[x3$look == 2] <- 3
  expect_error(combtest_fast(x3), "must be numbered 1, 2")
  expect_error(combtest_fast(list(H1 = x, H2 = x[x$look == 1, ])), "the same number of looks")
  xp <- rbind(cbind(x, population = "A"), cbind(x, population = "B"))
  expect_error(combtest_fast(xp), "one population and one comparison")
  expect_error(combtest_fast(x, bounds = c(3, 2, 1)), "'bounds' must be a numeric vector")
  expect_error(combtest_fast(x, bounds = data.frame(lower = c(1, 2))), "'bounds' must be")
  expect_error(combtest_fast(x, weights = c(1, -1)), "'weights' must be positive numbers")
  xn <- x
  xn$look.value <- NULL
  expect_error(combtest_fast(xn), "'weights' must be given")
  expect_error(combtest_fast(x, selected = c(TRUE)), "'selected' is used only with 'bounds'")
  expect_error(combtest_fast(x, alloc = 2), "'alloc' is used only with 'bounds'")
  expect_error(combtest_fast(x, details = TRUE), "'details' is used only with 'bounds'")
  expect_error(combtest_fast(x, bounds = c(3, 2), alloc = 2),
               "'alloc' is used only with intersection = \"dunnett\"")
  expect_error(combtest_fast(x, bounds = c(3, 2), intersection = "dunnett", alloc = c(1, 2)),
               "'alloc' must have one positive value")
  xi <- x
  xi$logrank.z[2] <- -Inf
  expect_error(combtest_fast(list(H1 = xi, H2 = x), bounds = c(3, 2), intersection = "dunnett"),
               "The statistics of H1 must be finite or NA.", fixed = TRUE)
  many <- stats::setNames(rep(list(x), 9), paste0("H", 1:9))
  expect_error(combtest_fast(many, bounds = c(3, 2)), "at most 8 hypotheses")
  xc1 <- cbind(x, cutoff = c(10, 20, 11, 21))
  xc2 <- cbind(x, cutoff = c(10, 20, 11, 22))
  expect_error(combtest_fast(list(H1 = xc1, H2 = xc2), bounds = c(3, 2)),
               "at the same calendar times")
  expect_silent(combtest_fast(list(H1 = xc1, H2 = xc2)))
  xy <- list(H1 = x, H2 = x)
  expect_error(combtest_fast(xy, bounds = c(3, 2), selected = list(c(TRUE, FALSE), c(TRUE, TRUE))),
               "one element per look after the first \\(1\\)")
  expect_error(combtest_fast(xy, bounds = c(3, 2), selected = c(TRUE, NA)),
               "Each element of 'selected' must be a logical vector")
  expect_error(combtest_fast(xy, bounds = c(3, 2), selected = matrix(TRUE, 3, 2)),
               "Each element of 'selected'")
  expect_error(combtest_fast(xy, bounds = c(3, 2), selected = c(H1 = TRUE, H3 = FALSE)),
               "must be those of 'data'")
  x3l <- ct_data(matrix(1, 2, 3), matrix(c(50, 100, 150), 2, 3, byrow = TRUE),
                 look_value = c(50, 100, 150))
  expect_error(combtest_fast(list(H1 = x3l, H2 = x3l), bounds = c(3, 2.5, 2),
                             selected = list(c(TRUE, FALSE), c(TRUE, TRUE))),
               "cannot be selected at a later look")
  x1l <- x[x$look == 1, ]
  expect_error(combtest_fast(list(H1 = x1l, H2 = x1l), bounds = 2, weights = 1,
                             selected = c(TRUE, FALSE)), "needs at least two looks")
})

test_that("selected accepts named vectors and matrices in any order of the hypotheses", {
  dat <- case1_data()
  sel <- case1_selected()
  up <- c(@@case1.upper@@)
  r <- combtest_fast(dat, bounds = up, selected = sel)
  sel_named <- lapply(sel, function(s) {
    colnames(s) <- c("H1", "H2", "H3")
    s[, c(3, 1, 2)]
  })
  expect_identical(combtest_fast(dat, bounds = up, selected = sel_named)$decisions, r$decisions)
  v <- c(H3 = TRUE, H1 = TRUE, H2 = FALSE)
  r1 <- combtest_fast(dat, bounds = up, selected = v)
  r2 <- combtest_fast(dat, bounds = up, selected = list(c(TRUE, FALSE, TRUE),
                                                        c(TRUE, FALSE, TRUE)))
  expect_identical(r1$decisions, r2$decisions)
  expect_identical(r1$trials$n.selected, rep(2L, 6))
})

test_that("combtest_fast takes the output of pairwise_fast() as one hypothesis per arm", {
  d <- simdata_fast(nsim = 20, n = c(60, 60, 60), a.time = c(0, 8), a.rate = 22.5,
                    e.median = list(8, 11, 13), seed = 72)
  r <- pairwise_fast(d, control = 1, cutoff.looks = cutoff_fast(d, event.looks = c(50, 100)))
  by_arm <- list("2" = r[r$arm == 2, ], "3" = r[r$arm == 3, ])
  b <- gsbound_fast(c(0.5, 1))
  res <- r |> combtest_fast(bounds = b, intersection = "dunnett")
  expect_identical(res, combtest_fast(by_arm, bounds = b, intersection = "dunnett"))
  expect_identical(res$summary$quantity, c("2", "3", "any", "all"))
  expect_identical(r |> combtest_fast(weights = c(1, 1)),
                   combtest_fast(by_arm, weights = c(1, 1)))
  expect_identical(list(A = r) |> combtest_fast(weights = c(1, 1)),
                   combtest_fast(list(A.2 = by_arm[["2"]], A.3 = by_arm[["3"]]),
                                 weights = c(1, 1)))
  # One arm: one hypothesis named H1, as before
  expect_identical(by_arm[["2"]] |> combtest_fast(weights = c(1, 1)),
                   combtest_fast(list(H1 = by_arm[["2"]]), weights = c(1, 1)))
})

test_that("combtest_fast asks for weights when the looks are at calendar times", {
  d <- simdata_fast(nsim = 100, n = c(60, 60), a.time = c(0, 12), a.rate = 10,
                    e.median = list(12, 12), seed = 3)
  r <- analysis_fast(d, control = 1, time.looks = c(9, 30))
  expect_error(combtest_fast(r), "looks are at calendar times")
  x <- combtest_fast(r, weights = c(1, 1))
  expect_equal(attr(x, "info.frac"), c(0.5, 1))
})

test_that("Fisher critical values of two looks equal the closed form", {
  # With E_i = -log(p_i) independent standard exponential, the probability of
  # E_1 < b_1 and E_1 + v E_2 >= b_2 is exp(-b_2 / v) (1 - exp(-a b_1)) / a
  # with a = 1 - 1 / v (b_1 exp(-b_2) for v = 1), so that
  # c_2 = exp(-b_2) = ((alpha_2 - alpha_1) / g)^v with g = (1 - exp(-a b_1)) / a
  for (cs in list(list(a = c(0.005, 0.025), v = 1), list(a = c(0.008, 0.025), v = sqrt(7 / 3)),
                  list(a = c(0.01, 0.025), v = 3))) {
    b1 <- -log(cs$a[1])
    g <- if (cs$v == 1) b1 else -expm1(-(1 - 1 / cs$v) * b1) / (1 - 1 / cs$v)
    expect_equal(FastSurvival:::.fisher_crit(cs$a, c(1, cs$v)),
                 c(cs$a[1], ((cs$a[2] - cs$a[1]) / g)^cs$v), tolerance = 1e-12)
  }
})

test_that("Fisher critical values from an alpha spending equal those of rpact", {
  # rpact 5.0.0: getDesignFisher(kMax, alpha = 0.025, method = "userDefinedAlpha",
  # userAlphaSpending = a, informationRates = t)$criticalValues
  t1 <- c(0.3, 0.6, 1)
  a1 <- 0.025 * log(1 + (exp(1) - 1) * t1)
  crit1 <- c(0.0103933805460907, 0.00160282667768001, 0.00021117768595218)
  expect_equal(FastSurvival:::.fisher_crit(a1, sqrt(diff(c(0, t1)) / t1[1])), crit1,
               tolerance = 1e-8)
  t2 <- c(0.25, 0.5, 0.75, 1)
  a2 <- 0.025 * (1 - exp(2 * t2)) / (1 - exp(2))
  expect_equal(FastSurvival:::.fisher_crit(a2, rep(1, 4)),
               c(0.00253840810228879, 0.00070029696772167, 0.000270023928004548,
                 0.000129455656139044), tolerance = 1e-8)
  x <- data.frame(sim = 1L, look = 1:3, logrank.z = c(-1, -2, -3), n.event = c(30, 60, 100))
  r <- combtest_fast(x, bounds = data.frame(alpha.spent = a1, info.frac = t1),
                     combination = "fisher")
  expect_equal(r$bounds, crit1, tolerance = 1e-8)
  expect_identical(r$combination, "fisher")
  expect_equal(r$weights, sqrt(diff(c(0, t1))))
})

test_that("the Fisher closed test equals that of rpact", {
  # rpact 5.0.0: getClosedCombinationTestResults(getStageResults(design,
  # dataInput = getDataset(cumulativeEvents1 = c(40, 90, 150),
  # cumulativeLogRanks1 = c(2.1, 2.6, 3.3), cumulativeEvents2 = c(45, 95, NA),
  # cumulativeLogRanks2 = c(1.4, 1.9, NA), cumulativeEvents3 = c(38, NA, NA),
  # cumulativeLogRanks3 = c(0.3, NA, NA)), stage = 3, directionUpper = TRUE,
  # intersectionTest)) with the design of the test above (t1, a1)
  mk <- function(e, z) data.frame(sim = 1L, look = 1:3, logrank.z = -z, n.event = e)
  dat <- list(H1 = mk(c(40, 90, 150), c(2.1, 2.6, 3.3)), H2 = mk(c(45, 95, NA), c(1.4, 1.9, NA)),
              H3 = mk(c(38, NA, NA), c(0.3, NA, NA)))
  crit <- c(0.0103933805460907, 0.00160282667768001, 0.00021117768595218)
  sel <- list(c(TRUE, TRUE, FALSE), c(TRUE, FALSE, FALSE))
  names_int <- c("H1,H2,H3", "H1,H2", "H1,H3", "H2,H3", "H1", "H2", "H3")
  stage1 <- c(0.0535932616884497, 0.0357288411256331, 0.0357288411256331, 0.1615133184675421,
              0.0178644205628166, 0.0807566592337711, 0.3820885778110473)
  expected <- list(
    bonferroni = cbind(stage1,
                       c(0.005756164781400066, 0.003837443187600045, 0.001918721593800022,
                         0.015890378957930214, 0.000959360796900011, 0.007945189478965107, NA),
                       c(6.65147309571147e-05, 4.43431539714098e-05, 2.21715769857049e-05, NA,
                         1.10857884928525e-05, NA, NA)),
    simes = cbind(stage1,
                  c(0.005272736922881876, 0.003515157948587917, 0.001918721593800022,
                    0.015890378957930214, 0.000959360796900011, 0.007945189478965107, NA),
                  c(6.09285333467866e-05, 4.06190222311911e-05, 2.21715769857049e-05, NA,
                    1.10857884928525e-05, NA, NA)))
  rej <- cbind(rep(FALSE, 7), c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
               c(TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE))
  for (test in names(expected)) {
    r <- combtest_fast(dat, bounds = crit, weights = sqrt(c(0.3, 0.3, 0.4)), selected = sel,
                       intersection = test, details = TRUE, combination = "fisher")
    it <- r$intersections
    expect_false("z" %in% names(it))
    for (k in 1:3) {
      m <- match(paste(names_int, k), paste(it$intersection, it$look))
      expect_equal(it$product[m], expected[[test]][, k], tolerance = 1e-8)
      expect_identical(it$rejected[m], rej[, k])
    }
    expect_identical(r$decisions$look, c(3L, NA, NA))
    expect_identical(r$bounds, crit)
  }
})

test_that("combtest_fast checks the arguments of the Fisher combination test", {
  x <- data.frame(sim = 1L, look = 1:2, logrank.z = c(-1, -2), n.event = c(50, 100))
  expect_error(combtest_fast(x, weights = c(1, 1), combination = "fisher"),
               "The Fisher combination test needs 'bounds'")
  for (b in list(c(0.01, 1.2), c(0.01, 0), c(0.01, NA), 0.01, data.frame(upper = c(3, 2)))) {
    expect_error(combtest_fast(x, bounds = b, weights = c(1, 1), combination = "fisher"),
                 "must be the critical values of the looks (2 numbers in (0, 1])", fixed = TRUE)
  }
  expect_error(combtest_fast(x, bounds = gsbound_fast(c(0.5, 1)), combination = "fisher"),
               "too large for the Fisher combination test")
  expect_error(combtest_fast(x, bounds = data.frame(alpha.spent = c(0.02, 0.01)), weights = c(1, 1),
                             combination = "fisher"), "must increase at every look")
  expect_identical(combtest_fast(x, bounds = c(3, 2), weights = c(1, 1))$combination, "normal")
})

test_that("details = FALSE gives the decisions of details = TRUE (three hypotheses)", {
  # Without details, an intersection is not computed for the trials in which
  # each of its hypotheses belongs to an intersection not rejected at any
  # look; with details, every intersection is computed
  set.seed(11)
  nsim <- 400
  mk <- function(shift) {
    z1 <- rnorm(nsim, shift)
    z2 <- (z1 + rnorm(nsim, shift)) / sqrt(2)
    data.frame(sim = rep(seq_len(nsim), each = 2), look = rep(1:2, nsim),
               logrank.z = -as.vector(rbind(z1, z2)), n.event = rep(c(100, 200), nsim))
  }
  dat <- list(H1 = mk(1.5), H2 = mk(2.5), H3 = mk(0))
  b <- gsbound_fast(c(0.5, 1), sf.eff = "Pocock")
  for (it in c("bonferroni", "simes", "sidak", "dunnett")) {
    a <- combtest_fast(dat, bounds = b, intersection = it)$decisions
    d <- combtest_fast(dat, bounds = b, intersection = it, details = TRUE)$decisions
    expect_identical(a, d, label = it)
  }
})
