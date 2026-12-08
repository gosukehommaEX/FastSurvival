# Checks in R that the change of combtest_fast() for speed of FastSurvival
# 2.1.0 (J1, 2026-12-08) keeps the results.
#
# The change: the intersections are computed from the largest to the
# smallest, and without details a trial is not computed for an intersection
# each of whose hypotheses belongs to an intersection already found not
# rejected at any look in that trial, nor at the looks after the rejection of
# the intersection; with Dunnett intersections, the matrices of
# pnorm(log.p = TRUE) of each look are computed once for each hypothesis whose
# statistic can be the threshold and shared by the intersections
# (.dunnett_lp()), for blocks of trials.
#
# combtest_fast() of the package is compared by identical() with the code
# before the change (tools/combtest/before_j1/: copies of R/combtest_fast.R,
# R/dot-intersection_p.R and R/dot-dunnett_p.R of commit 0a1c6c1, checked
# by their MD5 with LF line ends; their enclosing environment is the
# namespace, so that the other functions are those of the package) on random
# inputs: one to six hypotheses, one to four looks, the four intersection
# tests, allocation ratios all equal, two values, or different, hypotheses
# selected at random (also none in a trial), missing statistics and looks
# without new events, with and without details. The element 'combination'
# that the Fisher combination test (J2) added to the result is dropped before
# the comparison. A copy of the package function with small blocks of trials
# is compared too. Self-checks: a change of one unit in the last place is
# found, and two changed copies of the new code (trials skipped when any
# hypothesis of the intersection can no longer be rejected; the threshold of
# the first selected hypothesis instead of the largest) give other results.
# Then both versions are timed alternately on the calls (c) and (d) of
# tools/timings/time_adapt_combtest.R with Dunnett intersections, and on (d)
# without selection.
#
# Run from the package root after devtools::load_all():
#   source("tools/combtest/shared_same_values.R")
# It writes tools/combtest/shared_same_values_R_output.txt.

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
ns <- asNamespace("FastSurvival")
out_path <- file.path("tools", "combtest", "shared_same_values_R_output.txt")
lines <- c("Check that the change of combtest_fast() for speed keeps the results (J1)",
           sprintf("Run at: %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
           sprintf("%s; FastSurvival %s; BLAS %s", R.version.string,
                   as.character(utils::packageVersion("FastSurvival")),
                   basename(extSoftVersion()[["BLAS"]])), "")
say <- function(...) {
  lines <<- c(lines, sprintf(...))
}
t_start <- Sys.time()

# The code before the change, checked by its MD5 with LF line ends
md5_expected <- c("combtest_fast.R" = "04209c409440c27792888053f03dee52",
                  "dot-dunnett_p.R" = "6351721a8cb73d8b09477254024b6178",
                  "dot-intersection_p.R" = "57cee731e276161d0752566a648f84b2")
before_env <- new.env(parent = ns)
ok_md5 <- TRUE
for (f in names(md5_expected)) {
  src <- file.path("tools", "combtest", "before_j1", f)
  tmp <- tempfile(fileext = ".R")
  con <- file(tmp, "wb")
  writeLines(readLines(src), con, sep = "\n")
  close(con)
  md5 <- unname(tools::md5sum(tmp))
  ok_md5 <- ok_md5 && identical(md5, md5_expected[[f]])
  say("before_j1/%s: MD5 %s (expected %s): %s", f, md5, md5_expected[[f]],
      if (identical(md5, md5_expected[[f]])) "OK" else "FAIL")
  sys.source(src, envir = before_env)
}
combtest_before <- get("combtest_fast", envir = before_env)

# Copies of the code of the package (read from R/, which devtools::load_all()
# loaded): unchanged, with small blocks of trials, and two changed copies for
# the self-checks, each in its own environment under the namespace
copy_fun <- function(fn_name, file, from = character(0), to = character(0),
                     extra = list()) {
  txt <- readLines(file.path("R", file))
  for (i in seq_along(from)) {
    hit <- grep(from[i], txt, fixed = TRUE)
    if (length(hit) != 1L) {
      stop(sprintf("'%s' found %d times in R/%s.", from[i], length(hit), file))
    }
    txt[hit] <- sub(from[i], to[i], txt[hit], fixed = TRUE)
  }
  env <- new.env(parent = ns)
  for (nm in names(extra)) {
    assign(nm, extra[[nm]], envir = env)
  }
  eval(parse(text = txt, keep.source = FALSE), envir = env)
  get(fn_name, envir = env, inherits = FALSE)
}
combtest_copy <- copy_fun("combtest_fast", "combtest_fast.R")
combtest_blocks <- copy_fun("combtest_fast", "combtest_fast.R", c("2^24 %/%", "max(256L,"),
                            c("2^12 %/%", "max(7L,"))
# Changed copy 1: a trial is skipped when any hypothesis of the intersection
# can no longer be rejected (instead of all of them)
combtest_any <- copy_fun("combtest_fast", "combtest_fast.R",
                         "rowSums(alive[, mem, drop = FALSE]) > 0L",
                         "rowSums(alive[, mem, drop = FALSE]) == length(mem)")
# Changed copy 2: the shared matrices taken for the first selected hypothesis
# of the trial instead of the one with the largest statistic
lp_first <- copy_fun(".dunnett_lp", "dot-dunnett_lp.R",
                     "mats[[u]][pos[cbind(rows, top)], , drop = FALSE]",
                     paste0("mats[[u]][pos[cbind(rows, max.col(sel[rows, , drop = FALSE] + 0, ",
                            "ties.method = \"first\"))], , drop = FALSE]"))
combtest_first <- copy_fun("combtest_fast", "combtest_fast.R",
                           "lp_k[[k]] <- .dunnett_lp(", "lp_k[[k]] <- lp_first(",
                           extra = list(lp_first = lp_first))

drop_comb <- function(x) {
  x$combination <- NULL
  x
}
make_data <- function(nsim, m, nlook, delta, na_prob, noinc_prob) {
  ev <- cumsum(sample(40:120, nlook, replace = TRUE))
  out <- vector("list", m)
  for (i in seq_len(m)) {
    inc <- matrix(stats::rnorm(nsim * nlook, delta[i] * sqrt(diff(c(0, ev))) / 2),
                  nsim, nlook)
    zc <- t(apply(inc, 1, function(v) cumsum(v * sqrt(diff(c(0, ev)))) / sqrt(ev)))
    if (nlook == 1L) {
      zc <- matrix(zc, nsim, 1L)
    }
    nev <- matrix(rep(ev, each = nsim), nsim, nlook)
    nev[matrix(stats::runif(nsim * nlook) < noinc_prob, nsim, nlook)] <- ev[1L]
    zc[matrix(stats::runif(nsim * nlook) < na_prob, nsim, nlook)] <- NA
    out[[i]] <- data.frame(sim = rep(seq_len(nsim), each = nlook),
                           look = rep(seq_len(nlook), nsim),
                           logrank.z = -as.vector(t(zc)), n.event = as.vector(t(nev)))
  }
  names(out) <- paste0("H", seq_len(m))
  out
}
run <- function(f, dat, b, sel, test, al, det) {
  suppressWarnings(f(dat, bounds = b, selected = sel, intersection = test,
                     alloc = if (test == "dunnett") al else NULL, details = det))
}

set.seed(20261208)
tests <- c("bonferroni", "simes", "sidak", "dunnett")
n_case <- 120L
same <- 0L
same_blocks <- 0L
same_copy <- 0L
diff_any <- 0L
diff_first <- 0L
n_first <- 0L
found_ulp <- FALSE
by_test <- stats::setNames(integer(4), tests)
for (i_case in seq_len(n_case)) {
  m <- sample(1:6, 1L, prob = c(1, 3, 3, 2, 1, 1))
  nlook <- sample(1:4, 1L)
  nsim <- sample(c(40L, 200L, 600L), 1L)
  dat <- make_data(nsim, m, nlook, stats::runif(m, -0.2, 0.5),
                   na_prob = sample(c(0, 0.02), 1L), noinc_prob = sample(c(0, 0.02), 1L))
  tt <- if (nlook == 1L) 1 else seq_len(nlook) / nlook
  b <- gsbound_fast(tt)
  sel <- switch(sample(1:3, 1L),
                NULL,
                matrix(stats::runif(nsim * m) < stats::runif(1, 0.3, 0.95), nsim, m),
                array(stats::runif(nsim * m * nlook) < stats::runif(1, 0.3, 0.95),
                      c(nsim, m, nlook)))
  if (!is.null(sel) && inherits(try(ns$.combtest_selected(sel, nsim, names(dat), nlook),
                                    silent = TRUE), "try-error")) {
    sel <- NULL
  }
  test <- tests[i_case %% 4L + 1L]
  al <- switch(sample(1:3, 1L), 1, sample(c(1, 2), m, replace = TRUE),
               round(stats::runif(m, 0.5, 3), 2))
  det <- i_case %% 3L == 0L
  a <- run(combtest_before, dat, b, sel, test, al, det)
  x <- drop_comb(run(combtest_fast, dat, b, sel, test, al, det))
  xb <- drop_comb(run(combtest_blocks, dat, b, sel, test, al, det))
  same <- same + identical(a, x)
  same_blocks <- same_blocks + identical(a, xb)
  same_copy <- same_copy + identical(x, drop_comb(run(combtest_copy, dat, b, sel, test, al, det)))
  by_test[[test]] <- by_test[[test]] + identical(a, x)
  if (!det) {
    diff_any <- diff_any + !identical(a, drop_comb(run(combtest_any, dat, b, sel, test, al,
                                                       det)))
  }
  if (test == "dunnett" && m > 1L) {
    n_first <- n_first + 1L
    diff_first <- diff_first + !identical(a, drop_comb(run(combtest_first, dat, b, sel, test,
                                                           al, det)))
  }
  if (!found_ulp && det) {
    p <- x$intersections$p
    k <- which(!is.na(p) & p > 0 & p < 1)
    if (length(k) > 0L) {
      x1 <- x
      x1$intersections$p[k[1L]] <- p[k[1L]] * (1 + .Machine$double.eps)
      found_ulp <- !identical(a, x1)
    }
  }
}
say("Random cases: %d; identical results: %d (bonferroni %d, simes %d, sidak %d, dunnett %d)",
    n_case, same, by_test[["bonferroni"]], by_test[["simes"]], by_test[["sidak"]],
    by_test[["dunnett"]])
say("  with small blocks of trials: identical in %d of %d", same_blocks, n_case)
say("Self-checks:")
say("  the unchanged copy of R/combtest_fast.R gives the results of the package in %d of %d cases",
    same_copy, n_case)
say("  a change of one unit in the last place is found: %s", found_ulp)
say("  changed copy 1 (skipped when any hypothesis can no longer be rejected) differs in %d cases",
    diff_any)
say("  changed copy 2 (threshold of the first selected hypothesis) differs in %d of %d cases",
    diff_first, n_first)
ok_values <- ok_md5 && same == n_case && same_blocks == n_case && same_copy == n_case &&
  found_ulp && diff_any > 0L && diff_first > 0L

# The calls (c) and (d) of tools/timings/time_adapt_combtest.R
set.seed(1)
nsim_c <- 10000L
ev <- c(150, 300)
make_h <- function(delta) {
  z1 <- stats::rnorm(nsim_c, delta * sqrt(ev[1]) / 2)
  z2 <- (sqrt(ev[1]) * z1 + sqrt(ev[2] - ev[1]) *
           stats::rnorm(nsim_c, delta * sqrt(ev[2] - ev[1]) / 2)) / sqrt(ev[2])
  data.frame(sim = rep(seq_len(nsim_c), each = 2L), look = rep(1:2, nsim_c),
             logrank.z = -as.vector(rbind(z1, z2)), n.event = rep(ev, nsim_c))
}
dat_c <- list(H1 = make_h(0), H2 = make_h(0.15), H3 = make_h(0.3))
z_look1 <- vapply(dat_c, function(x) -x$logrank.z[x$look == 1L], numeric(nsim_c))
keep_c <- matrix(FALSE, nsim_c, 3L, dimnames = list(NULL, names(dat_c)))
keep_c[cbind(seq_len(nsim_c), max.col(z_look1, ties.method = "first"))] <- TRUE
b_c <- gsbound_fast(c(0.5, 1))
dat_d <- list(H1 = make_h(0), H2 = make_h(0.075), H3 = make_h(0.15), H4 = make_h(0.225),
              H5 = make_h(0.3))
z_look1_d <- vapply(dat_d, function(x) -x$logrank.z[x$look == 1L], numeric(nsim_c))
keep_d <- matrix(FALSE, nsim_c, 5L, dimnames = list(NULL, names(dat_d)))
keep_d[cbind(seq_len(nsim_c), max.col(z_look1_d, ties.method = "first"))] <- TRUE
calls <- list(
  "(c) 3 hypotheses" = list(dat_c, keep_c),
  "(d) 5 hypotheses" = list(dat_d, keep_d),
  "(d) 5 hypotheses, no selection" = list(dat_d, NULL))
say("")
say("Calls of the timings with Dunnett intersections (10000 trials, 2 looks):")
same_t <- logical(0)
reps <- 3L
for (nm in names(calls)) {
  dd <- calls[[nm]][[1L]]
  kk <- calls[[nm]][[2L]]
  for (det in c(FALSE, TRUE)) {
    a <- combtest_before(dd, bounds = b_c, selected = kk, intersection = "dunnett", details = det)
    x <- drop_comb(combtest_fast(dd, bounds = b_c, selected = kk, intersection = "dunnett",
                                 details = det))
    same_t <- c(same_t, identical(a, x))
    say("  %s, details = %s: identical results %s", nm, det, identical(a, x))
  }
  t_before <- numeric(0)
  t_after <- numeric(0)
  for (i in seq_len(reps)) {
    t_before <- c(t_before, system.time(
      combtest_before(dd, bounds = b_c, selected = kk, intersection = "dunnett"))[["elapsed"]])
    t_after <- c(t_after, system.time(
      combtest_fast(dd, bounds = b_c, selected = kk, intersection = "dunnett"))[["elapsed"]])
  }
  say("    elapsed seconds of %d alternate runs (details = FALSE):", reps)
  say("      before: median %.2f, min %.2f, max %.2f", stats::median(t_before), min(t_before),
      max(t_before))
  say("      after:  median %.2f, min %.2f, max %.2f", stats::median(t_after), min(t_after),
      max(t_after))
  say("      ratio of the medians: %.1f", stats::median(t_before) / stats::median(t_after))
}
ok <- ok_values && all(same_t)
say("")
say("Elapsed time of this check: %.1f minutes",
    as.numeric(difftime(Sys.time(), t_start, units = "mins")))
say("RESULT: %s", if (ok) "PASS" else "FAIL")
writeLines(lines, out_path)
message(paste(lines, collapse = "\n"))
