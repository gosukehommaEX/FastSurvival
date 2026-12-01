# Speed of the generation in one enrollment stream, adapt_fast() and
# combtest_fast() (FastSurvival 2.1.0, M4f).
#
# Run from the package root with the package compiled with optimization,
# after devtools::load_all(debug = FALSE) (or with the package installed):
#   source("tools/timings/time_adapt_combtest.R")
# It writes tools/timings/time_adapt_combtest_log.txt: the median, minimum
# and maximum elapsed time of 5 runs, after one run that is not counted.
#
# Measured:
# (a) simdata_fast(), 2000 trials of two groups of 200 patients in the
#     illness-death model (the call of handover21 of the development
#     folder), by the paths of FastSurvival 2.0.0 and with adaptable = TRUE;
# (b) adapt_fast(), 2000 trials of two groups of 200 patients with a single
#     endpoint and adaptable = TRUE, the total sample size raised from 400
#     to 600 at the cutoff of the 150th event (cutoff_fast() is not timed);
# (c) combtest_fast(), 10000 trials, three hypotheses, two looks, the
#     hypothesis with the largest statistic at look 1 selected, the bounds of
#     gsbound_fast(c(0.5, 1)), each intersection test;
# (d) as (c) with five hypotheses and Dunnett intersections (the number of
#     intersections of two or more hypotheses grows as 2^m - 1 - m).

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
out_dir <- file.path("tools", "timings")
log_path <- file.path(out_dir, "time_adapt_combtest_log.txt")
reps <- 5L
time_it <- function(f) {
  f()
  t <- vapply(seq_len(reps), function(i) system.time(f())[["elapsed"]], numeric(1))
  c(median = stats::median(t), min = min(t), max = max(t))
}
res <- list()

# (a) Generation
args_a <- list(nsim = 2000, n = c(200, 200), a.time = c(0, 16), a.rate = 25,
               h01.median = list(7, 10), h02.median = list(70, 85), d.hazard = 0.005,
               seed = 1)
res[["(a) simdata_fast(), paths of 2.0.0"]] <- time_it(function() do.call(simdata_fast, args_a))
res[["(a) simdata_fast(), adaptable = TRUE"]] <- time_it(function() {
  do.call(simdata_fast, c(args_a, list(adaptable = TRUE)))
})

# (b) Change at the cutoff
d_b <- simdata_fast(nsim = 2000, n = c(200, 200), a.time = c(0, 16), a.rate = 25,
                    e.median = list(12, 15), seed = 1, adaptable = TRUE)
cut_b <- cutoff_fast(d_b, event.looks = 150)
res[["(b) adapt_fast(), total 400 to 600"]] <- time_it(function() {
  adapt_fast(d_b, cutoff = cut_b, n = 600)
})

# (c) Closed combination test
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
for (test in c("bonferroni", "simes", "sidak", "dunnett")) {
  res[[sprintf("(c) combtest_fast(), %s", test)]] <- time_it(function() {
    combtest_fast(dat_c, bounds = b_c, selected = keep_c, intersection = test)
  })
}

# (d) Closed combination test with five hypotheses and Dunnett intersections
dat_d <- list(H1 = make_h(0), H2 = make_h(0.075), H3 = make_h(0.15), H4 = make_h(0.225),
              H5 = make_h(0.3))
z_look1_d <- vapply(dat_d, function(x) -x$logrank.z[x$look == 1L], numeric(nsim_c))
keep_d <- matrix(FALSE, nsim_c, 5L, dimnames = list(NULL, names(dat_d)))
keep_d[cbind(seq_len(nsim_c), max.col(z_look1_d, ties.method = "first"))] <- TRUE
res[["(d) combtest_fast(), dunnett, 5 hypotheses"]] <- time_it(function() {
  combtest_fast(dat_d, bounds = b_c, selected = keep_d, intersection = "dunnett")
})

dev <- isTRUE(tryCatch(pkgload::is_dev_package("FastSurvival"), error = function(e) FALSE))
lines <- c(
  "Speed of the generation in one enrollment stream, adapt_fast() and combtest_fast()",
  sprintf("Run at: %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
  sprintf("%s; FastSurvival %s (%s); %s", R.version.string,
          as.character(utils::packageVersion("FastSurvival")),
          if (dev) "loaded by pkgload::load_all()" else "installed",
          utils::sessionInfo()$running),
  sprintf("Elapsed seconds of %d runs after one run that is not counted", reps),
  "",
  sprintf("%-42s %8s %8s %8s", "Call", "median", "min", "max"),
  vapply(names(res), function(nm) {
    sprintf("%-42s %8.3f %8.3f %8.3f", nm, res[[nm]][["median"]], res[[nm]][["min"]],
            res[[nm]][["max"]])
  }, character(1), USE.NAMES = FALSE))
writeLines(lines, log_path)
message(paste(lines, collapse = "\n"))
