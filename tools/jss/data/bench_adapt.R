# Comparison of FastSurvival with rpact on a two-stage design that selects one
# of three arms at the interim analysis, for the article on FastSurvival for
# the Journal of Statistical Software. The design is design A1 of
# inst/validation/validate_adapt.R without an efficacy bound at the interim
# analysis.
#
# Design: three arms and a shared control, 120 patients per group (480 in
# total), allocation 1:1:1:1, 20 patients per month, exponential survival
# with median 12 months in the control, no dropout. The interim analysis is
# at the 100th event of all the groups. The arm with the largest log-rank
# statistic against the control is selected, and the patients enrolled after
# the interim analysis are allocated to the selected arm and the control in
# the planned ratio, so that the total sample size is kept. The final
# analysis is at the event of the selected arm and the control that adds 100
# to their events at the interim analysis. The hypotheses of the three arms
# are tested by the closed combination test with the Dunnett intersection
# test and the inverse normal combination of the stage-wise p-values with
# the weights sqrt(0.5) and sqrt(0.5), at the one-sided level 0.025. The
# interim analysis has no efficacy bound (rpact: typeOfDesign =
# "noEarlyEfficacy"; FastSurvival: the bounds Inf and qnorm(0.975)), so that
# the hypotheses are tested only at the final analysis and the decisions of
# both packages follow the same rule. Two scenarios: the hazard ratios 1, 1, 1
# of the arms against the control (global null hypothesis) and 0.85, 0.75,
# 0.65.
#
# FastSurvival: simdata_fast(adaptable = TRUE), cutoff_fast(), pairwise_fast(),
# adapt_fast(), cutoff_fast(event.subset = ), pairwise_fast(), and
# combtest_fast(selected = , intersection = "dunnett"), as in
# inst/validation/validate_adapt.R. rpact:
# getSimulationMultiArmSurvival(simulationType = "patientWise") with
# typeOfSelection = "best" and effectMeasure = "testStatistic".
#
# For each package and scenario the script records the probabilities of
# selecting each arm, of rejecting each hypothesis and at least one, and the
# mean calendar time of each analysis and mean number of patients enrolled
# by the interim analysis, with their Monte Carlo standard errors, and writes
# them to bench_adapt.csv; z is the difference FastSurvival - rpact over the
# standard error of the difference (for a proportion from the pooled
# proportion; for a mean from the standard deviation of FastSurvival, as rpact
# reports only means). rpact enrolls patient i at time i / rate, and
# FastSurvival enrolls patient k (from 0) at (k + u) / rate with u uniform, on
# average 0.5 / rate earlier; the analysis times of rpact are therefore given
# less 0.5 / rate (column note). The numbers of events of each group are not
# compared: rpact allocates the patients in a cyclic order and FastSurvival
# in a random order of fixed group sizes, which changes the mean number of
# events of a group by up to about 0.25 (E8 of inst/validation/explained.csv).
#
# The time per simulated trial (bench_adapt_time.csv) is the median over
# n_runs runs of n_time trials of each scenario (seed = 1 in every run, so
# that only the time differs), divided by 2 * n_time. Both packages run with
# one thread.
#
# Run from the package root (FastSurvival.Rproj) after installing FastSurvival
# 2.1.0 from CRAN (checked by machine_info.R) and rpact:
#   source("tools/jss/data/bench_adapt.R")
# or from the article folder with source("scripts/bench_adapt.R").

library(FastSurvival)
# The scripts are in tools/jss/data of the package or in scripts of the
# article folder; machine_info.R sets the output folder paper_out_dir.
paper_script_dir <- if (dir.exists(file.path("tools", "jss", "data"))) {
  file.path("tools", "jss", "data")
} else if (file.exists(file.path("scripts", "machine_info.R"))) {
  "scripts"
} else {
  stop("Run the script from the package root or from the article folder.",
       call. = FALSE)
}
source(file.path(paper_script_dir, "machine_info.R"))

out_dir <- paper_out_dir
has_rpact <- requireNamespace("rpact", quietly = TRUE)
if (!has_rpact) message("rpact is not installed: only FastSurvival is run.")

# ---- Design ---------------------------------------------------------------
n_grp   <- 120                     # patients per group
n_tot   <- 4 * n_grp
a_rate  <- 20                      # patients per month
med0    <- 12                      # median of the control (months)
d1      <- 100                     # events of all groups at the interim analysis
d_inc   <- 100                     # events of the selected arm and the control added
alpha   <- 0.025
bounds  <- c(Inf, stats::qnorm(1 - alpha))
weights <- sqrt(c(0.5, 0.5))
hyp     <- c("H1", "H2", "H3")
scen    <- list(null = c(1, 1, 1), alt = c(0.85, 0.75, 0.65))

n_oc    <- paper_n(10000, 200)     # trials per scenario for the operating characteristics
batch   <- paper_n(2000, 100)      # trials per call of FastSurvival
n_time  <- paper_n(1000, 50)       # trials per scenario in each timed run
n_runs  <- paper_n(5, 2)
stopifnot(n_oc %% batch == 0)

# ---- FastSurvival -----------------------------------------------------------
# One call for nsim trials of the hazard ratios hr: per-trial selection,
# rejections, analysis times and patients enrolled by the interim analysis.
fs_trials <- function(nsim, hr, seed) {
  d <- simdata_fast(nsim = nsim, n = rep(n_grp, 4), a.time = c(0, n_tot / a_rate),
                    a.rate = a_rate, e.median = as.list(med0 / c(1, hr)), seed = seed,
                    adaptable = TRUE)
  sims <- sort(unique(d$sim))
  cut1 <- cutoff_fast(d, event.looks = d1)
  r1 <- pairwise_fast(d, control = 1, cutoff.looks = cut1)
  row1 <- match(r1$sim, sims)
  z1 <- matrix(NA_real_, nsim, 3)
  e1 <- matrix(NA_real_, nsim, 3)
  z1[cbind(row1, r1$arm - 1L)] <- -r1$logrank.z
  e1[cbind(row1, r1$arm - 1L)] <- r1$n.event
  best <- max.col(z1, ties.method = "first")
  keep <- matrix(FALSE, nsim, 3, dimnames = list(NULL, hyp))
  keep[cbind(seq_len(nsim), best)] <- TRUE
  a <- adapt_fast(d, cutoff = cut1, arms = cbind(TRUE, keep), n = n_tot)
  # Final analysis: 100 more events of the selected arm and the control.
  target <- e1[cbind(seq_len(nsim), best)] + d_inc
  sub <- a$group == 1 | a$group == (best + 1L)[match(a$sim, sims)]
  cut2 <- cutoff_fast(a, event.looks = matrix(target, ncol = 1), event.subset = sub)
  r <- pairwise_fast(a, control = 1, cutoff.looks = cbind(cut1, cut2))
  dat <- lapply(2:4, function(g) r[r$arm == g, ])
  names(dat) <- hyp
  ct <- combtest_fast(dat, bounds = bounds, weights = weights, selected = keep,
                      intersection = "dunnett", alloc = 1)
  dec <- ct$decisions
  rej <- matrix(dec$rejected[order(match(dec$hypothesis, hyp), dec$sim)], ncol = 3)
  enr1 <- tabulate(match(a$sim, sims)[a$accrual_time <= cut1[match(a$sim, sims), 1]],
                   nbins = nsim)
  list(keep = keep, rej = rej, t1 = cut1[, 1], t2 = cut2[, 1], enr1 = enr1)
}

bind_trials <- function(parts) {
  out <- list()
  for (nm in names(parts[[1]])) {
    x <- lapply(parts, `[[`, nm)
    out[[nm]] <- if (is.matrix(x[[1]])) do.call(rbind, x) else unlist(x)
  }
  out
}

# Probabilities and means of one scenario from the per-trial results.
fs_quantities <- function(tr) {
  go2 <- !is.na(tr$t2)
  prop <- c(colMeans(tr$keep), colMeans(tr$rej), mean(rowSums(tr$rej) > 0), 0,
            mean(!go2))
  vals <- list(tr$t1, tr$t2[go2], tr$enr1)
  data.frame(
    quantity = c(paste("selected", hyp), paste("reject", hyp), "reject at least one",
                 "futility stop at look 1", "final analysis not reached",
                 "analysis time 1", "analysis time 2", "enrolled at look 1"),
    type = rep(c("proportion", "mean"), c(length(prop), length(vals))),
    value = c(prop, vapply(vals, mean, numeric(1))),
    n = c(rep(length(go2), length(prop)), vapply(vals, length, numeric(1))),
    sd = c(rep(NA_real_, length(prop)), vapply(vals, stats::sd, numeric(1))),
    stringsAsFactors = FALSE)
}

fs_oc <- lapply(seq_along(scen), function(s) {
  parts <- lapply(seq_len(n_oc / batch), function(b) {
    fs_trials(batch, scen[[s]], seed = 1000L * s + b)
  })
  fs_quantities(bind_trials(parts))
})
names(fs_oc) <- names(scen)

t_fs <- numeric(n_runs)
for (r in seq_len(n_runs)) {
  t_fs[r] <- system.time({
    for (s in seq_along(scen)) fs_trials(n_time, scen[[s]], seed = 1)
  })[["elapsed"]]
}

# ---- rpact ------------------------------------------------------------------
# One call simulates both scenarios (rows of effectMatrix).
if (has_rpact) {
  rp_design <- rpact::getDesignInverseNormal(kMax = 2, alpha = alpha,
                                             typeOfDesign = "noEarlyEfficacy",
                                             informationRates = c(0.5, 1))
  stopifnot(isTRUE(all.equal(rp_design$criticalValues, bounds, tolerance = 1e-12)))
  run_rpact <- function(nsim) {
    rpact::getSimulationMultiArmSurvival(
      design = rp_design, simulationType = "patientWise", activeArms = 3,
      typeOfShape = "userDefined", effectMatrix = unname(do.call(rbind, scen)),
      piControl = 0.5, eventTime = med0, kappa = 1,
      accrualTime = c(0, n_tot / a_rate), accrualIntensity = a_rate,
      maxNumberOfSubjects = n_tot, intersectionTest = "Dunnett", directionUpper = FALSE,
      typeOfSelection = "best", effectMeasure = "testStatistic",
      successCriterion = "atLeastOne", threshold = -Inf,
      plannedEvents = c(d1, d1 + d_inc), allocationRatioPlanned = 1,
      maxNumberOfIterations = nsim, seed = 1)
  }
  sim <- run_rpact(n_oc)
  rp_oc <- lapply(seq_along(scen), function(s) {
    it <- sim$iterations[, s]
    value <- c(sim$selectedArms[2, s, ], colSums(sim$rejectedArmsPerStage[, s, , drop = FALSE]),
               sim$rejectAtLeastOne[s], sim$futilityPerStage[1, s],
               sum(sim$eventsNotAchieved[, s], na.rm = TRUE),
               sim$analysisTime[1, s] - 0.5 / a_rate, sim$analysisTime[2, s] - 0.5 / a_rate,
               sim$numberOfSubjects[1, s])
    list(value = as.numeric(value), n = c(rep(n_oc, 9), it[1], it[2], it[1]))
  })
  t_rp <- numeric(n_runs)
  for (r in seq_len(n_runs)) {
    t_rp[r] <- system.time(run_rpact(n_time))[["elapsed"]]
  }
}

# ---- Output -----------------------------------------------------------------
tab <- do.call(rbind, lapply(seq_along(scen), function(s) {
  fq <- fs_oc[[s]]
  prop <- fq$type == "proportion"
  fs_se <- fq$sd / sqrt(fq$n)
  fs_se[prop] <- sqrt(fq$value[prop] * (1 - fq$value[prop]) / fq$n[prop])
  out <- data.frame(scenario = names(scen)[s], quantity = fq$quantity, type = fq$type,
                    fastsurvival = fq$value, fastsurvival_se = fs_se, fastsurvival_n = fq$n,
                    rpact = NA_real_, rpact_se = NA_real_, rpact_n = NA_real_, z = NA_real_,
                    note = ifelse(grepl("analysis time", fq$quantity),
                                  "rpact less 0.5 / rate", ""),
                    stringsAsFactors = FALSE)
  if (has_rpact) {
    rq <- rp_oc[[s]]
    pbar <- (fq$value * fq$n + rq$value * rq$n) / (fq$n + rq$n)
    se_diff <- fq$sd * sqrt(1 / fq$n + 1 / rq$n)
    se_diff[prop] <- sqrt(pbar[prop] * (1 - pbar[prop]) * (1 / fq$n[prop] + 1 / rq$n[prop]))
    diff <- fq$value - rq$value
    out$rpact <- rq$value
    out$rpact_se[prop] <- sqrt(rq$value[prop] * (1 - rq$value[prop]) / rq$n[prop])
    out$rpact_n <- rq$n
    out$z <- ifelse(se_diff > 0, diff / se_diff, ifelse(abs(diff) < 1e-12, 0, NA_real_))
  }
  out
}))
utils::write.csv(tab, file.path(out_dir, "bench_adapt.csv"), row.names = FALSE)

time_row <- function(package, t) {
  data.frame(package = package, threads = 1L, scenarios = length(scen),
             trials_per_scenario = n_time, runs = length(t), elapsed = sum(t),
             sec_per_trial = stats::median(t) / (length(scen) * n_time),
             sec_per_trial_min = min(t) / (length(scen) * n_time),
             sec_per_trial_max = max(t) / (length(scen) * n_time))
}
times <- time_row("FastSurvival", t_fs)
if (has_rpact) times <- rbind(times, time_row("rpact", t_rp))
utils::write.csv(times, file.path(out_dir, "bench_adapt_time.csv"), row.names = FALSE)
writeLines(utils::capture.output(sessionInfo()),
           file.path(out_dir, "bench_adapt_sessionInfo.txt"))
print(tab[, c("scenario", "quantity", "fastsurvival", "rpact", "z")], digits = 4)
print(times, digits = 4)
