# End-to-end comparison of FastSurvival, lrstat, rpact, simtrial, and
# TrialSimulator on the same two-arm group-sequential design (log-rank test,
# two event-driven looks), for the article on FastSurvival for the Journal of
# Statistical Software. The design and the parts for FastSurvival, simtrial,
# and TrialSimulator are those of tools/paper/data/bench_gsd.R (The R
# Journal); the parts for lrstat::lrsim() and rpact::getSimulationSurvival()
# are added.
#
# For each package the script records the operating characteristics (power,
# mean Z statistic and calendar time at each look) and the elapsed time, and
# writes them to tools/jss/output/bench_gsd.csv. The operating characteristics
# should agree within Monte Carlo error; the elapsed time per simulated trial
# is the benchmark. The column distinct_trials counts the distinct calendar
# times of the final look, to confirm that the simulated trials are distinct.
# The time per simulated trial is the median over n_runs runs of the whole
# study for FastSurvival, lrstat, and rpact, which simulate all trials in one
# call, and over batches of batch_size trials for simtrial and TrialSimulator.
# Every package runs with one thread; lrstat is also run with the default
# number of threads of RcppParallel (column threads). lrsim(nthreads = 1)
# sets the number of threads of RcppParallel for the rest of the R session,
# and nthreads = 0 does not reset it, so the setting is removed before the
# runs with the default. The column cpu_per_elapsed, the CPU time of all
# threads divided by the elapsed time over the timed runs, shows the number
# of threads at work: about 1 with one thread. The script stops if it is
# above 1.2 for a run with one thread or below 1.5 for the default threads.
#
# lrstat and rpact stop a simulated trial at the first look at which it
# crosses their own efficacy bound. The first look is therefore given no
# efficacy bound (a critical value of 8 in lrsim() and typeOfDesign =
# "noEarlyEfficacy" in rpact), so that the statistics of both looks are
# available for every trial, and the power of every package is computed with
# the bounds of gsDesign by reject_gs().
#
# Run from the package root (FastSurvival.Rproj) after installing FastSurvival
# 2.1.0 from CRAN (checked by machine_info.R):
#   source("tools/jss/data/bench_gsd.R")
# or from the article folder with source("scripts/bench_gsd.R").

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

# ---- Design ---------------------------------------------------------------
n_arm      <- 300                       # per arm
acc_dur    <- 12                        # months
acc_rate   <- 2 * n_arm / acc_dur       # subjects per month
med_ctrl   <- 12
hr         <- 0.75
drop_haz   <- 0.001                     # per month
looks      <- c(200, 350)               # cumulative events
alpha      <- 0.025

bnd <- gsDesign::gsDesign(k = 2, test.type = 1, alpha = alpha,
                          timing = looks / max(looks),
                          sfu = gsDesign::sfLDOF)$upper$bound

# Sequential rejection with efficacy bounds on the benefit-positive Z scale.
reject_gs <- function(zmat, bound) {
  rej <- rep(FALSE, nrow(zmat))
  for (k in seq_len(ncol(zmat))) rej <- rej | (zmat[, k] >= bound[k])
  rej
}

# One row of operating characteristics: the power and the mean Z statistic and
# calendar time of each look, each with its Monte Carlo standard error, and the
# timing. per_trial holds the time per simulated trial of each timed run or
# batch, whose median is the benchmark; elapsed and cpu are the total timed
# seconds and the CPU seconds of all threads in them; threads is the number of
# threads used.
mean_se <- function(x) sd(x) / sqrt(length(x))
cpu_of <- function(s) s[["user.self"]] + s[["sys.self"]]
oc_row <- function(package, z, cut1, cut2, per_trial, elapsed, cpu,
                   threads = 1L) {
  rej <- reject_gs(z, bnd)
  power <- mean(rej)
  data.frame(
    package = package, threads = threads, nsim = nrow(z),
    power = power, power_se = sqrt(power * (1 - power) / length(rej)),
    mean_z_look1 = mean(z[, 1]), mean_z_look1_se = mean_se(z[, 1]),
    mean_z_look2 = mean(z[, 2]), mean_z_look2_se = mean_se(z[, 2]),
    cutoff_look1 = mean(cut1), cutoff_look1_se = mean_se(cut1),
    cutoff_look2 = mean(cut2), cutoff_look2_se = mean_se(cut2),
    elapsed = elapsed, sec_per_trial = median(per_trial),
    sec_per_trial_min = min(per_trial), sec_per_trial_max = max(per_trial),
    timing_units = length(per_trial), cpu_per_elapsed = cpu / elapsed,
    distinct_trials = length(unique(round(cut2, 8)))
  )
}

nsim_fast     <- paper_n(10000, 500)
nsim_simtrial <- paper_n(5000, 100)
nsim_ts       <- paper_n(5000, 100)
nsim_lrstat   <- paper_n(10000, 500)
nsim_rpact    <- paper_n(10000, 500)
# Timing: the whole studies of FastSurvival, lrstat, and rpact are run n_runs
# times, and simtrial and TrialSimulator are timed in batches of batch_size
# trials.
n_runs     <- paper_n(5, 2)
batch_size <- paper_n(1000, 50)
stopifnot(nsim_simtrial %% batch_size == 0, nsim_ts %% batch_size == 0)

results <- list()

# ---- FastSurvival -----------------------------------------------------------
# Every run simulates the same trials (seed = 1); only the time differs.
t_fast <- c_fast <- numeric(n_runs)
for (r in seq_len(n_runs)) {
  s <- system.time({
    df <- simdata_fast(nsim = nsim_fast, n = c(n_arm, n_arm),
                       a.time = c(0, acc_dur), a.rate = acc_rate,
                       e.median = list(med_ctrl, med_ctrl / hr),
                       d.hazard = drop_haz, seed = 1)
    res <- analysis_fast(df, control = 1, event.looks = looks, side = 1)
  })
  t_fast[r] <- s[["elapsed"]]
  c_fast[r] <- cpu_of(s)
}
# logrank.z is negative for benefit; flip to the benefit-positive scale.
z_fast <- -matrix(res$logrank.z, ncol = length(looks), byrow = TRUE)
results$FastSurvival <- oc_row("FastSurvival", z_fast,
                               res$cutoff[res$look == 1],
                               res$cutoff[res$look == 2],
                               t_fast / nsim_fast, sum(t_fast), sum(c_fast))

# ---- lrstat -----------------------------------------------------------------
# lrsim() enrolls the subjects by a Poisson process with the given intensity
# until n subjects are enrolled and analyzes at the planned total numbers of
# events. Every run simulates the same trials (seed = 1).
if (requireNamespace("lrstat", quietly = TRUE)) {
  run_lrsim <- function(nthreads) {
    lrstat::lrsim(
      kMax = length(looks), informationRates = looks / max(looks),
      criticalValues = c(8, bnd[2]),
      accrualTime = 0, accrualIntensity = acc_rate,
      lambda1 = log(2) / med_ctrl * hr, lambda2 = log(2) / med_ctrl,
      gamma1 = drop_haz, gamma2 = drop_haz,
      n = 2 * n_arm, plannedEvents = looks,
      maxNumberOfIterations = nsim_lrstat, seed = 1, nthreads = nthreads)
  }
  lr_row <- function(label, nthreads, threads) {
    t_lr <- c_lr <- numeric(n_runs)
    for (r in seq_len(n_runs)) {
      s <- system.time(sim <- run_lrsim(nthreads))
      t_lr[r] <- s[["elapsed"]]
      c_lr[r] <- cpu_of(s)
    }
    sdat <- as.data.frame(sim$sumdata)
    sdat <- sdat[order(sdat$iterationNumber, sdat$stageNumber), ]
    stopifnot(nrow(sdat) == length(looks) * nsim_lrstat,
              !any(as.logical(sdat$eventsNotAchieved)))
    z <- matrix(sdat$logRankStatistic, ncol = length(looks), byrow = TRUE)
    # Put the statistic on the benefit-positive scale.
    if (mean(z[, 2]) < 0) z <- -z
    oc_row(label, z, sdat$analysisTime[sdat$stageNumber == 1],
           sdat$analysisTime[sdat$stageNumber == 2], t_lr / nsim_lrstat,
           sum(t_lr), sum(c_lr), threads)
  }
  results$lrstat <- lr_row("lrstat", 1, 1L)
  # nthreads = 0 uses the default number of threads of RcppParallel, after the
  # setting made by the runs with one thread is removed (lrstat imports
  # RcppParallel, so that it is installed).
  RcppParallel::setThreadOptions(numThreads = "auto")
  stopifnot(!nzchar(Sys.getenv("RCPP_PARALLEL_NUM_THREADS")))
  n_default <- as.integer(RcppParallel::defaultNumThreads())
  results$lrstat_default <- lr_row("lrstat (default threads)", 0, n_default)
}

# ---- rpact ------------------------------------------------------------------
# getSimulationSurvival() enrolls the subjects with the given absolute accrual
# intensity and analyzes at the planned total numbers of events. The dropout
# is the probability of dropout by dropoutTime, 1 - exp(-12 * drop_haz) for an
# exponential dropout with hazard drop_haz. directionUpper = FALSE is the
# direction of a hazard ratio below one. Every run simulates the same trials
# (seed = 1).
if (requireNamespace("rpact", quietly = TRUE)) {
  rp_design <- rpact::getDesignGroupSequential(
    kMax = length(looks), alpha = alpha, sided = 1,
    informationRates = looks / max(looks), typeOfDesign = "noEarlyEfficacy")
  t_rp <- c_rp <- numeric(n_runs)
  for (r in seq_len(n_runs)) {
    s <- system.time(
      rp_sim <- rpact::getSimulationSurvival(
        design = rp_design, directionUpper = FALSE,
        lambda1 = log(2) / med_ctrl * hr, lambda2 = log(2) / med_ctrl,
        accrualTime = c(0, acc_dur), accrualIntensity = acc_rate,
        accrualIntensityType = "absolute",
        dropoutRate1 = 1 - exp(-12 * drop_haz),
        dropoutRate2 = 1 - exp(-12 * drop_haz), dropoutTime = 12,
        plannedEvents = looks, maxNumberOfIterations = nsim_rpact,
        seed = 1, longTimeSimulationAllowed = TRUE)
    )
    t_rp[r] <- s[["elapsed"]]
    c_rp[r] <- cpu_of(s)
  }
  rp <- as.data.frame(rpact::getData(rp_sim))
  rp <- rp[order(rp$iterationNumber, rp$stageNumber), ]
  stopifnot(nrow(rp) == length(looks) * nsim_rpact)
  z_rp <- matrix(rp$logRankStatistic, ncol = length(looks), byrow = TRUE)
  # Put the statistic on the benefit-positive scale.
  if (mean(z_rp[, 2]) < 0) z_rp <- -z_rp
  results$rpact <- oc_row("rpact", z_rp,
                          rp$analysisTime[rp$stageNumber == 1],
                          rp$analysisTime[rp$stageNumber == 2],
                          t_rp / nsim_rpact, sum(t_rp), sum(c_rp))
}

# ---- simtrial ---------------------------------------------------------------
if (requireNamespace("simtrial", quietly = TRUE)) {
  # Run simtrial sequentially and with one thread of data.table, which it
  # imports, as the other packages, and reproducibly.
  if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
  data.table::setDTthreads(1)
  # Batch b is simulated after set.seed(b), and its trials are numbered after
  # those of the earlier batches.
  n_bt <- nsim_simtrial / batch_size
  t_st <- c_st <- numeric(n_bt)
  st_b <- vector("list", n_bt)
  for (b in seq_len(n_bt)) {
    set.seed(b)
    s <- system.time({
      st_b[[b]] <- simtrial::sim_gs_n(
        n_sim = batch_size, sample_size = 2 * n_arm,
        enroll_rate = data.frame(duration = acc_dur, rate = acc_rate),
        fail_rate = data.frame(stratum = "All", duration = 1000,
                               fail_rate = log(2) / med_ctrl, hr = hr,
                               dropout_rate = drop_haz),
        test = simtrial::wlr,
        cut = list(ia = simtrial::create_cut(target_event_overall = looks[1]),
                   fa = simtrial::create_cut(target_event_overall = looks[2])),
        weight = simtrial::fh(rho = 0, gamma = 0)
      )
    })
    t_st[b] <- s[["elapsed"]]
    c_st[b] <- cpu_of(s)
    st_b[[b]]$sim_id <- st_b[[b]]$sim_id + (b - 1) * batch_size
  }
  st <- as.data.frame(do.call(rbind, st_b))
  st <- st[order(st$sim_id, st$analysis), ]
  z_st <- matrix(st$z, ncol = length(looks), byrow = TRUE)
  # simtrial reports z = -estimate / se; check that benefit is positive.
  if (mean(z_st[, 2]) < 0) z_st <- -z_st
  results$simtrial <- oc_row("simtrial", z_st,
                             st$cut_date[st$analysis == 1],
                             st$cut_date[st$analysis == 2],
                             t_st / batch_size, sum(t_st), sum(c_st))
}

# ---- TrialSimulator ---------------------------------------------------------
if (requireNamespace("TrialSimulator", quietly = TRUE)) {
  suppressPackageStartupMessages(library(TrialSimulator))
  # trial() has no duration argument since TrialSimulator 1.36.0; a trial ends
  # at its last milestone.
  if (packageVersion("TrialSimulator") < "1.36.0") {
    stop("This script needs TrialSimulator 1.36.0 or later")
  }
  # Each simulated trial is run by its own controller with seed = i, and only
  # the time of controller$run() is counted.
  make_ctl <- function(seed) {
    ctrl <- arm(name = "control")
    ctrl$add_endpoints(endpoint(name = "os", type = "tte", generator = rexp,
                                rate = log(2) / med_ctrl))
    trt <- arm(name = "treatment")
    trt$add_endpoints(endpoint(name = "os", type = "tte", generator = rexp,
                               rate = log(2) / med_ctrl * hr))
    tr <- trial(name = "gsd", n_patients = 2 * n_arm,
                enroller = StaggeredRecruiter,
                accrual_rate = data.frame(end_time = Inf,
                                          piecewise_rate = acc_rate),
                dropout = rexp, rate = drop_haz, seed = seed, silent = TRUE)
    tr$add_arms(sample_ratio = c(1, 1), ctrl, trt)
    act <- function(look) {
      force(look)
      function(trial) {
        d  <- trial$get_locked_data(look)
        lr <- fitLogrank(Surv(os, os_event) ~ arm, placebo = "control",
                         data = d, alternative = "less")
        trial$save(value = lr$z, name = paste0("z_", look))
        invisible(NULL)
      }
    }
    lst <- listener(silent = TRUE)
    lst$add_milestones(
      milestone(name = "ia", when = eventNumber(endpoint = "os", n = looks[1]),
                action = act("ia")),
      milestone(name = "fa", when = eventNumber(endpoint = "os", n = looks[2]),
                action = act("fa"))
    )
    controller(tr, lst)
  }
  t_ts <- c_ts <- numeric(nsim_ts)
  outs <- vector("list", nsim_ts)
  for (i in seq_len(nsim_ts)) {
    ctl <- make_ctl(i)
    s <- system.time(
      ctl$run(n = 1, plot_event = FALSE, silent = TRUE))
    t_ts[i] <- s[["elapsed"]]
    c_ts[i] <- cpu_of(s)
    outs[[i]] <- ctl$get_output()
  }
  # Mean time per trial in consecutive batches of batch_size trials.
  per_ts <- as.numeric(tapply(t_ts, ceiling(seq_len(nsim_ts) / batch_size),
                              mean))
  out <- as.data.frame(dplyr::bind_rows(outs))
  # fitLogrank's z has the sign of the log hazard ratio (negative for benefit).
  z_ts <- -cbind(out$z_ia, out$z_fa)
  results$TrialSimulator <- oc_row("TrialSimulator", z_ts,
                                   out[["milestone_time_<ia>"]],
                                   out[["milestone_time_<fa>"]],
                                   per_ts, sum(t_ts), sum(c_ts))
}

tab <- do.call(rbind, results)
rownames(tab) <- NULL
tab$speedup_vs_FastSurvival <- tab$sec_per_trial / tab$sec_per_trial[1]
# Differences from FastSurvival in units of their combined Monte Carlo standard
# error (0 in the FastSurvival row).
diff_z <- function(est, se) (est - est[1]) / sqrt(se^2 + se[1]^2)
tab$power_diff_z   <- diff_z(tab$power, tab$power_se)
tab$z_look1_diff_z <- diff_z(tab$mean_z_look1, tab$mean_z_look1_se)
tab$z_look2_diff_z <- diff_z(tab$mean_z_look2, tab$mean_z_look2_se)
tab$cutoff1_diff_z <- diff_z(tab$cutoff_look1, tab$cutoff_look1_se)
tab$cutoff2_diff_z <- diff_z(tab$cutoff_look2, tab$cutoff_look2_se)
print(tab)
write.csv(tab, file.path(out_dir, "bench_gsd.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "bench_gsd_sessionInfo.txt"))
# The CPU times must agree with the numbers of threads (see the head). The runs
# of a smoke test are too short for this check.
bad_threads <- tab$package[ifelse(tab$threads == 1, tab$cpu_per_elapsed > 1.2,
                                  tab$cpu_per_elapsed < 1.5)]
if (!paper_smoke && length(bad_threads) > 0L) {
  stop("The CPU time does not agree with the number of threads for: ",
       paste(bad_threads, collapse = ", "), call. = FALSE)
}
