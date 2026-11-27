# Worker of bench_versions.R: times one version of FastSurvival in its own R
# process. Arguments: the library that holds the version, the output CSV file
# and "full" or "smoke". The design and the calls are those of the
# FastSurvival part of bench_gsd.R.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1L]
out_file <- args[2L]
smoke <- identical(args[3L], "smoke")

library(FastSurvival, lib.loc = lib)
version <- as.character(utils::packageVersion("FastSurvival", lib.loc = lib))

n_arm    <- 300                       # per arm
acc_dur  <- 12                        # months
acc_rate <- 2 * n_arm / acc_dur       # subjects per month
med_ctrl <- 12
hr       <- 0.75
drop_haz <- 0.001                     # per month
looks    <- c(200, 350)               # cumulative events
nsim     <- if (smoke) 500L else 10000L
n_runs   <- if (smoke) 2L else 5L

t_gen <- numeric(n_runs)
t_ana <- numeric(n_runs)
for (r in seq_len(n_runs)) {
  t_gen[r] <- system.time({
    df <- simdata_fast(nsim = nsim, n = c(n_arm, n_arm),
                       a.time = c(0, acc_dur), a.rate = acc_rate,
                       e.median = list(med_ctrl, med_ctrl / hr),
                       d.hazard = drop_haz, seed = 1)
  })[["elapsed"]]
  t_ana[r] <- system.time({
    res <- analysis_fast(df, control = 1, event.looks = looks, side = 1)
  })[["elapsed"]]
}
# The same trials are simulated in every run; the mean Z of the final look is
# recorded to confirm that the versions simulate the same design.
z2 <- -res$logrank.z[res$look == 2]
row <- function(step, t) {
  data.frame(version = version, step = step, nsim = nsim, runs = n_runs,
             sec_per_trial_median = stats::median(t) / nsim,
             sec_per_trial_min = min(t) / nsim,
             sec_per_trial_max = max(t) / nsim,
             mean_z_look2 = mean(z2), r_version = R.version.string,
             stringsAsFactors = FALSE)
}
out <- rbind(row("simdata_fast", t_gen), row("analysis_fast", t_ana),
             row("total", t_gen + t_ana))
utils::write.csv(out, out_file, row.names = FALSE)
