# Larger run of the alternative scenario of bench_adapt.R, for the article on
# FastSurvival for the Journal of Statistical Software.
#
# In bench_adapt.csv the largest of the 20 differences between FastSurvival
# and rpact is that of the probability of rejecting H1 (hazard ratio 0.85)
# under the alternative scenario, at about 3 standard errors of the
# difference. This script simulates the alternative scenario again with other
# seeds and 100,000 trials for each package, so that the difference can be
# judged with a standard error about three times smaller.
#
# The design and the FastSurvival code are those of bench_adapt.R: the design
# constants and the functions fs_trials(), bind_trials() and fs_quantities()
# are read from bench_adapt.R and evaluated here, so that both scripts run the
# same code. The call of rpact::getSimulationMultiArmSurvival() is written
# below and checked against the call in bench_adapt.R: all arguments are the
# same except the effect matrix (the alternative scenario only), the number
# of iterations and the seed.
#
# The script does not source machine_info.R, so that machine_info.csv of the
# other scripts is not overwritten. It stops unless FastSurvival 2.1.0 and the
# version of rpact recorded in machine_info.csv are installed.
#
# Output (tools/jss/output/): bench_adapt_large.csv, with the columns of
# bench_adapt.csv, and bench_adapt_large_sessionInfo.txt.
#
# Run from the package root (FastSurvival.Rproj):
#   source("tools/jss/data/bench_adapt_large.R")
# With options(paper.smoke = TRUE) it runs 2,000 trials per package and
# writes to a temporary folder.

library(FastSurvival)
data_dir <- file.path("tools", "jss", "data")
out_dir <- file.path("tools", "jss", "output")
if (!dir.exists(data_dir)) {
  stop("Run the script from the package root.", call. = FALSE)
}
if (packageVersion("FastSurvival") != "2.1.0") {
  stop("FastSurvival 2.1.0 is required.", call. = FALSE)
}
machine <- utils::read.csv(file.path(out_dir, "machine_info.csv"),
                           stringsAsFactors = FALSE)
rpact_version <- machine$value[machine$item == "pkg_rpact"]
if (!requireNamespace("rpact", quietly = TRUE) ||
    as.character(packageVersion("rpact")) != rpact_version) {
  stop("rpact ", rpact_version, " (machine_info.csv) is required.",
       call. = FALSE)
}
smoke <- isTRUE(getOption("paper.smoke"))
if (smoke) {
  out_dir <- file.path(tempdir(), "paper_smoke")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  message("Smoke test: results are written to ", out_dir)
}

# ---- Code of bench_adapt.R ----------------------------------------------------
src <- parse(file.path(data_dir, "bench_adapt.R"), keep.source = FALSE)
lhs <- vapply(src, function(e) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) {
    as.character(e[[2]])
  } else {
    ""
  }
}, character(1))
reused <- c("n_grp", "n_tot", "a_rate", "med0", "d1", "d_inc", "alpha",
            "bounds", "weights", "hyp", "scen", "fs_trials", "bind_trials",
            "fs_quantities")
stopifnot(all(reused %in% lhs), !anyDuplicated(lhs[lhs %in% reused]))
for (e in src[lhs %in% reused]) eval(e, envir = globalenv())

# The rpact call of bench_adapt.R (inside if (has_rpact) {...}).
find_call <- function(x, name) {
  if (is.call(x)) {
    f <- x[[1]]
    if (is.call(f) && identical(f[[1]], as.name("::")) &&
        identical(as.character(f[[3]]), name)) {
      return(x)
    }
    for (y in as.list(x)[-1]) {
      if (!missing(y)) {
        r <- find_call(y, name)
        if (!is.null(r)) return(r)
      }
    }
  }
  NULL
}
ref_call <- NULL
for (e in src) {
  ref_call <- find_call(e, "getSimulationMultiArmSurvival")
  if (!is.null(ref_call)) break
}
stopifnot(!is.null(ref_call))

# ---- Settings of this run -----------------------------------------------------
nsim     <- if (smoke) 2000 else 100000
batch    <- 2000
fs_seed0 <- 500000L      # FastSurvival: seed fs_seed0 + b for batch b
rp_seed  <- 20261220     # rpact
hr_alt   <- scen$alt
stopifnot(nsim %% batch == 0, identical(hr_alt, c(0.85, 0.75, 0.65)))

# ---- FastSurvival -------------------------------------------------------------
t_fs <- system.time({
  parts <- lapply(seq_len(nsim / batch), function(b) {
    fs_trials(batch, hr_alt, seed = fs_seed0 + b)
  })
  fq <- fs_quantities(bind_trials(parts))
})[["elapsed"]]
rm(parts)
invisible(gc())

# ---- rpact --------------------------------------------------------------------
rp_design <- rpact::getDesignInverseNormal(kMax = 2, alpha = alpha,
                                           typeOfDesign = "noEarlyEfficacy",
                                           informationRates = c(0.5, 1))
stopifnot(isTRUE(all.equal(rp_design$criticalValues, bounds,
                           tolerance = 1e-12)))
rp_call <- quote(rpact::getSimulationMultiArmSurvival(
  design = rp_design, simulationType = "patientWise", activeArms = 3,
  typeOfShape = "userDefined", effectMatrix = matrix(hr_alt, nrow = 1),
  piControl = 0.5, eventTime = med0, kappa = 1,
  accrualTime = c(0, n_tot / a_rate), accrualIntensity = a_rate,
  maxNumberOfSubjects = n_tot, intersectionTest = "Dunnett",
  directionUpper = FALSE, typeOfSelection = "best",
  effectMeasure = "testStatistic", successCriterion = "atLeastOne",
  threshold = -Inf, plannedEvents = c(d1, d1 + d_inc),
  allocationRatioPlanned = 1, maxNumberOfIterations = nsim, seed = rp_seed))
# Same arguments as bench_adapt.R, apart from the three that differ by design.
differ <- c("effectMatrix", "maxNumberOfIterations", "seed")
a_ref <- as.list(ref_call)[-1]
a_new <- as.list(rp_call)[-1]
stopifnot(setequal(names(a_ref), names(a_new)))
same <- setdiff(names(a_ref), differ)
stopifnot(identical(lapply(a_ref[same], deparse), lapply(a_new[same], deparse)))

t_rp <- system.time(sim <- eval(rp_call))[["elapsed"]]
it <- sim$iterations[, 1]
rp_value <- as.numeric(c(
  sim$selectedArms[2, 1, ], colSums(sim$rejectedArmsPerStage[, 1, , drop = FALSE]),
  sim$rejectAtLeastOne[1], sim$futilityPerStage[1, 1],
  sum(sim$eventsNotAchieved[, 1], na.rm = TRUE),
  sim$analysisTime[1, 1] - 0.5 / a_rate, sim$analysisTime[2, 1] - 0.5 / a_rate,
  sim$numberOfSubjects[1, 1]))
rp_n <- c(rep(nsim, 9), it[1], it[2], it[1])

# ---- Output (columns of bench_adapt.csv) --------------------------------------
prop <- fq$type == "proportion"
fs_se <- fq$sd / sqrt(fq$n)
fs_se[prop] <- sqrt(fq$value[prop] * (1 - fq$value[prop]) / fq$n[prop])
pbar <- (fq$value * fq$n + rp_value * rp_n) / (fq$n + rp_n)
se_diff <- fq$sd * sqrt(1 / fq$n + 1 / rp_n)
se_diff[prop] <- sqrt(pbar[prop] * (1 - pbar[prop]) *
                        (1 / fq$n[prop] + 1 / rp_n[prop]))
diff <- fq$value - rp_value
rp_se <- rep(NA_real_, length(rp_value))
rp_se[prop] <- sqrt(rp_value[prop] * (1 - rp_value[prop]) / rp_n[prop])
tab <- data.frame(scenario = "alt", quantity = fq$quantity, type = fq$type,
                  fastsurvival = fq$value, fastsurvival_se = fs_se,
                  fastsurvival_n = fq$n, rpact = rp_value, rpact_se = rp_se,
                  rpact_n = rp_n,
                  z = ifelse(se_diff > 0, diff / se_diff,
                             ifelse(abs(diff) < 1e-12, 0, NA_real_)),
                  note = ifelse(grepl("analysis time", fq$quantity),
                                "rpact less 0.5 / rate", ""),
                  stringsAsFactors = FALSE)
utils::write.csv(tab, file.path(out_dir, "bench_adapt_large.csv"),
                 row.names = FALSE)
writeLines(c(sprintf("FastSurvival seeds %d to %d in batches of %d; rpact seed %d",
                     fs_seed0 + 1L, fs_seed0 + nsim / batch, batch, rp_seed),
             sprintf("Elapsed seconds: FastSurvival %.1f, rpact %.1f", t_fs, t_rp),
             "", utils::capture.output(sessionInfo())),
           file.path(out_dir, "bench_adapt_large_sessionInfo.txt"))
print(tab[, c("quantity", "fastsurvival", "rpact", "z")], digits = 4)
