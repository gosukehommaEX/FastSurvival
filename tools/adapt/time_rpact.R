# Timing of rpact and of the steps of FastSurvival for
# inst/validation/validate_adapt.R (M4e of FastSurvival 2.1.0), and a first
# look at the rules of the rpact simulation that the script reproduces.
#
# Run from the package root after devtools::load_all():
#   source("tools/adapt/time_rpact.R")
# It writes tools/adapt/time_rpact_output.txt. Estimated run time: about 2
# minutes (an estimate; the run reports the times of its parts).
#
# 1. rpact::getSimulationMultiArmSurvival(simulationType = "patientWise")
#    for design A1 of validate_adapt.R: three arms and a control, 120
#    patients per group, 20 patients per month over 24 months, exponential
#    survival with median 12 months in the control (piControl 0.5 at
#    eventTime 12), hazard ratios 1, 1, 1 and 0.85, 0.75, 0.65, 100 events
#    at the interim analysis and 100 more events of the selected arm and the
#    control, selection of the arm with the largest log-rank statistic
#    (effectMeasure = "testStatistic"), successCriterion "atLeastOne", and
#    the inverse normal design of rpact with O'Brien-Fleming type alpha
#    spending at information rates 0.5 and 1. 100 iterations of each effect
#    scenario with the Bonferroni and the Dunnett intersection tests.
#    Reported: the time, the fields of the results, the version of rpact,
#    the body of rpact:::.generateRecruitmentTimes() and its first times,
#    and the first patients of a raw data set (recruitment times and
#    treatment arms, to see the cyclic allocation).
# 2. rpact::getStageResults() and rpact::getClosedCombinationTestResults()
#    for one data set with four arms and three stages (arm 2 dropped after
#    stage 2, arm 4 after stage 1), 20 calls each with Bonferroni and
#    Dunnett, the fields of the results, and combtest_fast(details = TRUE)
#    for the same data next to them.
# 3. The steps of FastSurvival for design A1 with 2000 simulated trials of
#    each effect scenario (simdata_fast(adaptable = TRUE), cutoff_fast(),
#    pairwise_fast(), adapt_fast(), cutoff_fast() with event.subset,
#    pairwise_fast(), combtest_fast(details = TRUE)), with their times, and
#    the probabilities and means under the rules of the rpact simulation next
#    to those of the 100 iterations of 1 (no verdict).

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
stopifnot(exists("combtest_fast", envir = asNamespace("FastSurvival")))
if (!requireNamespace("rpact", quietly = TRUE)) stop("time_rpact.R needs rpact")

out_file <- file.path("tools", "adapt", "time_rpact_output.txt")
cat("", file = out_file)
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", sep = "", file = out_file, append = TRUE)
  message(txt)
}
show <- function(x) {
  txt <- utils::capture.output(print(x))
  cat(txt, sep = "\n", file = out_file, append = TRUE)
}
show_str <- function(x) {
  txt <- utils::capture.output(utils::str(x, give.attr = FALSE))
  cat(txt, sep = "\n", file = out_file, append = TRUE)
}
t_start <- Sys.time()

say("Run at ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " with ", R.version.string)
say("FastSurvival ", as.character(utils::packageVersion("FastSurvival")),
    ", rpact ", as.character(utils::packageVersion("rpact")))

# Design A1
n_arm   <- 120
n_total <- 4 * n_arm
a_rate  <- 20
med0    <- 12
d1      <- 100
d_inc   <- 100
hr_alt  <- c(0.85, 0.75, 0.65)
hyp     <- c("H1", "H2", "H3")
design  <- rpact::getDesignInverseNormal(kMax = 2, alpha = 0.025, typeOfDesign = "asOF",
                                         informationRates = c(0.5, 1))
cv <- design$criticalValues
say("Critical values (asOF, information rates 0.5 and 1): ",
    paste(format(cv, digits = 12), collapse = ", "))
say("design$directionUpper: ",
    format(tryCatch(design$directionUpper, error = function(e) conditionMessage(e))),
    "; design$futilityBounds: ", paste(format(design$futilityBounds), collapse = ", "))

# 1. rpact patientWise
rp_sim <- function(test, iter, raw = 0) {
  rpact::getSimulationMultiArmSurvival(
    design = design, simulationType = "patientWise", activeArms = 3,
    typeOfShape = "userDefined", effectMatrix = unname(rbind(c(1, 1, 1), hr_alt)),
    piControl = 0.5, eventTime = med0, kappa = 1,
    accrualTime = c(0, n_total / a_rate), accrualIntensity = a_rate,
    maxNumberOfSubjects = n_total, intersectionTest = test, directionUpper = FALSE,
    typeOfSelection = "best", effectMeasure = "testStatistic",
    successCriterion = "atLeastOne", threshold = -Inf,
    plannedEvents = c(d1, d1 + d_inc), allocationRatioPlanned = 1,
    maxNumberOfIterations = iter, maxNumberOfRawDatasetsPerStage = raw, seed = 20261201)
}
say("")
say("== 1. rpact::getSimulationMultiArmSurvival(simulationType = \"patientWise\")")
rp <- list()
fields <- c("effectMatrix", "rejectAtLeastOne", "rejectedArmsPerStage", "selectedArms",
            "successPerStage", "futilityPerStage", "analysisTime", "numberOfSubjects",
            "singleEventsPerArmAndStage", "cumulativeEventsPerStage", "iterations",
            "eventsNotAchieved")
for (test in c("Bonferroni", "Dunnett")) {
  tm <- system.time(sim <- rp_sim(test, 100))[["elapsed"]]
  say(sprintf("%s, 2 scenarios x 100 iterations: %.1f s (%.1f ms per iteration)",
              test, tm, 1000 * tm / 200))
  for (fld in fields) {
    say("$", fld, ":")
    show(tryCatch(sim[[fld]], error = function(e) conditionMessage(e)))
  }
  rp[[test]] <- sim
}
rf <- tryCatch(get(".generateRecruitmentTimes", envir = asNamespace("rpact")),
               error = function(e) NULL)
if (is.null(rf)) {
  say("rpact:::.generateRecruitmentTimes was not found")
} else {
  say("rpact:::.generateRecruitmentTimes:")
  show(rf)
  rt <- tryCatch(rf(1, n_total / a_rate, a_rate)$recruit, error = function(e) conditionMessage(e))
  say("Its recruitment times for allocation 1, accrual time 24, intensity 20 (first 12, ",
      "length, last 3):")
  show(utils::head(rt, 12))
  show(length(rt))
  show(utils::tail(rt, 3))
}
simr <- tryCatch(rp_sim("Bonferroni", 2, raw = 1), error = function(e) conditionMessage(e))
rawd <- tryCatch(rpact::getRawData(simr), error = function(e) conditionMessage(e))
say("rpact::getRawData() of 2 iterations with maxNumberOfRawDatasetsPerStage = 1:")
show_str(rawd)
if (is.data.frame(rawd)) {
  first <- rawd[rawd[[1]] == rawd[[1]][1], , drop = FALSE]
  ord <- order(first[["accrualTime"]])
  say("First 16 patients of the first raw data set, by recruitment time:")
  show(utils::head(first[ord, , drop = FALSE], 16))
}

# 2. getClosedCombinationTestResults()
say("")
say("== 2. rpact::getClosedCombinationTestResults() and combtest_fast()")
design3 <- rpact::getDesignInverseNormal(kMax = 3, alpha = 0.025, typeOfDesign = "asOF",
                                          informationRates = c(0.3, 0.6, 1))
ev <- list(c(40, 80, 120), c(38, 77, NA), c(42, 81, 119), c(41, NA, NA))
lr <- list(c(1.2, 1.8, 2.5), c(0.5, 0.9, NA), c(0.2, 1.1, 2.9), c(-0.3, NA, NA))
ds <- tryCatch(rpact::getDataset(
  cumulativeEvents1 = ev[[1]], cumulativeLogRanks1 = lr[[1]],
  cumulativeAllocationRatios1 = c(1, 1, 1),
  cumulativeEvents2 = ev[[2]], cumulativeLogRanks2 = lr[[2]],
  cumulativeAllocationRatios2 = c(1, 1, NA),
  cumulativeEvents3 = ev[[3]], cumulativeLogRanks3 = lr[[3]],
  cumulativeAllocationRatios3 = c(1, 1, 1),
  cumulativeEvents4 = ev[[4]], cumulativeLogRanks4 = lr[[4]],
  cumulativeAllocationRatios4 = c(1, NA, NA)), error = function(e) {
    say("Error in rpact::getDataset(): ", conditionMessage(e))
    NULL
  })
fs_in <- lapply(1:4, function(g) {
  data.frame(sim = 1L, look = 1:3, z = lr[[g]], n.event = ev[[g]])
})
names(fs_in) <- paste0("H", 1:4)
sel3 <- list(c(TRUE, TRUE, TRUE, FALSE), c(TRUE, FALSE, TRUE, FALSE))
w3 <- sqrt(diff(c(0, 0.3, 0.6, 1)))
for (test in c("Bonferroni", "Dunnett")) tryCatch({
  tm_sr <- system.time(for (i in 1:20) {
    sr <- rpact::getStageResults(design3, dataInput = ds, stage = 3, directionUpper = TRUE,
                                 intersectionTest = test)
  })[["elapsed"]]
  tm_ct <- system.time(for (i in 1:20) ct <- rpact::getClosedCombinationTestResults(sr))[["elapsed"]]
  say(sprintf("%s: getStageResults() %.1f ms, getClosedCombinationTestResults() %.1f ms per call",
              test, 50 * tm_sr, 50 * tm_ct))
  for (fld in c("intersectionTest", "testStatistics", "overallTestStatistics",
                "separatePValues")) {
    say("stageResults$", fld, ":")
    show(tryCatch(sr[[fld]], error = function(e) conditionMessage(e)))
  }
  for (fld in c("indices", "separatePValues", "adjustedStageWisePValues",
                "overallAdjustedTestStatistics", "rejectedIntersections", "rejected")) {
    say("closedTest$", fld, ":")
    show(tryCatch(ct[[fld]], error = function(e) conditionMessage(e)))
  }
  wrn <- character(0)
  fs <- withCallingHandlers(
    combtest_fast(fs_in, bounds = design3$criticalValues, weights = w3, selected = sel3,
                  intersection = tolower(test), col = "z", direction = "upper",
                  details = TRUE),
    warning = function(w) {
      wrn <<- c(wrn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  say("combtest_fast() warnings: ", if (length(wrn) == 0L) "none" else paste(wrn, collapse = " | "))
  say("combtest_fast()$intersections:")
  show(fs$intersections)
  say("combtest_fast()$decisions:")
  show(fs$decisions)
}, error = function(e) say("Error in part 2 (", test, "): ", conditionMessage(e)))

# 3. FastSurvival steps for design A1
say("")
say("== 3. FastSurvival for design A1 (2000 simulated trials per effect scenario)")

# Events of each group (columns) by the cutoff of each simulated trial (rows).
group_events <- function(dat, cutv, sims, n_grp) {
  row <- match(dat$sim, sims)
  ok <- dat$event == 1 & !is.na(cutv[row]) & dat$calendar_time <= cutv[row]
  matrix(tabulate(((row - 1L) * n_grp + dat$group)[ok], nbins = length(sims) * n_grp),
         ncol = n_grp, byrow = TRUE)
}

# Decisions under the rules of .performClosedCombinationTestForSimulationMultiArm()
# of rpact: stop at look 1 for success (successCriterion) or for futility
# (every hypothesis is in an intersection whose look-1 statistic is at most
# the futility bound fut), and at the last look reject newly only when the
# global intersection is rejected at that look.
rpact_rules <- function(ct, cv, hyp, keep, success, fut = -6) {
  it <- ct$intersections
  sims <- sort(unique(it$sim))
  nsim <- length(sims)
  inames <- unique(it$intersection)
  memb <- do.call(rbind, lapply(strsplit(inames, ",", fixed = TRUE), function(h) hyp %in% h))
  n_i <- length(inames)
  n_h <- length(hyp)
  glob <- which(rowSums(memb) == n_h)
  z <- array(NA_real_, c(nsim, n_i, 2))
  z[cbind(match(it$sim, sims), match(it$intersection, inames), it$look)] <- it$z
  own <- z >= rep(cv, each = nsim * n_i)
  own[is.na(own)] <- FALSE
  need <- matrix(colSums(memb), nsim, n_h, byrow = TRUE)
  rej1_i <- own[, , 1]
  rej1 <- (rej1_i %*% memb) == need
  fut1_i <- z[, , 1] <= fut
  fut1_i[is.na(fut1_i)] <- FALSE
  fut1 <- (fut1_i %*% memb) > 0
  success1 <- if (success == "atLeastOne") rowSums(rej1) > 0 else rowSums(rej1) == n_h
  futstop1 <- rowSums(fut1) == n_h
  stop1 <- success1 | futstop1
  own2 <- own[, , 2]
  own2[!own2[, glob], ] <- FALSE
  rej2 <- ((own2 | rej1_i) %*% memb) == need
  final <- rej1
  final[!stop1, ] <- (rej2 & keep | rej1)[!stop1, ]
  success2 <- if (success == "atLeastOne") {
    rowSums(rej2) > 0
  } else {
    rowSums(rej2 & keep) == rowSums(keep)
  }
  list(final = final, rej1 = rej1, stop1 = stop1, success1 = success1,
       futstop1 = futstop1 & !success1, success2 = success2 & !stop1)
}

fs_a1 <- function(nsim, hr, seed, tests) {
  tm <- numeric(0)
  tm["simdata_fast"] <- system.time(
    d <- simdata_fast(nsim = nsim, n = rep(n_arm, 4), a.time = c(0, n_total / a_rate),
                      a.rate = a_rate, e.median = as.list(med0 / c(1, hr)), seed = seed,
                      adaptable = TRUE))[["elapsed"]]
  sims <- sort(unique(d$sim))
  tm["cutoff_fast 1"] <- system.time(cut1 <- cutoff_fast(d, event.looks = d1))[["elapsed"]]
  tm["pairwise_fast 1"] <- system.time(
    r1 <- pairwise_fast(d, control = 1, cutoff.looks = cut1))[["elapsed"]]
  row1 <- match(r1$sim, sims)
  z1 <- matrix(NA_real_, nsim, 3)
  e1 <- matrix(NA_real_, nsim, 3)
  z1[cbind(row1, r1$arm - 1L)] <- -r1$logrank.z
  e1[cbind(row1, r1$arm - 1L)] <- r1$n.event
  best <- max.col(z1, ties.method = "first")
  keep <- matrix(FALSE, nsim, 3, dimnames = list(NULL, hyp))
  keep[cbind(seq_len(nsim), best)] <- TRUE
  tm["adapt_fast"] <- system.time(
    a <- adapt_fast(d, cutoff = cut1, arms = cbind(TRUE, keep), n = n_total))[["elapsed"]]
  target <- e1[cbind(seq_len(nsim), best)] + d_inc
  sub <- a$group == 1 | a$group == (best + 1L)[match(a$sim, sims)]
  tm["cutoff_fast 2"] <- system.time(
    cut2 <- cutoff_fast(a, event.looks = matrix(target, ncol = 1),
                        event.subset = sub))[["elapsed"]]
  cut <- cbind(cut1, cut2)
  tm["pairwise_fast 2"] <- system.time(
    r <- pairwise_fast(a, control = 1, cutoff.looks = cut))[["elapsed"]]
  dat <- lapply(2:4, function(g) r[r$arm == g, ])
  names(dat) <- hyp
  res <- list()
  for (test in tests) {
    tm[paste("combtest_fast", test)] <- system.time(
      ct <- combtest_fast(dat, bounds = cv, weights = sqrt(c(0.5, 0.5)), selected = keep,
                          intersection = tolower(test), details = TRUE))[["elapsed"]]
    ru <- rpact_rules(ct, cv, hyp, keep, "atLeastOne")
    std <- matrix(ct$decisions$rejected[order(match(ct$decisions$hypothesis, hyp),
                                              ct$decisions$sim)], nsim, 3)
    res[[test]] <- list(ru = ru, std = std)
  }
  ev1 <- group_events(a, cut[, 1], sims, 4)
  ev2 <- group_events(a, cut[, 2], sims, 4)
  enr <- sapply(1:2, function(k) {
    tabulate(match(a$sim, sims)[a$accrual_time <= cut[match(a$sim, sims), k]], nbins = nsim)
  })
  list(tm = tm, res = res, keep = keep, cut = cut, ev1 = ev1, ev2 = ev2, enr = enr,
       n_rows = nrow(a), stage_tab = table(a$stage, a$group))
}

for (sc in 1:2) {
  hr <- if (sc == 1) c(1, 1, 1) else hr_alt
  f <- fs_a1(2000, hr, 20261202 + sc, c("Bonferroni", "Dunnett"))
  say(sprintf("Scenario %d (hazard ratios %s): rows of the adapted data %d", sc,
              paste(hr, collapse = ", "), f$n_rows))
  say("Times (s): ", paste(sprintf("%s %.2f", names(f$tm), f$tm), collapse = "; "))
  say("Patients by stage (rows) and group (columns), all trials:")
  show(f$stage_tab)
  for (test in c("Bonferroni", "Dunnett")) {
    ru <- f$res[[test]]$ru
    sim <- rp[[test]]
    go2 <- !ru$stop1
    keep2 <- f$keep & go2
    stage2_ev <- (f$ev2 - f$ev1) * cbind(go2, keep2)
    tab <- rbind(
      cbind(c(sim$rejectAtLeastOne[sc], sim$successPerStage[1, sc], sim$futilityPerStage[1, sc],
              sim$selectedArms[2, sc, ], colSums(sim$rejectedArmsPerStage[, sc, ])),
            c(mean(rowSums(ru$final) > 0), mean(ru$success1), mean(ru$futstop1),
              colMeans(keep2), colMeans(ru$final))),
      cbind(c(sim$analysisTime[, sc], sim$numberOfSubjects[, sc]),
            c(mean(f$cut[, 1]), mean(f$cut[go2, 2]), mean(f$enr[, 1]), mean(f$enr[go2, 2]))),
      cbind(c(sim$singleEventsPerArmAndStage[1, sc, ], sim$singleEventsPerArmAndStage[2, sc, ]),
            c(colMeans(f$ev1[, c(2, 3, 4, 1)]), colSums(stage2_ev[, c(2, 3, 4, 1)]) / sum(go2))))
    rownames(tab) <- c("rejectAtLeastOne", "successPerStage 1", "futilityPerStage 1",
                       paste("selectedArms 2, arm", 1:3), paste("rejected, arm", 1:3),
                       "analysisTime 1", "analysisTime 2", "numberOfSubjects 1",
                       "numberOfSubjects 2", paste("single events 1, group", 1:4),
                       paste("single events 2, group", 1:4))
    colnames(tab) <- c("rpact (100)", "FastSurvival (2000)")
    say(test, ", scenario ", sc, ": rpact rules applied to combtest_fast():")
    show(round(tab, 4))
    say("Trials whose decisions under the rules of the rpact simulation differ from those of ",
        "combtest_fast(): ", sum(rowSums(ru$final != f$res[[test]]$std) > 0))
  }
}
say("")
say(sprintf("Total time: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
