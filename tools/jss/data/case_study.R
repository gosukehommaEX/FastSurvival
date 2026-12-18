# Case study of the article on FastSurvival for the Journal of Statistical
# Software (Section 4.2): a seamless phase II/III trial with the selection of
# one of two doses at the interim analysis, with progression-free survival
# (PFS) and overall survival (OS). The design values are for illustration.
# The steps, whose results are written to case_study.csv:
#   1. PFS and OS of three groups (control, low dose, high dose) from the
#      illness-death model of Fleischer et al. (2009) (pfsos_fast())
#   2. group sequential bounds and the number of PFS events of the high dose
#      against the control for a power of 0.9 at half the level, with
#      futility bounds by beta spending (gsbound_fast(), size_fast())
#   3. at the interim analysis, the conditional power of the better dose and
#      the selection of that dose; the later patients go to the selected dose
#      and the control (pairwise_fast(), condpower_fast(), adapt_fast())
#   4. PFS and OS of both doses tested by inverse normal combination tests
#      and a graphical procedure, the dose that was not selected left out
#      after the interim analysis (combtest_fast(), graph_fast(),
#      graphtest_fast()), the same with OS of the patients of the two stages
#      of enrollment tested separately (Jenkins, Stone and Jennison 2011;
#      combtest_fast(increments = FALSE)), and the PFS of the doses by the
#      closed Dunnett combination test with the selection
#      (combtest_fast(selected = ))
#   5. the familywise error rate under the global null hypothesis, also
#      with a hazard of death that rises at progression (Markov model)
#
# case_study.csv has one row per result: part (design, alternative, null,
# null_markov, time), procedure, quantity, estimate, its Monte Carlo
# standard error se (for the probabilities) and the number of simulated
# trials n. The run time of each step is given in seconds (part time).
# Three warnings of combtest_fast() are expected, one for each of the three
# runs of test_graph_sep(): the dose that was dropped has no patients
# enrolled after the interim analysis, and its stage-wise statistic of OS is
# given the p-value 1, so that it is not rejected.
#
# Run from the package root (FastSurvival.Rproj) after installing FastSurvival
# 2.1.0 from CRAN (checked by machine_info.R):
#   source("tools/jss/data/case_study.R")
# or from the article folder with source("scripts/case_study.R").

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
t_start <- Sys.time()
step_start <- list()
step <- function(s) {
  step_start[[s]] <<- Sys.time()
  cat(sprintf("\n== %s (%.0f seconds so far)\n", s,
              as.numeric(difftime(step_start[[s]], t_start, units = "secs"))))
}
alpha <- 0.025
nsim <- paper_n(10000, 200)    # trials under the alternative
nsim0 <- paper_n(10000, 400)   # trials under each global null hypothesis
nsim_size <- paper_n(1000, 200)  # trials per candidate of size_fast()
n_arm <- 220
rate <- 25
pfs <- c(tte.col = "e1_tte", event.col = "e1_event")
os <- c(tte.col = "e2_tte", event.col = "e2_event")

rows <- list()
add <- function(part, procedure, quantity, estimate, se = NA_real_, n = NA_real_) {
  rows[[length(rows) + 1L]] <<- data.frame(part = part, procedure = procedure,
                                           quantity = quantity, estimate = estimate,
                                           se = se, n = n, stringsAsFactors = FALSE)
}
add_summary <- function(part, procedure, smry, n) {
  for (j in seq_len(nrow(smry))) {
    add(part, procedure, smry$quantity[j], smry$probability[j], smry$se[j], n)
  }
}

# 1. Model -------------------------------------------------------------------
step("1. Model")
med <- rbind(control = c(pfs = 6, os = 18), low = c(8, 21), high = c(9, 23))
model_alt <- pfsos_fast(med[, 1], med[, 2])
model_null <- pfsos_fast(rep(med[1, 1], 3), rep(med[1, 2], 3))
print(model_alt)
gen3 <- function(nsim, seed, model) {
  do.call(simdata_fast, c(list(nsim = nsim, n = rep(n_arm, 3), a.time = c(0, 3 * n_arm / rate),
                               a.rate = rate, seed = seed, adaptable = TRUE), model))
}

# 2. Bounds and number of events ---------------------------------------------
step("2. Bounds and the number of PFS events")
b <- gsbound_fast(c(0.5, 1), alpha = alpha)
print(b)
model_2 <- pfsos_fast(med[c(1, 3), 1], med[c(1, 3), 2])
gen2 <- c(list(nsim = nsim_size, n = c(n_arm, n_arm), a.time = c(0, 2 * n_arm / rate),
               a.rate = rate, seed = 3), model_2)
sz <- size_fast(gen2, looks = list(fraction = c(0.5, 1)), power = 0.9,
                test = list(alpha = alpha / 2,
                            futility = list(hypothesis = "H1", sf.fut = "HSD",
                                            param.fut = -2)),
                tte.col = pfs[["tte.col"]], event.col = pfs[["event.col"]])
print(sz)
d_final <- sz$solution            # PFS events of the selected dose and the control
d_interim <- round(1.5 * d_final / 2)  # PFS events of the three groups at the interim
# deaths of the patients enrolled before and after the interim analysis at
# which their OS is analysed (fixed in advance, for the method of Jenkins,
# Stone and Jennison 2011 in step 4)
d_os <- c(250, 100)
add("design", "gsbound_fast", paste("upper bound, look", 1:2), b$upper)
add("design", "size_fast", "final PFS events of the high dose and the control", d_final,
    n = nsim_size)
add("design", "size_fast", paste("95% interval of the solution,", c("lower", "upper")),
    sz$interval, n = nsim_size)
add("design", "size_fast", "power at the solution", sz$power, sz$se, nsim_size)
add("design", "size_fast", paste("futility bound, look", sz$futility$look), sz$futility$lower,
    n = nsim_size)
add("design", "design", "PFS events of the three groups at the interim analysis", d_interim)
add("design", "design", paste("deaths of the patients of stage", 0:1), d_os)

# 3. Interim analysis, conditional power and selection -----------------------
step("3. Interim analysis and selection of the dose")
interim_cut <- function(x) {
  cutoff_fast(x, event.looks = d_interim, tte.col = pfs[["tte.col"]],
              event.col = pfs[["event.col"]])
}
interim_pfs <- function(x, cut) {
  pairwise_fast(x, control = 1, cutoff.looks = cut, tte.col = pfs[["tte.col"]],
                event.col = pfs[["event.col"]])
}
select_best <- function(x, cut) {
  r1 <- interim_pfs(x, cut)
  z <- matrix(NA_real_, nrow(cut), 2)
  z[cbind(r1$sim, r1$arm - 1)] <- -r1$logrank.z
  best <- max.col(z, ties.method = "first")
  cbind(TRUE, outer(best, 1:2, "=="))
}
final_looks_for <- function(keep) {
  function(x) {
    cbind(interim_cut(x),
          cutoff_fast(x, event.looks = d_final, event.subset = keep[cbind(x$sim, x$group)],
                      tte.col = pfs[["tte.col"]], event.col = pfs[["event.col"]]))
  }
}
run_trials <- function(d) {
  cut1 <- interim_cut(d)
  keep <- select_best(d, cut1)
  sel_arm <- max.col(keep[, -1]) + 1L
  # conditional power of the selected dose under the current trend, for the
  # planned final number of events (the selection is not taken into account)
  r1 <- interim_pfs(d, cut1)
  cp_dose <- lapply(2:3, function(a) {
    condpower_fast(r1[r1$arm == a, ], look = 1, bounds = b, events = d_final)
  })
  sims <- seq_len(nrow(keep))
  cp <- ifelse(sel_arm == 2L, cp_dose[[1]]$cond.power[match(sims, cp_dose[[1]]$sim)],
               cp_dose[[2]]$cond.power[match(sims, cp_dose[[2]]$sim)])
  d2 <- d |> adapt_fast(cutoff = cut1, arms = keep, n = 3 * n_arm)
  fl <- final_looks_for(keep)
  # OS of the patients enrolled before (stage 0) and after (stage 1) the
  # interim analysis, each analysed at its number of deaths d_os, so that the
  # follow-up of the first patients does not depend on their PFS (Jenkins,
  # Stone and Jennison 2011); a dose that was dropped has no patients in
  # stage 1
  os_stage <- lapply(0:1, function(s) {
    ds <- d2[d2$stage == s, ]
    cs <- cutoff_fast(ds, event.looks = d_os[s + 1], tte.col = os[["tte.col"]],
                      event.col = os[["event.col"]])
    pairwise_fast(ds, control = 1, cutoff.looks = cs, tte.col = os[["tte.col"]],
                  event.col = os[["event.col"]])
  })
  list(keep = keep, cp = cp,
       pfs = d2 |> pairwise_fast(control = 1, cutoff.looks = fl, tte.col = pfs[["tte.col"]],
                                 event.col = pfs[["event.col"]]),
       os = d2 |> pairwise_fast(control = 1, cutoff.looks = fl, tte.col = os[["tte.col"]],
                                event.col = os[["event.col"]]),
       os_stage = os_stage)
}
alt <- run_trials(gen3(nsim, seed = 1, model_alt))
cat("Share of the trials that select the low and the high dose:\n")
print(colMeans(alt$keep[, -1]))
cat("Conditional power of the selected dose at the interim analysis:\n")
print(summary(alt$cp))
share <- colMeans(alt$keep[, -1])
add("alternative", "selection", paste("share selecting the", c("low", "high"), "dose"), share,
    sqrt(share * (1 - share) / nsim), nsim)
crossed <- is.na(alt$cp)
add("alternative", "condpower_fast",
    "share whose selected dose crossed the efficacy bound at the interim analysis",
    mean(crossed), sqrt(mean(crossed) * (1 - mean(crossed)) / nsim), nsim)
cp_q <- stats::quantile(alt$cp[!crossed], c(0.25, 0.5, 0.75), names = FALSE)
add("alternative", "condpower_fast",
    c("conditional power, mean", paste("conditional power, quantile", c(0.25, 0.5, 0.75))),
    c(mean(alt$cp[!crossed]), cp_q), n = sum(!crossed))
high_pfs <- alt$pfs[alt$pfs$arm == 3, ]
add("alternative", "design", paste("mean calendar time of the PFS analysis, look", 1:2),
    tapply(high_pfs$cutoff, high_pfs$look, mean), n = nsim)

# 4. Testing -----------------------------------------------------------------
step("4. Testing")
by_dose <- function(r, endpoint) {
  stats::setNames(lapply(2:3, function(a) r[r$arm == a, ]),
                  paste0(endpoint, c(".low", ".high")))
}
g4 <- graph_fast(c(0.5, 0.5, 0, 0),
                 rbind(c(0, 0, 1, 0), c(0, 0, 0, 1), c(0, 1, 0, 0), c(1, 0, 0, 0)),
                 names = c("PFS.low", "PFS.high", "OS.low", "OS.high"))
test_graph <- function(res) {
  comb <- c(by_dose(res$pfs, "PFS"), by_dose(res$os, "OS")) |>
    combtest_fast(weights = c(1, 1))
  # the dose that was not selected is not tested after the interim analysis
  # (a missing statistic never crosses a bound)
  for (h in names(comb)) {
    dose <- if (endsWith(h, ".low")) 2L else 3L
    off <- comb[[h]]$look == 2 & !res$keep[cbind(comb[[h]]$sim, dose)]
    comb[[h]]$comb.z[off] <- NA
  }
  graphtest_fast(comb, g4, sf.eff = c("OF", "OF", "Pocock", "Pocock"))
}
gt <- test_graph(alt)
print(gt$summary)
add_summary("alternative", "graph", gt$summary, nsim)
# PFS of the two doses by the closed Dunnett combination test with the
# selection of the dose after the interim analysis
test_closed <- function(res) {
  combtest_fast(by_dose(res$pfs, "PFS"), bounds = b, selected = unname(res$keep[, -1]),
                intersection = "dunnett")
}
ct <- test_closed(alt)
print(ct$summary)
add_summary("alternative", "closed_pfs", ct$summary, nsim)

# OS by the method of Jenkins, Stone and Jennison (2011): the PFS of the
# first patients chooses the dose but does not enter the tests of OS. The OS
# of the patients of each stage of enrollment gives one stage-wise statistic,
# at the number of deaths of that stage fixed in advance (d_os), and the two
# are combined with weights fixed in advance (increments = FALSE). OS is then
# tested once, when both are available (the later of the two cutoffs).
os_separated <- function(res) {
  out <- lapply(stats::setNames(2:3, c("OS.low", "OS.high")), function(a) {
    do.call(rbind, lapply(1:2, function(k) {
      r <- res$os_stage[[k]]
      r <- r[r$arm == a, c("sim", "cutoff", "logrank.z", "n.event")]
      r$look <- k
      r
    }))
  })
  cat(sprintf("OS by stage: mean cutoffs %.1f and %.1f months\n",
              mean(res$os_stage[[1]]$cutoff), mean(res$os_stage[[2]]$cutoff)))
  out
}
test_graph_sep <- function(res) {
  comb_pfs <- by_dose(res$pfs, "PFS") |> combtest_fast(weights = c(1, 1))
  frac_pfs <- attr(comb_pfs, "info.frac")
  if (is.list(frac_pfs)) frac_pfs <- frac_pfs[[1]]
  # the dose that was dropped has no patients in stage 1: combtest_fast()
  # warns, gives its stage-wise statistic the p-value 1 and, without bounds,
  # returns the combined statistic NA, so that it is not tested (also NA below)
  comb_os <- os_separated(res) |> combtest_fast(weights = sqrt(d_os), increments = FALSE)
  dat <- c(unclass(comb_pfs)[c("PFS.low", "PFS.high")], lapply(comb_os, function(x) {
    last <- tapply(x$cutoff, x$sim, max)
    x <- x[x$look == 2, ]
    x$cutoff <- as.numeric(last[as.character(x$sim)])
    x$look <- 1L
    x
  }))
  for (h in names(dat)) {
    dose <- if (endsWith(h, ".low")) 2L else 3L
    after <- if (startsWith(h, "PFS")) dat[[h]]$look == 2 else TRUE
    off <- after & !res$keep[cbind(dat[[h]]$sim, dose)]
    dat[[h]]$comb.z[off] <- NA
  }
  graphtest_fast(dat, g4, col = "comb.z", direction = "upper",
                 info.frac = list(frac_pfs, frac_pfs, 1, 1),
                 sf.eff = c("OF", "OF", "Pocock", "Pocock"))
}
gs <- test_graph_sep(alt)
print(gs$summary)
add_summary("alternative", "graph_os_separated", gs$summary, nsim)
add("alternative", "design", paste("mean calendar time of the OS analysis of stage", 0:1),
    vapply(alt$os_stage, function(r) mean(r$cutoff[r$arm == 3]), numeric(1)), n = nsim)

# 5. Familywise error rate ---------------------------------------------------
step("5. Familywise error rate under the global null hypothesis")
null <- run_trials(gen3(nsim0, seed = 2, model_null))
fw_graph <- test_graph(null)$summary
fw_sep <- test_graph_sep(null)$summary
fw_closed <- test_closed(null)$summary
fwer <- c(graph = with(fw_graph, probability[quantity == "any"]),
          graph_os_separated = with(fw_sep, probability[quantity == "any"]),
          closed_pfs = with(fw_closed, probability[quantity == "any"]))
print(fwer)
cat(sprintf("Monte Carlo standard error at 0.025: %.4f\n", sqrt(alpha * (1 - alpha) / nsim0)))
add_summary("null", "graph", fw_graph, nsim0)
add_summary("null", "graph_os_separated", fw_sep, nsim0)
add_summary("null", "closed_pfs", fw_closed, nsim0)

# The dose is selected by the PFS of the first patients, whose deaths after
# the interim analysis enter the second stage of OS when the increments of
# the log-rank statistic of all patients are combined. Information at the
# interim analysis that is correlated with the later events of the patients
# still at risk must not be used for the adaptation (Bauer and Posch 2004,
# Statistics in Medicine 23:1333-1335); Jenkins, Stone and Jennison (2011,
# Pharmaceutical Statistics 10:347-356) separate the patients by the stage of
# enrollment instead (os_separated() above). In the model of Fleischer et
# al. the hazard of death does not change at progression, so that the
# progressions seen at the interim analysis say nothing about the later
# deaths. With a hazard of death that rises at progression (Markov model),
# they do. The familywise error rate is checked again under the global null
# hypothesis of this model, and OS alone is tested by the closed Dunnett
# combination test with the selection, once at the final analysis, with the
# increments of all patients and with the patients separated by stage.
step("5b. Familywise error rate when progression raises the hazard of death")
model_null_m <- pfsos_fast(rep(med[1, 1], 3), rep(med[1, 2], 3), model = "markov", corr = 0.5)
print(model_null_m)
null_m <- run_trials(gen3(nsim0, seed = 4, model_null_m))
fm_graph <- test_graph(null_m)$summary
fm_sep <- test_graph_sep(null_m)$summary
fwer_m <- c(graph = with(fm_graph, probability[quantity == "any"]),
            graph_os_separated = with(fm_sep, probability[quantity == "any"]))
print(fwer_m)
add_summary("null_markov", "graph", fm_graph, nsim0)
add_summary("null_markov", "graph_os_separated", fm_sep, nsim0)
os_closed <- function(res, separated) {
  dat <- if (separated) os_separated(res) else by_dose(res$os, "OS")
  combtest_fast(dat, bounds = c(Inf, stats::qnorm(1 - alpha)),
                weights = if (separated) sqrt(d_os) else c(1, 1),
                selected = unname(res$keep[, -1]), intersection = "dunnett",
                increments = !separated)
}
os_inc <- os_closed(null_m, FALSE)$summary
os_sep <- os_closed(null_m, TRUE)$summary
os_fwer <- c(increments_all_patients = with(os_inc, probability[quantity == "any"]),
             separated_by_stage = with(os_sep, probability[quantity == "any"]))
cat("OS alone, probability of rejecting OS.low or OS.high:\n")
print(os_fwer)
add_summary("null_markov", "closed_os_increments_all_patients", os_inc, nsim0)
add_summary("null_markov", "closed_os_separated_by_stage", os_sep, nsim0)

step("Done")
starts <- do.call(c, step_start)
add("time", "step", names(step_start)[-length(step_start)],
    as.numeric(diff(starts), units = "secs"))
add("time", "step", "total", as.numeric(difftime(starts[length(starts)], t_start,
                                                  units = "secs")))
tab <- do.call(rbind, rows)
utils::write.csv(tab, file.path(out_dir, "case_study.csv"), row.names = FALSE)
writeLines(utils::capture.output(sessionInfo()),
           file.path(out_dir, "case_study_sessionInfo.txt"))
