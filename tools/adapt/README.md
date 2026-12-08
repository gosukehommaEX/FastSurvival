# Preparation of inst/validation/validate_adapt.R

`inst/validation/validate_adapt.R` (FastSurvival 2.1.0, M4e) compares the
changes of simulated trials at an interim analysis (`adapt_fast()`,
`cutoff_fast()` with `event.subset`) and the closed combination test of
`combtest_fast()` with rpact 5.0.0, and checks the type I error rate and the
generation after the cutoff. The files in this folder prepared it.

| File | Content |
|------|---------|
| `time_rpact.R` | Run in R from the package root: the time of `rpact::getSimulationMultiArmSurvival(simulationType = "patientWise")` and of `rpact::getClosedCombinationTestResults()`, the fields of their results, the recruitment times and the allocation of rpact, and the steps of FastSurvival for design A1 of the validation with the rules of the rpact simulation applied (no verdict) |
| `time_rpact_output.txt` | Its output (2026-11-30; R 4.6.1, rpact 5.0.0) |
| `naive_inflation.py` | Expected type I errors of the invalid tests of the self-checks of part c under the normal approximation (bounds from scipy; the Fisher combination test from its closed-form critical values, added on 2026-12-08) |
| `naive_inflation_output.txt` | Its output (2026-12-08; Python 3.13.18, numpy 2.5.3, scipy 1.18.1; 3.8 seconds) |
| `cyclic_order.py` | Simulates designs A1 and A2 of part a with the cyclic allocation of rpact and the random allocation of FastSurvival (100000 trials per design, scenario and order, early stopping of each intersection test) and writes the mean numbers of events of each group in each stage, their differences and standard errors to `inst/validation/reference/adapt_cyclic_order.csv`, with `adapt_cyclic_order_info.txt` (versions, settings, MD5), the reference of E8 of `inst/validation/explained.csv` |
| `cyclic_order_output.txt` | Its output (2026-12-01; Python 3.13.18, numpy 2.5.3, scipy 1.18.1; 2.8 minutes) |

Run (the Python scripts from this folder):

```
source("tools/adapt/time_rpact.R")              # in R, after devtools::load_all()
python3 -B naive_inflation.py > naive_inflation_output.txt
python3 -B cyclic_order.py ../../inst/validation/reference > cyclic_order_output.txt
```

Findings (2026-11-30), from the source of rpact 5.0.0 (tag v5.0.0 on GitHub)
and `time_rpact_output.txt`:

- The C++ simulation (`patientWise`) and the R simulation
  (`patientWiseBasic`) follow the same rules.
- Patient i (from 1) is enrolled at i / rate
  (`rpact:::.generateRecruitmentTimes()`; 0.05, 0.10, ... for 20 patients
  per month, the last at the end of the accrual), and the treatments follow
  the cyclic order 1, 2, ..., gMax + 1 (the control last). After the interim
  analysis the patients not yet enrolled are allocated cyclically to the
  selected arms and the control, and the total sample size is kept.
- The second stage ends at the event of the selected arms and the control
  that adds the planned increment to their events at the interim analysis;
  the events of the dropped arms are not counted.
- The stage-wise statistic of a comparison is the increment of its
  cumulative log-rank statistic, with the events of the arm and the control.
- `typeOfSelection = "best"` with `effectMeasure = "testStatistic"` selects
  the arm with the largest log-rank statistic (benefit positive).
- The closed test of the simulation stops at look 1 for success
  (`successCriterion`) or for futility. The futility bound -6 of the
  default design applies to every intersection; with the Bonferroni test an
  adjusted p-value of 1 gives the statistic -qnorm(1e-100), so that 43% of
  the trials of design A1 under the global null hypothesis stop for
  futility at look 1 (0.43 in 100 iterations of rpact, 0.436 in 2000 trials
  of FastSurvival with the rule applied). Such trials cannot reject any
  hypothesis later, so the probabilities of rejection are not changed, but
  the probabilities of selection at look 2 are.
- At the last look, a hypothesis is newly rejected only when the global
  intersection is rejected at that look.
- About 10 ms per iteration of `patientWise` with 480 patients;
  `getStageResults()` 30 ms (Bonferroni) to 114 ms (Dunnett) and
  `getClosedCombinationTestResults()` 3.5 ms to 13 ms per call with four
  arms and three stages.

Finding of 2026-12-01 (the full run of `validate_adapt.R`): 15 of the 96 mean
numbers of events of a group in a stage differed from rpact (|z| from 4.63
to 6.08 against z_crit 4.12), all the probabilities, analysis times and
numbers of enrolled patients agreeing. The cause is the order of the
allocation: the groups early in the cycle of rpact are enrolled slightly
earlier on average within each cycle and are followed longer, so that in
design A1 arm 1 has about 0.22 more and the control about 0.23 fewer events
in stage 1 than with a random order of the same group sizes, and the
control about 0.23 fewer in stage 2 (`cyclic_order_output.txt`). Neither
order is wrong; FastSurvival cannot reproduce a cyclic order. With the
differences of `cyclic_order.py` added to FastSurvival, all 96 means agree
with rpact (largest |z| 2.87 from the results of that run), and the means
simulated for each order agree with rpact (largest |z| 2.5) and with
FastSurvival (2.1), approximate values from the results of that run;
`validate_adapt.R` computes them (E8).
