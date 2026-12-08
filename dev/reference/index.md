# Package index

## Estimation and testing

Fast alternatives to the standard survival analysis functions, for use
inside simulation loops.

- [`survfit_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/survfit_fast.md)
  : Fast Kaplan-Meier Survival Probability at a Specified Time Point
- [`survdiff_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/survdiff_fast.md)
  : Fast Log-Rank Test for Two-Group Survival Data
- [`coxph_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/coxph_fast.md)
  : Fast Cox Proportional Hazards Estimation for Two Groups
- [`rmst_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmst_fast.md)
  : Fast Restricted Mean Survival Time (Single Group or Two-Group
  Comparison)
- [`wmst_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/wmst_fast.md)
  : Fast window mean survival time and between-group difference
- [`milestone_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/milestone_fast.md)
  : Compare Milestone Survival Probabilities Between Two Groups
- [`medsurv_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/medsurv_fast.md)
  : Fast non-parametric median survival time and between-group
  difference
- [`maxcombo_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/maxcombo_fast.md)
  : Fast Max-Combo Weighted Log-Rank Test for Two-Group Survival Data
- [`rmw_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/rmw_fast.md)
  : Robust Modestly-Weighted Log-Rank Test for Two-Group Survival Data
- [`wkm_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/wkm_fast.md)
  : Fast weighted Kaplan-Meier (Pepe-Fleming) two-sample test
- [`ahsw_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahsw_fast.md)
  : Fast Average Hazard with Survival Weight (Two-Group Comparison)
- [`ahr_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/ahr_fast.md)
  : Fast Kalbfleisch-Prentice average hazard ratio for two groups
- [`formula_interface`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/formula_interface.md)
  : Formula Interface of the Estimation and Testing Functions
- [`as.data.frame(`*`<fastsurv>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/as.data.frame.fastsurv.md)
  [`coef(`*`<fastsurv>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/as.data.frame.fastsurv.md)
  [`confint(`*`<fastsurv>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/as.data.frame.fastsurv.md)
  : Data Frame, Estimates, and Confidence Limits of a Result

## Simulation

Generate trial data, perform sequential analyses, and summarize
operating characteristics.

- [`simdata_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simdata_fast.md)
  : Fast Simulation of Two-Group Time-to-Event Trial Data
- [`cutoff_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/cutoff_fast.md)
  : Fast Per-Simulation Analysis Cutoffs from Combined Trigger Rules
- [`adapt_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/adapt_fast.md)
  : Fast Modification of Simulated Trials After an Interim Analysis
- [`analysis_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/analysis_fast.md)
  : Fast Sequential Analysis of Simulated Trial Data
- [`pairwise_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pairwise_fast.md)
  : Pairwise comparisons of each experimental arm against a shared
  control
- [`switch_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/switch_fast.md)
  : Fast Treatment Switching in Simulated Trial Data
- [`simsummary_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simsummary_fast.md)
  : Summarize Operating Characteristics from Sequential Analysis Output
- [`plot(`*`<simsummary_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.simsummary_fast.md)
  : Plot Method for Sequential Analysis Summaries

## Model parameters

Parameters of the simulation models from medians, correlations, survival
probabilities, and proportions of dropout.

- [`pfsos_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pfsos_fast.md)
  : Illness-Death Model from the Medians of PFS and OS
- [`pwexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/pwexp_fast.md)
  : Piecewise Exponential Hazards from Survival Probabilities
- [`mixexp_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/mixexp_fast.md)
  : Medians of a Mixture of Exponential Distributions
- [`dropout_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/dropout_fast.md)
  : Dropout Distribution from Proportions of Dropout

## Group sequential bounds

Spending functions, efficacy and futility bounds, and stopping
probabilities, by numerical integration or from simulated trials.

- [`gsspend_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsspend_fast.md)
  : Error Spending Functions of Group Sequential Designs
- [`gsbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsbound_fast.md)
  : Bounds of a Group Sequential Design
- [`gsprob_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gsprob_fast.md)
  : Stopping Probabilities of a Group Sequential Design
- [`simbound_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/simbound_fast.md)
  : Group Sequential Bounds from Simulated Trials under the Null
  Hypothesis
- [`plot(`*`<gsbound_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.gsbound_fast.md)
  : Plot Group Sequential Bounds

## Conditional power

Conditional power of simulated trials at an interim look, and the
moments of the statistics estimated from simulated trials.

- [`condpower_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/condpower_fast.md)
  : Conditional Power of Simulated Trials at an Interim Look
- [`zmoments_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/zmoments_fast.md)
  : Moments of the Z Statistics of Simulated Trials

## Design by simulation

Number of events, follow-up, sample size, or accrual duration for a
target power, and the calendar times at which numbers of events are
reached.

- [`size_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/size_fast.md)
  : Number of Events, Sample Size, Accrual Duration or Follow-Up for a
  Target Power
- [`plot(`*`<size_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.size_fast.md)
  : Plot the Power of the Candidate Designs of a Design Solved by
  Simulation
- [`eventtime_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/eventtime_fast.md)
  : Calendar Times at Which Numbers of Events Are Reached

## Multiple testing

Graphical multiple testing procedures with group sequential tests, and
closed combination tests of trials changed at interim looks, applied to
simulated trials.

- [`graph_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graph_fast.md)
  : Graph of a Graphical Multiple Testing Procedure
- [`graphtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/graphtest_fast.md)
  : Graphical Multiple Testing in Simulated Group Sequential Trials
- [`combtest_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/combtest_fast.md)
  : Closed Combination Test of Simulated Adaptive Trials
- [`plot(`*`<graph_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.graph_fast.md)
  : Plot the Graph of a Graphical Multiple Testing Procedure
- [`plot(`*`<graphtest_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.graphtest_fast.md)
  : Plot the Results of a Graphical Multiple Testing Procedure

## Design and visualization

Assemble design-stage scenarios and build analysis-stage Kaplan-Meier
curves, each with plot and print methods.

- [`gen_scenario_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/gen_scenario_fast.md)
  : Build a Set of Two-Group Trial Scenarios for Design Exploration
- [`kmcurve_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/kmcurve_fast.md)
  : Build Kaplan-Meier Curves for One Trial Realization
- [`statediagram_fast()`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/statediagram_fast.md)
  : States and Transitions of the Data Generation
- [`plot(`*`<scenario_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.scenario_fast.md)
  : Plot Method for Scenario Sets
- [`plot(`*`<kmcurve_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.kmcurve_fast.md)
  : Plot Method for Kaplan-Meier Curves
- [`plot(`*`<statediagram_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/plot.statediagram_fast.md)
  : Plot the States and Transitions of the Data Generation
- [`as.data.frame(`*`<kmcurve_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/as.data.frame.kmcurve_fast.md)
  : Kaplan-Meier Curves as a Data Frame

## Print methods

Display methods for the returned S3 objects.

- [`print(`*`<ahr_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.ahr_fast.md)
  : Print an ahr_fast object
- [`print(`*`<ahsw_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.ahsw_fast.md)
  : Print Method for ahsw_fast Objects
- [`print(`*`<combtest_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.combtest_fast.md)
  : Print the Results of a Closed Combination Test
- [`print(`*`<coxph_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.coxph_fast.md)
  : Print Method for coxph_fast Objects
- [`print(`*`<graph_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.graph_fast.md)
  : Print the Graph of a Graphical Multiple Testing Procedure
- [`print(`*`<graphtest_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.graphtest_fast.md)
  : Print the Results of a Graphical Multiple Testing Procedure
- [`print(`*`<gsbound_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.gsbound_fast.md)
  : Print Group Sequential Bounds
- [`print(`*`<kmcurve_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.kmcurve_fast.md)
  : Print Method for Kaplan-Meier Curves
- [`print(`*`<maxcombo_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.maxcombo_fast.md)
  : Print Method for maxcombo_fast Objects
- [`print(`*`<medsurv_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.medsurv_fast.md)
  : Print Method for medsurv_fast Objects
- [`print(`*`<milestone_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.milestone_fast.md)
  : Print Method for milestone_fast Objects
- [`print(`*`<rmst_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.rmst_fast.md)
  : Print Method for rmst_fast Objects
- [`print(`*`<rmw_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.rmw_fast.md)
  : Print Method for rmw_fast Objects
- [`print(`*`<scenario_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.scenario_fast.md)
  : Print Method for Scenario Sets
- [`print(`*`<simargs_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.simargs_fast.md)
  : Print Arguments of simdata_fast()
- [`print(`*`<simsummary_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.simsummary_fast.md)
  : Print Method for Sequential Analysis Summaries
- [`print(`*`<size_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.size_fast.md)
  : Print a Design Solved by Simulation
- [`print(`*`<statediagram_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.statediagram_fast.md)
  : Print the States and Transitions of the Data Generation
- [`print(`*`<survdiff_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.survdiff_fast.md)
  : Print Method for survdiff_fast Objects
- [`print(`*`<survfit_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.survfit_fast.md)
  : Print Method for survfit_fast Objects
- [`print(`*`<wkm_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.wkm_fast.md)
  : Print Method for wkm_fast Objects
- [`print(`*`<wmst_fast>`*`)`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/print.wmst_fast.md)
  : Print Method for wmst_fast Objects

## Package

- [`FastSurvival`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/FastSurvival-package.md)
  [`FastSurvival-package`](https://gosukehommaEX.github.io/FastSurvival/dev/reference/FastSurvival-package.md)
  : FastSurvival: Fast Survival Analysis and Simulation for Clinical
  Trials
