#!/bin/sh
# Self-check of harness_trial.cpp: seventeen changed copies of src/trial_algo.h,
# src/trial_rng.h and src/idsubject_algo.h must each give mismatches with the reference rows of the
# specifications made by
#   python3 -B trial_cases.py 1 300 tc
# The changes: (1) the keys of the permuted allocation taken from u_k2,
# (2) the uniform of the accrual taken from the next draw, (3) another
# rotation of xoroshiro128++, (4) the subgroup cell drawn with < instead of
# <=, (5, 6) the draws of the switching rules before and after the
# intermediate event computed only in the cells that do not use them, and in
# the stages (7) the accrual rate after the cutoff left out, (8) the largest
# remainders taken in the wrong order, (9) the follow-up stopped in every
# group, (10) the keys of the allocation after the cutoff taken from u_k2,
# (11) the fixed counts over the allowed cells not normalized, (12) the
# accrual never started again at the cutoff, (13) the fixed counts of
# the cells applied also to a group without patients after the cutoff, and
# for the distribution of the dropout (d.dist, added in 2.1.0) (14) the
# dropout time taken from draw 6 instead of draw 7 when d_dist > 0 and
# (15) its shape and scale exchanged, and for the Gumbel copula of the latent
# times (gumbel.theta, added in 2.1.0) in src/idsubject_algo.h (16) u_sw and
# e_osp (draws 5 and 6) exchanged in the stable variable and (17) alpha =
# theta instead of 1 / theta (the limit at u_sw = 0 and the tie T01 = T02
# are checked by mutation_check_idsubject.sh). A copy that does not compile
# stops the script, so that it cannot pass as giving mismatches.
set -u
mkdir -p mut
for k in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17; do
  cp ../../src/trial_algo.h ../../src/trial_rng.h ../../src/idsubject_algo.h \
     ../../src/disttime_algo.h mut/
  rm -f mut/harness_mut
  A=../../src/trial_algo.h
  case $k in
    1) sed 's/for (int k = 0; k < N; ++k) key\[k\] = U(k, 1);/for (int k = 0; k < N; ++k) key[k] = U(k, 2);/' $A > mut/trial_algo.h ;;
    2) sed 's/acc\[k\] = fs_entry_time(k, U(k, 0),/acc[k] = fs_entry_time(k, U(k, 1),/' $A > mut/trial_algo.h ;;
    3) sed 's/s1 = rotl(b, 28);/s1 = rotl(b, 27);/' ../../src/trial_rng.h > mut/trial_rng.h ;;
    4) sed 's/while (c < nc - 1 \&\& cp\[c\] < U(k, 2)) ++c;/while (c < nc - 1 \&\& cp[c] < U(k, 2) - 0.05) ++c;/' $A > mut/trial_algo.h ;;
    5) sed 's/        if (cs.pre) {/        if (!cs.pre) {/' $A > mut/trial_algo.h ;;
    6) sed 's/        if (cs.post) {/        if (!cs.post) {/' $A > mut/trial_algo.h ;;
    7) sed 's/a.slope = rate ? a_rate : p.slope;/a.slope = p.slope;/' $A > mut/trial_algo.h ;;
    8) sed 's/return frac\[a\] > frac\[b\] ||/return frac[a] < frac[b] ||/' $A > mut/trial_algo.h ;;
    9) sed 's/if (stp\[grp\[k\]\] \&\& c < stop_at\[k\]) stop_at\[k\] = c;/if (c < stop_at[k]) stop_at[k] = c;/' $A > mut/trial_algo.h ;;
    10) sed 's/key\[k - kc\] = U(k, 1);/key[k - kc] = U(k, 2);/' $A > mut/trial_algo.h ;;
    11) sed 's/if (!all_ok) for (std::size_t j = 0; j < q.size(); ++j) q\[j\] \/= qt;/(void) qt;/' $A > mut/trial_algo.h ;;
    12) sed 's/const bool restart = c >= t_n;/const bool restart = false;/' $A > mut/trial_algo.h ;;
    13) sed 's/            if (mem.empty()) continue;/            (void) 0;/' $A > mut/trial_algo.h ;;
    14) sed 's/fs_dropout_time(fs_exp_of(U(k, 7)), cs.d_dist,/fs_dropout_time(fs_exp_of(U(k, cs.d_dist > 0 ? 6 : 7)), cs.d_dist,/' $A > mut/trial_algo.h ;;
    15) sed 's/fs_dist_time(e, d_dist, d_shape, d_scale);/fs_dist_time(e, d_dist, d_scale, d_shape);/' $A > mut/trial_algo.h ;;
    16) sed 's/gumbel_stable(alpha, x.u_sw, x.e_osp);/gumbel_stable(alpha, 1.0 - std::exp(-x.e_osp), -std::log1p(-x.u_sw));/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    17) sed 's/const double alpha = 1.0 \/ sp.gumbel_theta;/const double alpha = sp.gumbel_theta;/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
  esac
  if cmp -s mut/trial_algo.h ../../src/trial_algo.h && cmp -s mut/trial_rng.h ../../src/trial_rng.h \
     && cmp -s mut/idsubject_algo.h ../../src/idsubject_algo.h; then
    echo "mutant $k: not applied"; continue
  fi
  sed 's#"../../src/trial_algo.h"#"trial_algo.h"#' harness_trial.cpp > mut/harness_mut.cpp
  if ! g++ -O2 -std=c++11 -o mut/harness_mut mut/harness_mut.cpp 2> mut/compile.txt; then
    echo "mutant $k: does not compile"; cat mut/compile.txt; rm -rf mut; exit 1
  fi
  mkdir -p mut/out
  for s in tc/spec*.txt; do
    i=$(basename $s .txt | sed 's/spec//')
    ./mut/harness_mut $s > mut/out/out$i.txt
  done
  printf "mutant %d: " $k; python3 -B trial_compare.py tc mut/out | tail -1
done
rm -rf mut
