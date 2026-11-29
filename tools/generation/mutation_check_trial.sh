#!/bin/sh
# Self-check of harness_trial.cpp: six changed copies of src/trial_algo.h and
# src/trial_rng.h (the shuffle of the allocation left out, the uniform of the
# accrual taken from the next draw, another rotation of xoroshiro128++, the
# subgroup cell drawn with < instead of <=, and the draws of the switching
# rules before and after the intermediate event computed only in the cells
# that do not use them) must each give mismatches with the reference rows of
# the specifications made by
#   python3 -B trial_cases.py 1 300 tc
set -u
mkdir -p mut
for k in 1 2 3 4 5 6; do
  cp ../../src/trial_algo.h ../../src/trial_rng.h ../../src/idsubject_algo.h mut/
  case $k in
    1) sed 's/    fs_shuffle(grp, gt);/    \/\/ no shuffle/' ../../src/trial_algo.h > mut/trial_algo.h ;;
    2) sed 's/acc\[k\] = fs_entry_time(k, U(k, 0),/acc[k] = fs_entry_time(k, U(k, 1),/' ../../src/trial_algo.h > mut/trial_algo.h ;;
    3) sed 's/s1 = rotl(b, 28);/s1 = rotl(b, 27);/' ../../src/trial_rng.h > mut/trial_rng.h ;;
    4) sed 's/while (c < sp.n_cell - 1 \&\& cp\[c\] < U(k, 2)) ++c;/while (c < sp.n_cell - 1 \&\& cp[c] < U(k, 2) - 0.05) ++c;/' ../../src/trial_algo.h > mut/trial_algo.h ;;
    5) sed 's/        if (cs.pre) {/        if (!cs.pre) {/' ../../src/trial_algo.h > mut/trial_algo.h ;;
    6) sed 's/        if (cs.post) {/        if (!cs.post) {/' ../../src/trial_algo.h > mut/trial_algo.h ;;
  esac
  if cmp -s mut/trial_algo.h ../../src/trial_algo.h && cmp -s mut/trial_rng.h ../../src/trial_rng.h; then
    echo "mutant $k: not applied"; continue
  fi
  sed 's#"../../src/trial_algo.h"#"trial_algo.h"#' harness_trial.cpp > mut/harness_mut.cpp
  g++ -O2 -std=c++11 -o mut/harness_mut mut/harness_mut.cpp 2> /dev/null
  mkdir -p mut/out
  for s in tc/spec*.txt; do
    i=$(basename $s .txt | sed 's/spec//')
    ./mut/harness_mut $s > mut/out/out$i.txt
  done
  printf "mutant %d: " $k; python3 -B trial_compare.py tc mut/out | tail -1
done
rm -rf mut
