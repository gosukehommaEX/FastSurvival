#!/bin/sh
# Self-check of harness_idsubject.cpp: three changed copies of
# src/idsubject_algo.h (switching always possible at the intermediate event,
# the reset clock started at o instead of o - t01, the censoring of the first
# endpoint only ignored) must each give mismatches with the reference values
# of the cases made by
#   python3 -B idsubject_cases.py 1 20000 c1.txt r1.txt
set -u
mkdir -p mut
for k in 1 2 3; do
  case $k in
    1) sed 's/const bool avail = !(t01 < x.o);/const bool avail = true;/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    2) sed 's/sp.forward ? x.o : x.o - t01,/sp.forward ? x.o : x.o,/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    3) sed 's/const double c1 = (dr1 < dr) ? dr1 : dr;/const double c1 = dr;/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
  esac
  if cmp -s mut/idsubject_algo.h ../../src/idsubject_algo.h; then echo "mutant $k: not applied"; continue; fi
  sed 's#"../../src/idsubject_algo.h"#"idsubject_algo.h"#' harness_idsubject.cpp > mut/harness_mut.cpp
  cp idsubject_2.0.0.inc mut/
  g++ -O2 -std=c++11 -o mut/harness_mut mut/harness_mut.cpp 2> /dev/null
  ./mut/harness_mut c1.txt > mut/out.txt 2> /dev/null
  printf "mutant %d: " $k; python3 -B idsubject_compare.py r1.txt mut/out.txt | tail -1
done
rm -rf mut
