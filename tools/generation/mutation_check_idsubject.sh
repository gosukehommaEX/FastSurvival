#!/bin/sh
# Self-check of harness_idsubject.cpp: changed copies of src/idsubject_algo.h
# must each give mismatches with the reference values of the cases made by
#   python3 -B idsubject_cases.py 1 20000 c1.txt r1.txt
# The changes: (1) switching always possible at the intermediate event, (2)
# the reset clock started at o instead of o - t01, (3) the censoring of the
# first endpoint only ignored, and in the Gumbel copula (gumbel.theta, added
# in 2.1.0) (4) u_sw and e_osp exchanged in the stable variable V, (5) alpha =
# theta instead of 1 / theta, (6) the limit of V at u_sw = 0 without the
# factor (1 - alpha)^((1 - alpha) / alpha), and (7) t02 < t01 instead of
# t02 <= t01 in gumbel_subject() (it differs only when T01 = T02, which the
# cases give when both are infinite). Leaving out the shortcut for theta = 1
# does not change the values (V = 1 there), so it is not among them. A copy
# that does not compile stops the script.
set -u
mkdir -p mut
for k in 1 2 3 4 5 6 7; do
  rm -f mut/harness_mut
  case $k in
    1) sed 's/const bool avail = !(t01 < x.o);/const bool avail = true;/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    2) sed 's/sp.forward ? x.o : x.o - t01,/sp.forward ? x.o : x.o,/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    3) sed 's/const double c1 = (dr1 < dr) ? dr1 : dr;/const double c1 = dr;/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    4) sed 's/gumbel_stable(alpha, x.u_sw, x.e_osp);/gumbel_stable(alpha, 1.0 - std::exp(-x.e_osp), -std::log1p(-x.u_sw));/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    5) sed 's/const double alpha = 1.0 \/ sp.gumbel_theta;/const double alpha = sp.gumbel_theta;/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    6) sed 's/lv = std::log(alpha) + b \* (std::log(1.0 - alpha) - std::log(es));/lv = std::log(alpha) - b * std::log(es);/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
    7) sed '/^static IdOut gumbel_subject/,/^}/ s/  if (t02 <= t01) {/  if (t02 < t01) {/' ../../src/idsubject_algo.h > mut/idsubject_algo.h ;;
  esac
  if cmp -s mut/idsubject_algo.h ../../src/idsubject_algo.h; then echo "mutant $k: not applied"; continue; fi
  sed 's#"../../src/idsubject_algo.h"#"idsubject_algo.h"#' harness_idsubject.cpp > mut/harness_mut.cpp
  cp idsubject_2.0.0.inc mut/
  if ! g++ -O2 -std=c++11 -o mut/harness_mut mut/harness_mut.cpp 2> mut/compile.txt; then
    echo "mutant $k: does not compile"; cat mut/compile.txt; rm -rf mut; exit 1
  fi
  ./mut/harness_mut c1.txt > mut/out.txt 2> /dev/null
  printf "mutant %d: " $k; python3 -B idsubject_compare.py r1.txt mut/out.txt | tail -1
done
rm -rf mut
