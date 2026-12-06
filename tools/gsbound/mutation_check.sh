#!/bin/sh
# Self-check of the comparison: seven changed copies of src/gsbound_algo.h
# must each give failures against the reference (or kind mismatches) in
# compare.py, not only against the emulation, on the cases of make_cases.py
# (cases.txt and cases_ref.txt in this folder). Run from this folder after
# make_cases.py.
#   1 the conditional correlation of the two earlier scores (cut_prob)
#   2 the conditional mean of the earlier score (cut_prob)
#   3 a weight of the 20-point Gauss-Legendre rule (bvn_upper)
#   4 the end of Newton's method (a step below 1e-3 ends it, without the step)
#   5 the closed form at a look with the same information
#   6 no finer grid next to small increases of the information (grid_r)
#   7 the scale of the sum over the grid (five or more looks)
set -u
tmp=$(mktemp -d)
n_caught=0
for m in 1 2 3 4 5 6 7; do
  mkdir -p "$tmp/m$m"
  cp ../../src/condpower_algo.h "$tmp/m$m/"
  case $m in
    1) sed 's|const double rho = std::sqrt(ci\[0\] \* (is - ci\[1\]) / (ci\[1\] \* (is - ci\[0\])));|const double rho = std::sqrt(ci[0] / ci[1]);|' ../../src/gsbound_algo.h ;;
    2) sed 's|const double m1 = y \* ci\[0\] / is;|const double m1 = y * std::sqrt(ci[0] / is);|' ../../src/gsbound_algo.h ;;
    3) sed 's|0.1527533871307259}};|0.1427533871307259}};|' ../../src/gsbound_algo.h ;;
    4) sed 's|if (std::fabs(cn - c) <= 1e-13) return cn;|if (std::fabs(cn - c) <= 1e-3) return c;|' ../../src/gsbound_algo.h ;;
    5) sed 's|condpower::q_norm_lower(u_cur / sik);|condpower::q_norm_lower(u_cur);|' ../../src/gsbound_algo.h ;;
    6) sed 's|if (ratio >= 0.1) return r;|if (ratio >= 0.0) return r;|' ../../src/gsbound_algo.h ;;
    7) sed 's|my\[l\] = wy\[l\] \* s / sdk;|my[l] = wy[l] * s / sik;|' ../../src/gsbound_algo.h ;;
  esac > "$tmp/m$m/gsbound_algo.h"
  if cmp -s "$tmp/m$m/gsbound_algo.h" ../../src/gsbound_algo.h; then
    echo "mutation $m: the copy is unchanged"
    continue
  fi
  if ! g++ -O2 -std=c++11 -I "$tmp/m$m" -o "$tmp/m$m/harness" harness.cpp; then
    echo "mutation $m: the copy does not compile"
    continue
  fi
  "$tmp/m$m/harness" cases.txt > "$tmp/m$m/out.txt"
  last=$(python3 -B compare.py "$tmp/m$m/out.txt" | tail -n 1)
  echo "mutation $m: $last"
  case "$last" in
    *"failures: kind 0, emulation "*", reference 0") echo "mutation $m: NOT detected by the reference" ;;
    *) n_caught=$((n_caught + 1)) ;;
  esac
done
echo "Self-check: $n_caught of 7 changed copies detected against the reference"
[ "$n_caught" -eq 7 ]
