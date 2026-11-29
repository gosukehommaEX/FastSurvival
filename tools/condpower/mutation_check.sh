#!/bin/sh
# Self-check of the comparison: three changed copies of src/condpower_algo.h
# (the spacing of the grid, a weight of Simpson's rule, the start of the
# conditional scores at the efficacy bounds) must each give failures in
# compare.py on the cases of make_cases.py (cases.txt and cases_ref.txt in
# this folder). Run from this folder after make_cases.py.
set -u
tmp=$(mktemp -d)
n_caught=0
for m in 1 2 3; do
  mkdir -p "$tmp/m$m"
  case $m in
    1) sed 's|3.0 \* (i - r) / (2.0 \* r)|3.0 * (i - r) / (2.1 * r)|' ../../src/condpower_algo.h ;;
    2) sed 's|w\[2 \* i + 1\] += 4.0 \* h / 6.0;|w[2 * i + 1] += 3.9 * h / 6.0;|' ../../src/condpower_algo.h ;;
    3) sed 's|upper\[k\] \* si - s_j;|upper[k] * si;|' ../../src/condpower_algo.h ;;
  esac > "$tmp/m$m/condpower_algo.h"
  if cmp -s "$tmp/m$m/condpower_algo.h" ../../src/condpower_algo.h; then
    echo "mutation $m: the copy is unchanged"
    continue
  fi
  g++ -O2 -std=c++11 -I "$tmp/m$m" -o "$tmp/m$m/harness" harness.cpp
  "$tmp/m$m/harness" cases.txt > "$tmp/m$m/out.txt"
  if python3 -B compare.py "$tmp/m$m/out.txt"; then
    echo "mutation $m: NOT detected"
  else
    echo "mutation $m: detected"
    n_caught=$((n_caught + 1))
  fi
done
echo "Self-check: $n_caught of 3 changed copies detected"
[ "$n_caught" -eq 3 ]
