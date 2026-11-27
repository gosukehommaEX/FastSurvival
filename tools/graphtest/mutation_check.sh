#!/bin/sh
# Self-check of harness.cpp: three changed copies of graphtest_algo.h (a bound
# that is harder to cross, no look back, a futility rule that is harder to
# meet) must each give mismatches with the reference decisions of cases c1.txt
# (made by: python3 make_cases.py 1 40 c1.json && python3 to_text.py c1.json c1.txt).
set -u
mkdir -p mut
for k in 1 2 3; do
  case $k in
    1) sed 's/if (z\[c\] >= b\[c\]) {/if (z[c] >= b[c] + 0.05) {/' ../../src/graphtest_algo.h > mut/graphtest_algo.h ;;
    2) sed 's/if (!changed \&\& d.look_back) {/if (!changed \&\& false) {/' ../../src/graphtest_algo.h > mut/graphtest_algo.h ;;
    3) sed 's/z\[c\] < d.fut_bound\[k\]/z[c] <= d.fut_bound[k] - 0.1/' ../../src/graphtest_algo.h > mut/graphtest_algo.h ;;
  esac
  if cmp -s mut/graphtest_algo.h ../../src/graphtest_algo.h; then echo "mutant $k: not applied"; continue; fi
  sed 's#"../../src/graphtest_algo.h"#"graphtest_algo.h"#' harness.cpp > mut/harness_mut.cpp
  g++ -O2 -std=c++11 -o mut/harness_mut mut/harness_mut.cpp
  printf "mutant %d: " $k; ./mut/harness_mut c1.txt | tail -1
done
rm -rf mut
