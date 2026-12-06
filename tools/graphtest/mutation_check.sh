#!/bin/sh
# Self-check of harness.cpp: four changed copies of graphtest_algo.h (a bound
# that is harder to cross, no look back, a futility rule that is harder to
# meet, the futility bound of the first look used at every look), a changed
# copy of harness.cpp (the futility bounds of the design passed in place of
# those of the trial, which checks that the cases have futility bounds that
# differ between the trials) and a changed copy of graphtest_algo.h whose
# bounds of each trial (mode 3) are those of the first trial (added on
# 2026-12-06, M7e) must each give mismatches with the reference decisions of
# cases c1.txt
# (made by: python3 make_cases.py 1 40 c1.json && python3 to_text.py c1.json c1.txt).
# A copy that does not compile stops the script (added on 2026-12-06), so
# that the harness of the previous copy cannot be run in its place.
set -u
mkdir -p mut
for k in 1 2 3 4 5 6; do
  case $k in
    1) sed 's/if (z\[c\] >= b\[c\]) {/if (z[c] >= b[c] + 0.05) {/' ../../src/graphtest_algo.h > mut/graphtest_algo.h ;;
    2) sed 's/if (!changed \&\& d.look_back) {/if (!changed \&\& false) {/' ../../src/graphtest_algo.h > mut/graphtest_algo.h ;;
    3) sed 's/z\[c\] < fut\[k\]/z[c] <= fut[k] - 0.1/' ../../src/graphtest_algo.h > mut/graphtest_algo.h ;;
    4) sed 's/z\[c\] < fut\[k\]/z[c] < fut[0]/' ../../src/graphtest_algo.h > mut/graphtest_algo.h ;;
    5) cp ../../src/graphtest_algo.h mut/graphtest_algo.h ;;
    6) sed 's/row = row \* static_cast<size_t>(d.ntrial) + static_cast<size_t>(trial);/row = row * static_cast<size_t>(d.ntrial);/' ../../src/graphtest_algo.h > mut/graphtest_algo.h ;;
  esac
  sed 's#"../../src/graphtest_algo.h"#"graphtest_algo.h"#' harness.cpp > mut/harness_mut.cpp
  if [ $k -eq 5 ]; then
    sed -i 's/? fb.data() : 0;/? fut_design.data() : 0;/' mut/harness_mut.cpp
    if grep -q 'fut_design.data()' mut/harness_mut.cpp; then :; else echo "mutant $k: not applied"; continue; fi
  elif cmp -s mut/graphtest_algo.h ../../src/graphtest_algo.h; then echo "mutant $k: not applied"; continue; fi
  rm -f mut/harness_mut
  if ! g++ -O2 -std=c++11 -o mut/harness_mut mut/harness_mut.cpp 2> mut/compile.txt; then
    echo "mutant $k: does not compile"; cat mut/compile.txt; rm -rf mut; exit 1
  fi
  printf "mutant %d: " $k; ./mut/harness_mut c1.txt | tail -1
done
rm -rf mut
