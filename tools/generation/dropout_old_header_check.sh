#!/bin/sh
# Check that the distribution of the dropout (d.dist, added in 2.1.0) leaves
# the generation in one enrollment stream unchanged when it is not used: the
# specifications whose cells all have d_dist 0 give, character for character,
# the rows of the headers of 2.1.0 before d.dist was added.
#
# usage: sh dropout_old_header_check.sh OLD
# OLD is a folder with those headers, trial_algo.h and idsubject_algo.h
# (trial_rng.h did not change and is taken from src/). Needs the folders
# tc1, tc2, tc3 and to1, to2, to3 of the runs in README.md. harness_trial.cpp
# is compiled with -DFS_NO_DROPOUT_DIST and -DFS_NO_GUMBEL (the Gumbel copula
# was added after d.dist), so that it reads the distribution of the dropout
# and gumbel_theta and stops with exit status 3 when a cell has d_dist > 0 or
# gumbel_theta > 0; those specifications are counted and skipped.
set -u
OLD=$1
mkdir -p old
cp "$OLD/trial_algo.h" "$OLD/idsubject_algo.h" old/
cp ../../src/trial_rng.h old/
sed 's#"../../src/trial_algo.h"#"trial_algo.h"#' harness_trial.cpp > old/harness_old.cpp
if ! g++ -O2 -std=c++11 -DFS_NO_DROPOUT_DIST -DFS_NO_GUMBEL -o old/harness_old old/harness_old.cpp; then
  echo "the harness with the old headers does not compile"; rm -rf old; exit 1
fi
n_same=0; n_diff=0; n_skip=0; n_rows=0
for s in 1 2 3; do
  for f in tc$s/spec*.txt tc$s/noop*.txt; do
    b=$(basename $f .txt)
    case $b in
      spec*) o=to$s/out$(echo $b | sed 's/spec//').txt ;;
      noop*) o=to$s/onoop$(echo $b | sed 's/noop//').txt ;;
    esac
    ./old/harness_old $f > old/rows.txt
    st=$?
    if [ $st -eq 3 ]; then n_skip=$((n_skip + 1)); continue; fi
    if [ $st -ne 0 ]; then echo "$f: exit status $st"; n_diff=$((n_diff + 1)); continue; fi
    if cmp -s old/rows.txt $o; then
      n_same=$((n_same + 1)); n_rows=$((n_rows + $(wc -l < $o)))
    else
      n_diff=$((n_diff + 1)); echo "$f: differs"
    fi
  done
done
echo "specifications without a dropout distribution and a Gumbel copula: identical $n_same ($n_rows lines), different $n_diff; with one of them (skipped) $n_skip"
rm -rf old
