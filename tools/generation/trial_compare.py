"""Compare the rows of harness_trial.cpp with those of trial_reference.py.

usage: python3 -B trial_compare.py spec_dir out_dir

For every refNNN.txt of spec_dir, the rows outNNN.txt of out_dir must have
the same number of rows, the same integers (simulated trial, group, cell,
event indicators, intermediate event, switch), and the same times within a
relative error of 1e-12 (also the lognormal times, whose normal quantile is
computed by bisection in the harness and by scipy.special.ndtri_exp here).
A line "error <trial> <stage> <code>" must be the same in both. Prints the
numbers of specifications, rows, error lines, and mismatches.
"""
import glob
import math
import os
import sys


def close(a, b, tol):
    if math.isnan(a) and math.isnan(b):
        return True
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def main():
    spec_dir, out_dir = sys.argv[1], sys.argv[2]
    n_spec = n_rows = n_bad = n_err = 0
    tol = 1e-12
    for ref in sorted(glob.glob(os.path.join(spec_dir, "ref*.txt"))):
        i = os.path.basename(ref)[3:6]
        a = [l.split() for l in open(ref)]
        b = [l.split() for l in open(os.path.join(out_dir, "out%s.txt" % i))]
        n_spec += 1
        if len(a) != len(b):
            print("spec %s: %d reference rows, %d rows" % (i, len(a), len(b)))
            n_bad += 1
            continue
        for x, y in zip(a, b):
            if x[0] == "error" or y[0] == "error":
                n_err += 1
                ok = x == y
            else:
                n_rows += 1
                ok = len(x) == len(y)
                for p, q in zip(x, y):
                    ok = ok and close(float(p), float(q), tol)
            if not ok:
                n_bad += 1
                if n_bad <= 5:
                    print("spec %s mismatch:\n  ref %s\n  out %s" % (i, " ".join(x), " ".join(y)))
    print("specifications %d, rows %d, error lines %d, mismatches %d" %
          (n_spec, n_rows, n_err, n_bad))


if __name__ == "__main__":
    main()
