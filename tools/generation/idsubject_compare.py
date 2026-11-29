"""Compare the output of harness_idsubject.cpp with the Python reference.

usage: python3 -B idsubject_compare.py reference.txt harness_output.txt

The times must agree within a relative error of 1e-12 (the reference sums the
cumulative hazards piece by piece instead of using the precomputed tables) and
the indicators exactly. Prints the number of cases, of cases with o > 0 and an
intermediate event before o, and of mismatches by column.
"""
import math
import sys

NAMES = ["e1_t", "e2_t", "switch_time", "intermediate", "switched",
         "e1_censored", "e1_tte", "e1_event", "e2_tte", "e2_event"]
TIMES = {0, 1, 2, 6, 8}


def close(a, b):
    if math.isnan(a) and math.isnan(b):
        return True
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b))


def main():
    ref = [l.split() for l in open(sys.argv[1])]
    out = [l.split() for l in open(sys.argv[2])]
    assert len(ref) == len(out), (len(ref), len(out))
    bad = [0] * len(NAMES)
    for r, o in zip(ref, out):
        for j in range(len(NAMES)):
            a, b = float(r[j]), float(o[j])
            ok = close(a, b) if j in TIMES else a == b
            if not ok:
                bad[j] += 1
    print("cases:", len(ref))
    print("mismatches:", dict(zip(NAMES, bad)))
    print("total mismatches:", sum(bad))


if __name__ == "__main__":
    main()
