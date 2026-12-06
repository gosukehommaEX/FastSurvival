"""Compares the output of harness.cpp with cases_ref.txt.

Every bound must have the same kind (a number, inf or NaN) in the C++ code,
the emulation and the reference. The C++ code must equal the emulation of
gsbound_reference.py (1e-10) and differ from the reference on the fine
uniform grid by at most 1e-4 (r = 18) or 1e-5 (r = 48) for bounds below
4.5, and 1e-3 (r = 18) or 3e-4 (r = 48) for larger bounds (small alpha
spent, where the grid of Jennison and Turnbull is coarse in the tail).
The largest differences from the reference are also reported by the
smallest relative increase of the information between looks in the case.
The last line counts the failures against the emulation and against the
reference (mutation_check.sh needs failures against the reference).
Usage: python3 compare.py <harness output> ; exit status 1 on a failure."""
import math
import sys


def kind(v):
    return "nan" if math.isnan(v) else ("inf" if math.isinf(v) else "num")


cpp = [[float(t) for t in line.split()] for line in open(sys.argv[1])]
ref = [line.split() for line in open("cases_ref.txt")]
assert len(cpp) == len(ref), (len(cpp), len(ref))
tol = {(18, False): 1e-4, (18, True): 1e-3, (48, False): 1e-5, (48, True): 3e-4}
worst = {}
worst_em = 0.0
n_val = n_kind = bad_em = bad_ref = 0
for v, row in zip(cpp, ref):
    c, r, k_all = int(row[0]), int(row[1]), int(row[2])
    min_ratio = float(row[3])
    rv = [float(t) for t in row[4:4 + k_all]]
    em = [float(t) for t in row[4 + k_all:4 + 2 * k_all]]
    assert len(v) == k_all, (c, r)
    band = "increases of at least 10%" if min_ratio >= 0.1 else "smaller increases"
    for k in range(k_all):
        n_val += 1
        if not (kind(v[k]) == kind(rv[k]) == kind(em[k])):
            n_kind += 1
            if n_kind <= 5:
                print("kind mismatch: case %d r %d look %d: C++ %r reference %r emulation %r"
                      % (c, r, k + 1, v[k], rv[k], em[k]))
            continue
        if kind(v[k]) != "num":
            continue
        d_em = abs(v[k] - em[k])
        d_ref = abs(v[k] - rv[k])
        worst_em = max(worst_em, d_em)
        large = rv[k] >= 4.5
        key = (r, band, large)
        worst[key] = max(worst.get(key, 0.0), d_ref)
        bad_em += d_em > 1e-10
        if d_ref > tol[(r, large)]:
            bad_ref += 1
            if bad_ref <= 5:
                print("difference from the reference: case %d r %d look %d: C++ %.12g "
                      "reference %.12g" % (c, r, k + 1, v[k], rv[k]))
print("%d bounds; kind mismatches %d; largest |C++ - emulation| = %.2e" % (n_val, n_kind, worst_em))
for key in sorted(worst):
    r, band, large = key
    print("  largest |C++ - reference|, r = %d, %s, bounds %s 4.5: %.2e"
          % (r, band, ">=" if large else "<", worst[key]))
print("failures: kind %d, emulation %d, reference %d" % (n_kind, bad_em, bad_ref))
sys.exit(1 if (n_kind or bad_em or bad_ref) else 0)
