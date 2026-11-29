"""Compares the output of harness.cpp with cases_ref.txt: the C++ code must
equal the Python emulation of the same grid (1e-12), and differ from the
reference on the fine uniform grid by at most 1e-6 (r = 18) and by the same
bound scaled by r^-4, the rate of the error of the grid, for r = 48
((18 / 48)^4 1e-6 = 2e-8).
Usage: python3 compare.py <harness output> ; exit status 1 on a failure."""
import sys
cpp = [float(x) for x in open(sys.argv[1])]
ref = [line.split() for line in open("cases_ref.txt")]
assert len(cpp) == len(ref), (len(cpp), len(ref))
tol = {18: 1e-6, 48: 1e-6 * (18 / 48) ** 4}
worst_em, worst_ref, bad = 0.0, {18: 0.0, 48: 0.0}, 0
for v, (c, r, rv, em) in zip(cpp, ref):
    r = int(r); rv = float(rv); em = float(em)
    worst_em = max(worst_em, abs(v - em))
    worst_ref[r] = max(worst_ref[r], abs(v - rv))
    bad += abs(v - em) > 1e-12 or abs(v - rv) > tol[r]
print("%d values; largest |C++ - Python emulation| = %.2e; largest |C++ - reference|: "
      "r = 18 %.2e, r = 48 %.2e; failures %d" % (len(cpp), worst_em, worst_ref[18],
                                                 worst_ref[48], bad))
sys.exit(1 if bad else 0)
