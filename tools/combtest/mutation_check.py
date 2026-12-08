"""Self-check of the expected values of test-combtest_fast.R.

Each changed copy of combtest_reference.py makes one error that an
implementation of combtest_fast() could make. The script runs
test_expected.py with each copy and counts the values of its output that
differ from those of the correct reference (test_expected_output.txt). Every
copy must change some values, so that the tests that compare with these
values would detect the error.

Run from this folder: python3 -B mutation_check.py > mutation_output.txt
"""
import io
import os
import sys
import types
import contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = open(os.path.join(HERE, "combtest_reference.py"), encoding="utf-8").read()
TEST = open(os.path.join(HERE, "test_expected.py"), encoding="utf-8").read()
EXPECTED = open(os.path.join(HERE, "test_expected_output.txt"), encoding="utf-8").read()

MUTATIONS = [
    ("M1 a hypothesis is rejected only when all its intersections are rejected at the same look",
     "if all(first[I] is not None and first[I] <= k for I in subsets if j in I):",
     "if all(any(d[0] == I and d[1] == k and d[4] is not None and d[4] >= upper[k]"
     " for d in details) for I in subsets if j in I):"),
    ("M2 Bonferroni counts the hypotheses of the intersection that are not selected",
     "return min(1.0, h * min(ps))",
     "return min(1.0, h_all * min(ps))"),
    ("M3 increment divided by the root of all events instead of the new events",
     "/ math.sqrt(d[k] - d[k - 1]))",
     "/ math.sqrt(d[k]))"),
    ("M4 combination divided by the root of the sum of all squared weights",
     "comb = num / math.sqrt(sum(w[i] ** 2 for i in range(k + 1)))",
     "comb = num / math.sqrt(sum(x ** 2 for x in w))"),
    ("M5 Simes without sorting the p-values",
     "s = sorted(ps)",
     "s = list(ps)"),
    ("M6 Dunnett correlation from the share of the control",
     "lam = [math.sqrt(x / (1.0 + x)) for x in r]",
     "lam = [math.sqrt(1.0 / (1.0 + x)) for x in r]"),
    ("M7 selection ignored: all hypotheses tested at every look",
     "tested = [i for i in I if selected[k][i]]",
     "tested = list(I)"),
    ("M8 no truncation of the normal quantile (large statistics)",
     "return min(max(stats.norm.isf(p), -QMAX), QMAX)",
     "return stats.norm.isf(p)"),
    ("M9 p-value 1 gives the statistic -QMAX only through the truncation of isf",
     "    if p >= 1:\n        return -QMAX\n",
     "    if p >= 1:\n        return -math.inf\n"),
    ("M10 an intersection without a selected hypothesis is tested with p = 1",
     "if tested and all(v is not None for v in hist):",
     "if True:"),
    ("M11 a statistic that cannot be computed is 0 (p-value 0.5) instead of getting the p-value 1",
     "            out.append(-QMAX)\n        miss.append(not ok)\n    return out, miss",
     "            out.append(0.0)\n        miss.append(not ok)\n    return out, miss"),
]


def run_with(src):
    mod = types.ModuleType("combtest_reference")
    mod.__dict__["__file__"] = os.path.join(HERE, "combtest_reference.py")
    exec(compile(src, "combtest_reference_mutated.py", "exec"), mod.__dict__)
    sys.modules["combtest_reference"] = mod
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            exec(compile(TEST, "test_expected.py", "exec"), {"__name__": "__main__", "__file__":
                                                            os.path.join(HERE, "test_expected.py")})
        return buf.getvalue(), None
    except Exception as e:  # an error also counts as detected
        return buf.getvalue(), repr(e)
    finally:
        del sys.modules["combtest_reference"]


def values(text):
    out = {}
    for line in text.splitlines():
        if ": " in line:
            k, v = line.split(": ", 1)
            out[k] = v.split(" ")
    return out


def count_diff(a, b):
    n = 0
    for k, va in a.items():
        if k == "case1.min_gap":
            continue
        vb = b.get(k)
        if vb is None or len(vb) != len(va):
            n += len(va)
            continue
        for x, y in zip(va, vb):
            if x == y:
                continue
            if "NA" in (x, y) or x in ("TRUE", "FALSE") or y in ("TRUE", "FALSE"):
                n += 1
                continue
            try:
                fx, fy = float(x), float(y)
            except ValueError:
                n += 1
                continue
            if not (abs(fx - fy) <= 1e-9 * max(1.0, abs(fx))):
                n += 1
    return n


base = values(EXPECTED)
own, err = run_with(SRC)
assert err is None, err
print("unchanged copy: differing values", count_diff(base, values(own)))
all_ok = True
for name, old, new in MUTATIONS:
    assert SRC.count(old) == 1, name
    src = SRC.replace(old, new)
    if name.startswith("M2"):
        src = src.replace('def intersection_p(ps, zs, lams, test):',
                          'def intersection_p(ps, zs, lams, test, h_all=None):', 1)
        src = src.replace('    h = len(ps)\n    if test == "bonferroni":',
                          '    h = len(ps)\n    h_all = h_all or h\n    if test == "bonferroni":', 1)
        src = src.replace('p = intersection_p(ps, zs, lams, test)',
                          'p = intersection_p(ps, zs, lams, test, len(I))', 1)
    out, err = run_with(src)
    n = count_diff(base, values(out))
    detected = n > 0 or err is not None
    all_ok = all_ok and detected
    print(f"{name}: differing values {n}" + (f", error {err}" if err else "")
          + ("" if detected else "  NOT DETECTED"))
print("all changed copies detected:", all_ok)
