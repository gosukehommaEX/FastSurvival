"""Check of the explanation of the differences between graphtest_fast() and
lrstat::fseqbon() 0.3.4 for D1 of validate_graph.R (2026-11-29, third run).

Emulates fseqbon() with lookback = FALSE as read in lrstat 0.3.4
(src/multiplicity.cpp, src/generic_design.cpp): for PFS, which has no look
at analysis 3, the information and spending times passed to getBoundcpp()
contain a missing value, so that getBoundcpp() uses equally spaced values
with the current look as the last one; when the weight of a hypothesis has
not changed since its bounds were last computed, the earlier bounds are kept
and only the bound at the current look is solved from the spending time of
the look (1 for the last look of PFS). OS has looks at all analyses and gets
the correct bounds. The decisions of lrstat are rebuilt from
validate_graph_mismatches.csv (the differing trials) and the Python
reference (the other trials, where graphtest_fast() agrees with lrstat and
with the reference), and compared with the emulation.
Self-check: with the correct bounds for PFS (--correct), the emulation must
agree with the reference in every trial and differ from lrstat in the trials
where lrstat differs from the reference.
Usage: python3 -B lrstat_d1_emulation.py <reference folder> <mismatches.csv>
       [--correct]
"""
import sys, os, csv, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "dcs_port", "py"))
import numpy as np
from scipy import stats, optimize
import gsref

ref, mis_path = sys.argv[1], sys.argv[2]
correct = "--correct" in sys.argv[3:]
alpha = 0.025
z = {int(r["sim"]): [float(r["z%d" % c]) for c in range(1, 6)]
     for r in csv.DictReader(open(os.path.join(ref, "graph_z.csv"))) if r["design"] == "D1"}
py = {int(r["sim"]): (int(r["a1"]), int(r["a2"]), int(r["fut"]))
      for r in csv.DictReader(open(os.path.join(ref, "graph_reference_decisions.csv")))
      if r["design"] == "D1" and r["look_back"] == "0"}
lr = dict(py)
for r in csv.DictReader(open(mis_path)):
    if r["source"] == "lrstat" and r["design"] == "D1" and r["look_back"] == "FALSE" \
            and r["set"] == "shared":
        lr[int(r["sim"])] = tuple(int(v) for v in r["reference"].split())

def pocock_eq(level, n):
    """Pocock type bounds of lrstat for n equally spaced looks at the level."""
    return gsref.bounds([(i + 1) / n for i in range(n)], level, "Pocock", ngrid=2001)

def solve_last(prefix, t, cum):
    """Bound at the last look of t given the earlier bounds and the cumulative
    error cum (upper bound 8 when the earlier looks already spend cum)."""
    k = len(t)
    def f(c):
        u = list(prefix) + [c]
        pu, _ = gsref.Recursion(t, ngrid=2001).probs([-math.inf] * k, u)
        return pu.sum() - cum
    if f(8.0) > 0:
        return 8.0
    return optimize.brentq(f, -8.0, 8.0, xtol=1e-12)

os_info = [0.4, 0.7, 1.0]
os_cache = {}
def os_bound(level, look):
    if level not in os_cache:
        os_cache[level] = gsref.bounds(os_info, level, "OF", ngrid=2001)
    return os_cache[level][look]

def emulate(zz):
    # columns: PFS look 1 (analysis 1), PFS look 2 (analysis 2), OS looks 1-3
    w = [0.8, 0.2]
    active = [True, True]
    rej = [0, 0]
    pfs_pre = None  # (weight, bounds) last computed for PFS
    for a in (1, 2, 3):
        while True:
            hit = None
            for j in (0, 1):
                if not active[j] or w[j] < 1e-8:
                    continue
                if j == 0:
                    if a > 2:
                        continue
                    lev = alpha * w[0]
                    if correct:
                        b = gsref.bounds([0.6, 1.0], lev, "Pocock", ngrid=2001)
                    elif pfs_pre is None or pfs_pre[0] != w[0]:
                        b = pocock_eq(lev, a)          # equally spaced, current look last
                    else:
                        b = list(pfs_pre[1][:a - 1]) + [
                            solve_last(pfs_pre[1][:a - 1], [0.6, 1.0][:a],
                                       lev * gsref.spend([[0.6, 1.0][a - 1]], 1, "Pocock")[0])]
                    pfs_pre = (w[0], b)
                    bound, zc = b[a - 1], zz[a - 1]
                else:
                    bound, zc = os_bound(alpha * w[1], a - 1), zz[1 + a]
                if zc >= bound:
                    hit = j
                    break
            if hit is None:
                break
            rej[hit] = a
            active[hit] = False
            other = 1 - hit
            if active[other]:
                w[other] += w[hit]  # full recycling
            w[hit] = 0.0
    # futility on PFS at analysis 1 (bound 0.3), applied afterwards
    fut = 0
    if (rej[0] == 0 or rej[0] > 1) and zz[0] < 0.3:
        fut = 1
        rej = [v if v <= 1 else 0 for v in rej]
    return (rej[0], rej[1], fut)

n_same = 0
diff = []
for s in sorted(z):
    e = emulate(z[s])
    if e == lr[s]:
        n_same += 1
    else:
        diff.append((s, e, lr[s], py[s]))
n_mis = sum(1 for s in z if lr[s] != py[s])
print("D1, lookback = FALSE, shared set: %d trials, lrstat differs from the reference in %d"
      % (len(z), n_mis))
n_ref = sum(1 for s in z if emulate(z[s]) == py[s])
print("%s agrees with lrstat in %d and with the reference in %d of %d trials"
      % ("emulation with the correct bounds of PFS" if correct else "emulation of lrstat 0.3.4",
         n_same, n_ref, len(z)))
for d in diff[:10]:
    print("  sim %d: emulation %s, lrstat %s, reference %s, z %s" % (d[0], d[1], d[2], d[3], z[d[0]]))
