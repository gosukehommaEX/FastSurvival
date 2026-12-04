"""Expected values of the test of tests/testthat/test-condpower_fast.R with
three later looks (added after the independent review, round 7): the
conditional power at look 1 of two trials with looks at 100, 200, 300 and 400
events, with and without the futility bounds of the later looks. Computed by
a recursion on the score scale S(d) = theta d + B(d) with
scipy.integrate.quad, independently of the grid of src/condpower_algo.h and
of cp_reference.py. Writes test_expected_three_later_output.txt."""
import math
from scipy import integrate, stats

d = [100.0, 200.0, 300.0, 400.0]      # events at the looks
up = [3.5, 2.8, 2.4, 2.0]             # efficacy bounds (benefit-positive scale)
lo = [-0.5, 0.2, 0.8, 2.0]            # futility bounds
z1 = [1.2, 0.4]                       # benefit-positive statistics at look 1


def cond_power(z, theta, binding):
    """Probability of crossing an efficacy bound at a later look before
    falling below a futility bound (binding) or at any later look."""
    def f(k, s):
        # From the score s at look k - 1: crossing at look k or later
        dl = d[k] - d[k - 1]
        m = s + theta * dl
        sd = math.sqrt(dl)
        uk = up[k] * math.sqrt(d[k])
        p = stats.norm.sf((uk - m) / sd)
        if k == len(d) - 1:
            return p
        lk = (lo[k] if binding else -math.inf) * math.sqrt(d[k])
        a = max(lk, m - 12 * sd)
        g = lambda x: stats.norm.pdf((x - m) / sd) / sd * f(k + 1, x)
        val, _ = integrate.quad(g, a, uk, epsabs=1e-13, epsrel=1e-12, limit=200)
        return p + val
    return f(1, z * math.sqrt(d[0]))


theta = {"trend": [z / math.sqrt(d[0]) for z in z1],
         "hr": [-math.log(0.75) * 0.5] * 2,   # alloc c(1, 1): sqrt(p0 p1) = 0.5
         "null": [0.0, 0.0]}


def rvec(x):
    return "c(" + ", ".join(repr(float(v)) for v in x) + ")"


with open("test_expected_three_later_output.txt", "w") as out:
    for u in ("trend", "hr", "null"):
        b = [cond_power(z, th, True) for z, th in zip(z1, theta[u])]
        nb = [cond_power(z, th, False) for z, th in zip(z1, theta[u])]
        out.write("%s_b = %s\n" % (u, rvec(b)))
        out.write("%s_nb = %s\n" % (u, rvec(nb)))
print(open("test_expected_three_later_output.txt").read())
