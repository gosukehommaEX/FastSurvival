"""Independent reference of the closed combination test of combtest_fast().

Written from the papers and from the source of rpact 5.0.0 (tag v5.0.0 on
GitHub, R/f_analysis_multiarm.R: .performClosedCombinationTest()), not from
the R code of FastSurvival. One simulated trial is processed at a time, with
plain loops over the looks, the hypotheses and the intersections
(itertools), so that it does not share the vectorized formulation of R.

- Stage-wise statistics (Wassmer 2006, equation 3.2): the increment
  (sqrt(d_k) Z_k - sqrt(d_{k-1}) Z_{k-1}) / sqrt(d_k - d_{k-1}), with the first
  statistic at the first look; a statistic that cannot be computed (missing
  value, or no new events) gets the p-value 1, that is the statistic
  -Phi^-1(1 - 1e-100) (the truncation below), so that the stage adds no
  evidence against the null hypothesis. Without closed testing, the
  stage-wise and the combined statistics of such a look are missing.
- Stage-wise p-value 1 - Phi(Z_(k)).
- Intersection p-values over the hypotheses of the intersection selected at
  the look (Bauer and Kieser 1999): Bonferroni min(1, h min p), Simes
  min_j h p_(j) / j (Simes 1986), Sidak 1 - (1 - min p)^h, and Dunnett with
  the product correlation lambda_i lambda_j, lambda_i = sqrt(r_i / (1 + r_i))
  (Dunnett 1955), by adaptive quadrature of the one-dimensional integral.
- Inverse normal combination (Lehmacher and Wassmer 1999; Wassmer 2006,
  equation 3.1) of Phi^-1(1 - p), truncated at +-Phi^-1(1 - 1e-100) as in
  rpact.
- An intersection is rejected at the first look at which its combined
  statistic reaches the bound and stays rejected; an intersection without a
  selected hypothesis at a look is not tested at that look or later.
- A hypothesis is rejected at look k if every intersection that contains it
  has been rejected at look k or before (checked look by look, as in rpact).
"""
import itertools
import math
from fractions import Fraction

from scipy import integrate, stats

QMAX = stats.norm.isf(1e-100)


def stage_statistics(z, d, increments):
    """Stage-wise statistics of one hypothesis of one trial.

    z: statistics of the looks on the benefit-positive scale (None if missing);
    d: events of the looks (None if missing). Returns (values, missing flags).
    """
    out, miss = [], []
    for k in range(len(z)):
        if not increments or k == 0:
            ok = z[k] is not None
            out.append(z[k] if ok else -QMAX)
            miss.append(not ok)
            continue
        ok = (z[k] is not None and z[k - 1] is not None and d[k] is not None
              and d[k - 1] is not None and d[k - 1] >= 0 and d[k] > d[k - 1])
        if ok:
            out.append((math.sqrt(d[k]) * z[k] - math.sqrt(d[k - 1]) * z[k - 1])
                       / math.sqrt(d[k] - d[k - 1]))
        else:
            out.append(-QMAX)
        miss.append(not ok)
    return out, miss


def dunnett_upper(c, lam):
    """P(max_i X_i > c), X ~ N(0, R), R_ij = lam_i lam_j (i != j)."""
    if len(lam) == 1:
        return stats.norm.sf(c)
    s = [math.sqrt(1.0 - l * l) for l in lam]

    def f(x):
        lp = sum(stats.norm.logcdf((c - l * x) / si) for l, si in zip(lam, s))
        return stats.norm.pdf(x) * -math.expm1(lp)

    v, _ = integrate.quad(f, -math.inf, math.inf, epsabs=1e-15, epsrel=1e-13, limit=500)
    return v


def intersection_p(ps, zs, lams, test):
    """p-value of an intersection from the stage-wise values of its tested hypotheses."""
    h = len(ps)
    if test == "bonferroni":
        return min(1.0, h * min(ps))
    if test == "simes":
        s = sorted(ps)
        return min(h * s[j] / (j + 1) for j in range(h))
    if test == "sidak":
        # exact rational arithmetic, so that the reference has no cancellation
        return float(1 - (1 - Fraction(min(ps))) ** h)
    if test == "dunnett":
        return dunnett_upper(max(zs), lams)
    raise ValueError(test)


def to_z(p):
    if p <= 0:
        return QMAX
    if p >= 1:
        return -QMAX
    return min(max(stats.norm.isf(p), -QMAX), QMAX)


def closed_test(stage_z, selected, w, upper, test, alloc=None):
    """Closed combination test of one trial.

    stage_z[j][k]: stage-wise statistic of hypothesis j at look k;
    selected[k][j]: whether hypothesis j is selected at look k.
    Returns (look of rejection of each hypothesis or None, details), where the
    details list (intersection tuple, look, number tested, p, combined
    statistic, rejected by then) in the order of the intersections of
    increasing bit pattern and of the looks.
    """
    m = len(stage_z)
    K = len(w)
    lam = None
    if test == "dunnett":
        r = alloc if alloc is not None else [1.0] * m
        lam = [math.sqrt(x / (1.0 + x)) for x in r]
    subsets = []
    for size in range(1, m + 1):
        subsets.extend(itertools.combinations(range(m), size))
    subsets.sort(key=lambda t: sum(2 ** i for i in t))
    first = {}
    details = []
    for I in subsets:
        hist = []
        rej_at = None
        for k in range(K):
            tested = [i for i in I if selected[k][i]]
            if tested and all(v is not None for v in hist):
                ps = [stats.norm.sf(stage_z[i][k]) for i in tested]
                zs = [stage_z[i][k] for i in tested]
                lams = [lam[i] for i in tested] if lam is not None else None
                p = intersection_p(ps, zs, lams, test)
                hist.append(to_z(p))
                num = sum(w[i] * hist[i] for i in range(k + 1))
                comb = num / math.sqrt(sum(w[i] ** 2 for i in range(k + 1)))
                if rej_at is None and comb >= upper[k]:
                    rej_at = k
            else:
                p = None
                comb = None
                hist.append(None)
            details.append((I, k, len(tested), p, comb, rej_at is not None))
        first[I] = rej_at
    rejected = []
    for j in range(m):
        look = None
        for k in range(K):
            if all(first[I] is not None and first[I] <= k for I in subsets if j in I):
                look = k
                break
        rejected.append(look)
    return rejected, details


def combined_statistics(stage_z, w, miss):
    """Combined statistic of one hypothesis at every look (no closed testing).

    miss[k]: whether the stage-wise statistic of look k could not be computed;
    the combined statistic of such a look is missing (None), and the later
    looks combine the statistic -QMAX of that stage.
    """
    out = []
    for k in range(len(w)):
        if miss[k]:
            out.append(None)
            continue
        out.append(sum(w[i] * stage_z[i] for i in range(k + 1))
                   / math.sqrt(sum(w[i] ** 2 for i in range(k + 1))))
    return out
