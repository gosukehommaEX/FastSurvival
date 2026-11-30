"""Check of the one-dimensional integral of the Dunnett probabilities.

P(max_i X_i > c) with corr(X_i, X_j) = lambda_i lambda_j is computed in
combtest_reference.py by adaptive quadrature of
int phi(x) [1 - prod_i Phi((c - lambda_i x) / sqrt(1 - lambda_i^2))] dx.
This script compares it with the multivariate normal distribution function
of scipy (randomized quasi-Monte Carlo of Genz, a different method) for the
probabilities of case 4 of test_expected.py, and with the Gauss-Hermite rule
of 128 points used by FastSurvival (nodes and weights from the eigenvalues
of the Jacobi matrix, as in R/dot-gauss_hermite.R).

Run from this folder: python3 -B dunnett_check.py > dunnett_check_output.txt
"""
import math
import os
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import combtest_reference as ref  # noqa: E402

r = [1.0, 2.0, 0.5, 3.0]
lam = [math.sqrt(x / (1 + x)) for x in r]
c_all = [-1.0, 0.0, 0.7, 1.5, 1.96, 2.4, 3.1, 4.0, 5.5]
sel_all = [[1, 1, 1, 1], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0], [1, 1, 0, 0], [0, 1, 1, 1],
           [1, 1, 1, 1], [1, 0, 0, 1], [1, 1, 1, 0]]

q = 128
J = np.zeros((q, q))
b = np.sqrt(np.arange(1, q))
J[np.arange(q - 1), np.arange(1, q)] = b
J[np.arange(1, q), np.arange(q - 1)] = b
vals, vecs = np.linalg.eigh(J)
x_gh, w_gh = vals, vecs[0, :] ** 2

worst_mvn, worst_gh = 0.0, 0.0
for c, s in zip(c_all, sel_all):
    lm = np.array([lam[i] for i in range(4) if s[i] == 1])
    quad = ref.dunnett_upper(c, list(lm))
    h = len(lm)
    if h > 1:
        R = np.outer(lm, lm)
        np.fill_diagonal(R, 1.0)
        mvn = 1.0 - stats.multivariate_normal.cdf(np.full(h, c), mean=np.zeros(h), cov=R,
                                                   abseps=1e-12, releps=1e-12, maxpts=10 ** 7,
                                                   rng=np.random.default_rng(1))
    else:
        mvn = stats.norm.sf(c)
    sd = np.sqrt(1.0 - lm ** 2)
    lp = np.sum(stats.norm.logcdf((c - lm[:, None] * x_gh[None, :]) / sd[:, None]), axis=0)
    gh = float(np.sum(w_gh * -np.expm1(lp))) if h > 1 else stats.norm.sf(c)
    worst_mvn = max(worst_mvn, abs(quad - mvn))
    worst_gh = max(worst_gh, abs(quad - gh))
    print(f"c {c:5.2f} hypotheses {h}: quad {quad:.15e} mvn {mvn:.15e} gh128 {gh:.15e}")
print("largest difference quad - mvn:", worst_mvn)
print("largest difference quad - gh128:", worst_gh)
