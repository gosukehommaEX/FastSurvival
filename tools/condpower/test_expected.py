"""Expected values of tests/testthat/test-condpower_fast.R, by the independent
recursion of cp_reference.py (fine uniform grid) and, with one later look, by
the normal probability. Writes test_expected_output.txt with the R vectors
that fill the placeholders @@name@@ of test-condpower_fast.R.in."""
import numpy as np
from scipy import stats
from cp_reference import reference

# The data of the test: four trials, looks at 100, 200 and 300 events
z1 = np.array([1.2, -0.3, 2.0, 4.5])        # benefit-positive statistics at look 1
z2 = np.array([1.8, 0.5, 2.2, 5.0])         # at look 2
d1 = np.array([100.0, 100.0, 103.0, 100.0])  # events at look 1
d2 = np.array([200.0, 200.0, 201.0, 200.0])  # events at look 2
upper = np.array([3.7, 2.5, 2.0])
lower = np.array([-0.2, 0.6, 2.0])
lo_nb = np.array([-np.inf, 2.0])
out = {}

def rvec(x):
    return "c(" + ", ".join("NA" if v is None else repr(float(v)) for v in x) + ")"

def look1(theta_fun, events=(200.0, 300.0)):
    b, nb = [], []
    for i in range(3):                       # trial 4 crossed the efficacy bound
        th = theta_fun(i)
        b.append(reference(z1[i], d1[i], np.array(events), th, lower[1:], upper[1:]))
        nb.append(reference(z1[i], d1[i], np.array(events), th, lo_nb, upper[1:]))
    return b, nb

out["trend_b"], out["trend_nb"] = look1(lambda i: z1[i] / np.sqrt(d1[i]))
out["hr_b"], out["hr_nb"] = look1(lambda i: -np.log(0.75) * 0.5)
p = np.array([2.0, 1.0]) / 3
out["hr21_b"], out["hr21_nb"] = look1(lambda i: -np.log(0.75) * np.sqrt(p[0] * p[1]))
out["null_b"], out["null_nb"] = look1(lambda i: 0.0)
out["ev_b"], out["ev_nb"] = look1(lambda i: z1[i] / np.sqrt(d1[i]), events=(210.0, 320.0))
out["trend_hr"] = [np.exp(-z1[i] / np.sqrt(0.25 * d1[i])) for i in range(4)]
# Look 2: one later look (300 events), normal probability
lk2 = []
for i in range(3):
    th = z2[i] / np.sqrt(d2[i])
    dd = 300.0 - d2[i]
    b = upper[2] * np.sqrt(300.0) - z2[i] * np.sqrt(d2[i])
    lk2.append(stats.norm.sf((b - th * dd) / np.sqrt(dd)))
out["look2_trend"] = lk2
with open("test_expected_output.txt", "w") as f:
    for k, v in out.items():
        f.write("%s = %s\n" % (k, rvec(v)))
print(open("test_expected_output.txt").read())
