"""Expected bounds of the test of tests/testthat/test-graphtest_fast.R with
sf.eff = "HP" (added after the independent review, round 7), from the rule of
?graphtest_fast: the proportions of the level spent at the looks are those of
the initial level at every level. Two hypotheses with initial weights 0.5
(alpha 0.025, initial level 0.0125), two looks with information fractions
0.5 and 1 (correlation sqrt(0.5)), interim nominal p-value 0.001, so that the
proportion 0.001 / 0.0125 = 0.08 of each level is spent at look 1. The final
bound solves P(Z1 < b1, Z2 > b2) = level - spent at look 1 with the bivariate
normal distribution function of scipy. Writes test_expected_hp_output.txt."""
import math
from scipy import optimize, stats

rho = math.sqrt(0.5)
bvn = stats.multivariate_normal(mean=[0.0, 0.0], cov=[[1.0, rho], [rho, 1.0]])
prop1 = 0.001 / 0.0125


def bounds(level):
    a1 = prop1 * level
    b1 = stats.norm.isf(a1)
    f = lambda x: stats.norm.cdf(b1) - bvn.cdf([b1, x]) - (level - a1)
    b2 = optimize.brentq(f, -10.0, 10.0, xtol=1e-14)
    return b1, b2


def rvec(x):
    return "c(" + ", ".join(repr(float(v)) for v in x) + ")"


with open("test_expected_hp_output.txt", "w") as out:
    out.write("hp_0.0125 = %s\n" % rvec(bounds(0.0125)))
    out.write("hp_0.025 = %s\n" % rvec(bounds(0.025)))
print(open("test_expected_hp_output.txt").read())
