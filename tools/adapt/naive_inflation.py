"""Expected type I errors of part (c) of inst/validation/validate_adapt.R
under the normal approximation of the log-rank statistics with independent
increments (FastSurvival 2.1.0, M4e).

The self-checks of part (c) require that two invalid tests exceed the limit
alpha + 4 sqrt(alpha (1 - alpha) / nsim) of the valid tests: the test of the
pooled log-rank statistic after a change of the number of events, and the
test of the selected arm without an adjustment for the selection. This
script computes their expected type I errors, to show that the limit is
exceeded by a margin that the Monte Carlo error of the validation cannot
hide, and the expected error of the valid combination tests (alpha).

Design of the bounds: one-sided alpha 0.025, Lan-DeMets O'Brien-Fleming type
spending at the information fractions 0.5 and 1, computed here with scipy
(not with FastSurvival or rpact).

c1. Two groups, 100 events at the interim analysis, 200 planned in total;
    the stage-wise statistic of the second stage is standard normal under
    the null hypothesis, whatever the number of events of that stage.
    Rule P (promising zone, Mehta and Pocock 2011): the conditional power
    under the trend in [0.36, 0.8) gives 300 events in total, otherwise
    200. Rule I: z1 in [1.5, c1) gives 110 events in total, otherwise 400.
    The pooled statistic at the final analysis is
    (sqrt(100) z1 + sqrt(D - 100) z2) / sqrt(D).
c2. Three arms and a shared control, 1:1:1:1, 100 events in all the groups
    at the interim analysis (about 50 per comparison), the arm with the
    largest statistic selected, 100 more events of the selected arm and the
    control. The statistics of the three comparisons at the interim analysis
    have correlation 0.5. Without an adjustment the selected arm is tested
    alone: (i) with the inverse normal combination of its stage-wise
    statistics and the bounds; (ii) with its pooled statistic; (iii) with
    the Fisher combination test whose critical values are those of the alpha
    spending of Lan-DeMets Pocock type (closed form for two looks with equal
    exponents). Monte Carlo with 4 million draws of the normal approximation.

Run: python3 -B naive_inflation.py > naive_inflation_output.txt
"""

import numpy as np
from scipy import integrate, optimize, stats

ALPHA = 0.025
NSIM = 100000


def obf_bounds(alpha, t1):
    """Lan-DeMets O'Brien-Fleming type bounds at the fractions t1 and 1."""
    a1 = 2.0 - 2.0 * stats.norm.cdf(stats.norm.ppf(1.0 - alpha / 2.0) / np.sqrt(t1))
    c1 = stats.norm.isf(a1)
    rho = np.sqrt(t1)
    bvn = stats.multivariate_normal(mean=[0.0, 0.0], cov=[[1.0, rho], [rho, 1.0]])

    def excess(c2):
        # P(Z1 < c1, Z2 >= c2) - (alpha - a1)
        p = stats.norm.cdf(c1) - bvn.cdf([c1, c2])
        return p - (alpha - a1)

    c2 = optimize.brentq(excess, 1.0, 3.0, xtol=1e-12)
    return c1, c2, a1


def naive_error(c1, c2, d1, total_of_z1):
    """Type I error of the pooled statistic when the total number of events
    depends on z1 (no early stop below c1)."""
    def integrand(z1):
        d = total_of_z1(z1)
        inc = d - d1
        thr = (c2 * np.sqrt(d) - np.sqrt(d1) * z1) / np.sqrt(inc)
        return stats.norm.pdf(z1) * stats.norm.sf(thr)
    breaks = [-1.0, 0.0, 1.0, 1.2, 1.5, 1.8, 2.0]
    val = integrate.quad(integrand, -9.0, c1, points=breaks, limit=500,
                         epsabs=1e-12, epsrel=1e-10)[0]
    return stats.norm.sf(c1) + val


def combination_error(c1, c2, w1, w2):
    """Type I error of the inverse normal combination with fixed weights."""
    def integrand(z1):
        thr = (c2 * np.sqrt(w1 ** 2 + w2 ** 2) - w1 * z1) / w2
        return stats.norm.pdf(z1) * stats.norm.sf(thr)
    val = integrate.quad(integrand, -9.0, c1, limit=500, epsabs=1e-12, epsrel=1e-10)[0]
    return stats.norm.sf(c1) + val


def cp_trend(z1, c2, d1, inc):
    """Conditional power under the trend of the combination test with the
    planned weights (equal, as d1 = inc)."""
    theta = z1 / np.sqrt(d1)
    return stats.norm.sf(c2 * np.sqrt(2.0) - z1 - theta * np.sqrt(inc))


def main():
    c1, c2, a1 = obf_bounds(ALPHA, 0.5)
    limit = ALPHA + 4.0 * np.sqrt(ALPHA * (1.0 - ALPHA) / NSIM)
    se = np.sqrt(ALPHA * (1.0 - ALPHA) / NSIM)
    print("Bounds (Lan-DeMets O'Brien-Fleming, alpha 0.025, fractions 0.5 and 1): "
          f"c1 = {c1:.10f}, c2 = {c2:.10f}; alpha spent at look 1: {a1:.3e}")
    print(f"Limit of part (c) with nsim = {NSIM}: alpha + 4 SE = {limit:.5f} (SE {se:.6f})")
    print()

    w = np.sqrt(0.5)
    print("c1. Two groups, 100 events at the interim analysis")
    print(f"  combination test (weights sqrt(0.5), sqrt(0.5)), any rule: {combination_error(c1, c2, w, w):.6f}")
    zone = [z for z in np.linspace(0.0, 3.0, 30001) if 0.36 <= cp_trend(z, c2, 100, 100) < 0.8]
    print(f"  promising zone of rule P in z1: [{min(zone):.4f}, {max(zone):.4f}]")
    rule_p = naive_error(c1, c2, 100, lambda z: 300 if 0.36 <= cp_trend(z, c2, 100, 100) < 0.8 else 200)
    rule_i = naive_error(c1, c2, 100, lambda z: 110 if 1.5 <= z < c1 else 400)
    fixed = naive_error(c1, c2, 100, lambda z: 200)
    print(f"  pooled statistic, no change (200 events): {fixed:.6f}")
    print(f"  pooled statistic, rule P: {rule_p:.6f} ({(rule_p - limit) / se:+.1f} SE from the limit)")
    print(f"  pooled statistic, rule I: {rule_i:.6f} ({(rule_i - limit) / se:+.1f} SE from the limit)")
    print()

    rng = np.random.default_rng(20261130)
    m = 4_000_000
    # Interim statistics of the three comparisons: shared control, correlation 0.5.
    zc = rng.standard_normal(m)
    za = rng.standard_normal((m, 3))
    z1 = (za - zc[:, None]) / np.sqrt(2.0)
    best = z1.max(axis=1)
    z2 = rng.standard_normal(m)  # stage-wise statistic of the selected comparison
    comb = (w * best + w * z2) / np.sqrt(2.0 * w ** 2)
    unadj_comb = np.mean((best >= c1) | (comb >= c2))
    d1_pair, inc = 50.0, 100.0
    pooled = (np.sqrt(d1_pair) * best + np.sqrt(inc) * z2) / np.sqrt(d1_pair + inc)
    unadj_pooled = np.mean((best >= c1) | (pooled >= c2))
    mc_se = np.sqrt(unadj_comb * (1.0 - unadj_comb) / m)
    print("c2. Three arms and a control, selection of the best arm, global null hypothesis")
    print(f"  selected arm alone, combination test: {unadj_comb:.5f} (Monte Carlo SE {mc_se:.5f}; "
          f"{(unadj_comb - limit) / se:+.1f} SE from the limit)")
    print(f"  selected arm alone, pooled statistic: {unadj_pooled:.5f} "
          f"({(unadj_pooled - limit) / se:+.1f} SE from the limit)")

    # (iii) Fisher combination test with the alpha spending of Lan-DeMets
    # Pocock type at the fractions 0.5 and 1 (exponents 1 and 1): c1 = alpha_1
    # and, for E_i = -log(p_i) standard exponential, P(E_1 < b_1,
    # E_1 + E_2 >= b_2) = b_1 exp(-b_2), so that c2 = (alpha - alpha_1) / b_1.
    a1_p = ALPHA * np.log(1.0 + (np.e - 1.0) * 0.5)
    f1 = a1_p
    f2 = (ALPHA - a1_p) / (-np.log(a1_p))
    p_best = stats.norm.sf(best)
    p2 = stats.norm.sf(z2)
    unadj_fisher = np.mean((p_best <= f1) | (p_best * p2 <= f2))
    print(f"  Fisher critical values (Pocock type spending): c1 = {f1:.8f}, c2 = {f2:.8f}")
    print(f"  selected arm alone, Fisher combination test: {unadj_fisher:.5f} "
          f"({(unadj_fisher - limit) / se:+.1f} SE from the limit)")


if __name__ == "__main__":
    main()
