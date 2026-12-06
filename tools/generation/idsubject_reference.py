"""Independent reference of the subject-level rules of the illness-death model
of simdata_fast() (FastSurvival 2.1.0), written from the rules in ?simdata_fast
and the rule of switching from a calendar time of DesignComplexSurvival
(.os_avail(): before the follow-up time o = max(switch_start - entry, 0) a
subject does not switch at the intermediate event, and the switching hazard
after it starts at o).

The cumulative hazards are computed here from the hazards and the breakpoints
of the pieces, not from the precomputed tables of the C++ code.

The Gumbel copula of the latent times (gumbel.theta, added in 2.1.0) follows
the construction of Marshall and Olkin with the positive stable variable V
written in the form of Chambers, Mallows and Stuck with Theta = pi u - pi / 2
(the header uses the form of Kanter in u = pi u), computed with mpmath at 40
digits.
"""
import math

import mpmath

INF = math.inf


def cumhaz(x, haz, br):
    """Cumulative hazard at x of the pieces [0, br[0]), [br[0], br[1]), ..."""
    if not x > 0:
        return 0.0
    if math.isinf(x):
        return INF
    starts = [0.0] + list(br)
    ends = list(br) + [INF]
    total = 0.0
    for h, a, b in zip(haz, starts, ends):
        if x <= a:
            break
        if x < b:
            return total + h * (x - a)
        total += h * (b - a)
    return total


def invcum(t, haz, br):
    """Smallest x with cumhaz(x) = t; infinity when it is never reached."""
    if len(haz) == 1:
        return t / haz[0] if haz[0] > 0 else INF
    starts = [0.0] + list(br)
    ends = list(br) + [INF]
    acc = 0.0
    for k, (h, a, b) in enumerate(zip(haz, starts, ends)):
        last = k == len(haz) - 1
        seg = INF if last else h * (b - a)
        if last or t < acc + seg:
            return a + (t - acc) / h if h > 0 else INF
        acc += seg
    return INF


def after(start, e, pw):
    """Time on a clock given no event before the clock value start."""
    haz, br = pw
    return invcum(cumhaz(start, haz, br) + e, haz, br)


def gumbel_v(alpha, u01, es):
    """Positive stable V with E exp(-s V) = exp(-s^alpha), 0 < alpha < 1, from
    the uniform u01 and the unit exponential es: with Theta = pi u01 - pi / 2,
    V = sin(alpha (Theta + pi/2)) / cos(Theta)^(1/alpha)
        * (cos(Theta - alpha (Theta + pi/2)) / es)^((1 - alpha) / alpha);
    at u01 = 0 its limit alpha ((1 - alpha) / es)^((1 - alpha) / alpha)."""
    with mpmath.workdps(40):
        a = mpmath.mpf(alpha)
        b = (1 - a) / a
        e = mpmath.mpf(es)
        if u01 == 0.0:
            return a * ((1 - a) / e) ** b
        th = mpmath.pi * mpmath.mpf(u01) - mpmath.pi / 2
        return (mpmath.sin(a * (th + mpmath.pi / 2)) / mpmath.cos(th) ** (1 / a) *
                (mpmath.cos(th - a * (th + mpmath.pi / 2)) / e) ** b)


def gumbel(c, d):
    """Latent times with the Gumbel copula of parameter theta = c["gumbel_theta"]
    >= 1: H01(T01) = (e01 / V)^(1/theta), H02(T02) = (e02 / V)^(1/theta), with V
    from u_sw and e_osp (V = 1 for theta = 1). The first endpoint is
    min(T01, T02), the terminal endpoint T02; no switching."""
    th = c["gumbel_theta"]
    if th == 1.0:
        g01, g02 = d["e01"], d["e02"]
    else:
        alpha = 1.0 / th
        v = gumbel_v(alpha, d["u_sw"], d["e_osp"])
        with mpmath.workdps(40):
            g01 = float((mpmath.mpf(d["e01"]) / v) ** mpmath.mpf(alpha))
            g02 = float((mpmath.mpf(d["e02"]) / v) ** mpmath.mpf(alpha))
    t01 = after(0.0, g01, c["h01"])
    t02 = after(0.0, g02, c["h02"])
    if t02 <= t01:
        return (t02, t02, math.nan, 0, 0, False)
    return (t01, t02, math.nan, 1, 0, False)


def subject(c, d):
    """Latent times of one subject.

    c: dict with the pieces h01, h02, h12, h12s, h0s, h01s, h02s, h1s (each a
       pair (hazards, breakpoints)) and the flags pre, post, forward, same,
       censor, aft, sw.
    d: dict with the unit exponential draws e01, e02, e_osp, e_a, ..., e_f,
       the uniform u_sw, the dropout time dr, and o.
    Returns (e1, e2, switch_time, intermediate, switched, e1_censored).
    With c["gumbel_theta"] > 0 (the Gumbel copula), gumbel() gives the times.
    """
    if c.get("gumbel_theta", 0.0) > 0.0:
        return gumbel(c, d)
    t01 = after(0.0, d["e01"], c["h01"])
    t02 = after(0.0, d["e02"], c["h02"])
    dr = d["dr"]
    if c["pre"]:
        s0 = after(0.0, d["e_a"], c["h0s"])
        if s0 < t01 and s0 < t02 and s0 < dr:
            p = after(s0, d["e_b"], c["h01s"])
            q = after(s0, d["e_c"], c["h02s"])
            if p < q:
                # terminal event after the intermediate event, post-event clock
                if c["forward"]:
                    e2 = after(p, d["e_d"], c["h12s"])
                else:
                    e2 = p + after(0.0, d["e_d"], c["h12s"])
                return (p, e2, s0, 1, 1, bool(c["censor"]))
            return (q, q, s0, 0, 1, bool(c["censor"]))
    if t02 <= t01:
        return (t02, t02, math.nan, 0, 0, False)
    # Intermediate event at t01. A clock value v corresponds to the time since
    # randomization t01 + v (reset clock) or v (forward clock).
    fwd = c["forward"]
    u0 = t01 if fwd else 0.0
    o = d["o"]
    available = t01 >= o
    u = after(u0, d["e_osp"], c["h12"])        # terminal without switching
    sw_at = available and d["u_sw"] < c["sw"] and t01 <= dr
    switched, sw_time, v_end = 0, math.nan, u
    if sw_at:
        switched, sw_time = 1, t01
        if c["aft"] > 0:
            v_end = u0 + c["aft"] * (u - u0)
        elif fwd and c["same"]:
            v_end = after(u0, d["e_osp"], c["h12s"])
        else:
            v_end = u0 + after(0.0, d["e_osp"], c["h12s"])
    elif c["post"]:
        # The switching hazard starts at the later of the intermediate event
        # and the follow-up time o.
        start = max(t01, o) if fwd else max(o - t01, 0.0)
        w = after(start, d["e_e"], c["h1s"])
        w_time = w if fwd else t01 + w
        if w < u and w_time < dr:
            switched, sw_time = 1, w_time
            if c["aft"] > 0:
                v_end = w + c["aft"] * (u - w)
            elif c["same"]:
                v_end = after(w, d["e_f"], c["h12s"])
            else:
                v_end = w + after(0.0, d["e_f"], c["h12s"])
    e2 = v_end if fwd else t01 + v_end
    return (t01, e2, sw_time, 1, switched, False)


def observe(out, dr, dr1):
    """Observed times and event indicators: the first endpoint is censored by
    dropout, by its own censoring dr1, and at a censoring switch before the
    intermediate event; the terminal endpoint by dropout only."""
    e1, e2, st, _, _, cens = out
    if cens:
        e1_tt, e1_ev = min(st, dr1), 0
    else:
        c1 = min(dr, dr1)
        e1_tt = min(e1, c1)
        e1_ev = 1 if (e1 < c1 or (e1 == c1 and math.isfinite(e1))) else 0
    e2_tt = min(e2, dr)
    e2_ev = 1 if (e2 < dr or (e2 == dr and math.isfinite(e2))) else 0
    return (e1_tt, e1_ev, e2_tt, e2_ev)
