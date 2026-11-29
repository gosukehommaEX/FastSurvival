"""Independent reference of the subject-level rules of the illness-death model
of simdata_fast() (FastSurvival 2.1.0), written from the rules in ?simdata_fast
and the rule of switching from a calendar time of DesignComplexSurvival
(.os_avail(): before the follow-up time o = max(switch_start - entry, 0) a
subject does not switch at the intermediate event, and the switching hazard
after it starts at o).

The cumulative hazards are computed here from the hazards and the breakpoints
of the pieces, not from the precomputed tables of the C++ code.
"""
import math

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


def subject(c, d):
    """Latent times of one subject.

    c: dict with the pieces h01, h02, h12, h12s, h0s, h01s, h02s, h1s (each a
       pair (hazards, breakpoints)) and the flags pre, post, forward, same,
       censor, aft, sw.
    d: dict with the unit exponential draws e01, e02, e_osp, e_a, ..., e_f,
       the uniform u_sw, the dropout time dr, and o.
    Returns (e1, e2, switch_time, intermediate, switched, e1_censored).
    """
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
