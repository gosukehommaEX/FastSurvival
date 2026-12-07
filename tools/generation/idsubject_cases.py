"""Random cases for harness_idsubject.cpp and their reference values.

usage: python3 -B idsubject_cases.py SEED N cases.txt reference.txt

Each case is one subject of one cell: random flags (switching before, at,
and after the intermediate event, the forward clock, the clock of the
post-switch hazard, an accelerated failure time effect, the censoring of the
first endpoint at a switch before the intermediate event), random piecewise
hazards with one to three pieces (a zero last piece in some), random draws,
a dropout time that is infinite in some cases, the follow-up time o from
which switching is possible (zero in half of the cases), and the censoring
time of the first endpoint only (infinite in half of the cases). The rules of
simdata_fast() exclude some combinations, and the cases follow them: no
switching from a calendar time and no acceleration factor with a switch
before the intermediate event.

After the N cases, N / 4 cases of the Gumbel copula of the latent times
(gumbel.theta, added in 2.1.0) follow, drawn after the others so that the N
cases are those of the earlier runs: theta 1, 10, or uniform in (1, 10), no
switching (which R does not allow with the copula), the uniform number u_sw
set to 0 in some (the limit of the stable variable). The last number of a line
is gumbel_theta (0 without the copula). After them, N / 20 cases of the
copula with a large theta (50, 100, 200, or 1000) follow in the same way,
drawn after the others (the eighth independent review found times of 0 from
an overflow of V for such theta).
"""
import random
import sys

from idsubject_reference import subject, observe

PIECES = ["h01", "h02", "h12", "h12s", "h0s", "h01s", "h02s", "h1s"]


def rand_pw(rng):
    k = rng.choice([1, 1, 2, 3])
    haz = [rng.uniform(0.01, 0.3) for _ in range(k)]
    if k > 1 and rng.random() < 0.15:
        haz[-1] = 0.0
    br = sorted(rng.uniform(1.0, 30.0) for _ in range(k - 1))
    return (haz, br)


def main():
    seed, n, f_cases, f_ref = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
    rng = random.Random(seed)
    n_gumbel = n // 4
    n_big = n // 20
    lines, refs = [str(n + n_gumbel + n_big)], []
    n_before_o = n_post_before_o = n_d1 = 0
    n_g_inter = n_g_u0 = 0
    for i in range(n + n_gumbel + n_big):
        gum = i >= n
        big = i >= n + n_gumbel
        c = {p: rand_pw(rng) for p in PIECES}
        c["pre"] = rng.random() < 0.3
        c["post"] = rng.random() < 0.5
        c["forward"] = rng.random() < 0.5
        c["same"] = rng.random() < 0.5
        c["censor"] = c["pre"] and rng.random() < 0.5
        c["aft"] = 0.0 if c["pre"] or rng.random() < 0.6 else rng.uniform(0.5, 2.0)
        c["sw"] = rng.choice([0.0, rng.uniform(0.1, 0.9), 1.0])
        d = {k: rng.expovariate(1.0) for k in
             ["e01", "e02", "e_osp", "e_a", "e_b", "e_c", "e_d", "e_e", "e_f"]}
        d["u_sw"] = rng.random()
        d["dr"] = float("inf") if rng.random() < 0.3 else rng.expovariate(0.03)
        d["o"] = 0.0 if (c["pre"] or rng.random() < 0.5) else rng.uniform(0.0, 30.0)
        dr1 = float("inf") if rng.random() < 0.5 else rng.expovariate(0.05)
        c["gumbel_theta"] = 0.0
        if gum:
            c.update(pre=False, post=False, censor=False, aft=0.0, sw=0.0)
            d["o"] = 0.0
            x = rng.random()
            c["gumbel_theta"] = 1.0 if x < 0.15 else (10.0 if x < 0.25 else
                                                      rng.uniform(1.0, 10.0))
            if big:
                c["gumbel_theta"] = rng.choice([50.0, 100.0, 200.0, 1000.0])
            if rng.random() < 0.05:
                d["u_sw"] = 0.0
        head = [int(c["pre"]), int(c["post"]), int(c["forward"]), int(c["same"]),
                int(c["censor"]), repr(c["aft"]), repr(c["sw"])]
        toks = [str(x) for x in head]
        for p in PIECES:
            haz, br = c[p]
            toks += [str(len(haz))] + [repr(h) for h in haz] + [repr(b) for b in br]
        for k in ["e01", "e02", "u_sw", "e_osp", "dr", "e_a", "e_b", "e_c", "e_d",
                  "e_e", "e_f", "o"]:
            toks.append(repr(d[k]))
        toks.append(repr(dr1))
        toks.append(repr(c["gumbel_theta"]))
        lines.append(" ".join(toks))
        out = subject(c, d)
        obs = observe(out, d["dr"], dr1)
        refs.append(out + obs)
        if gum:
            n_g_inter += out[3]
            n_g_u0 += d["u_sw"] == 0.0
            continue
        # Cases that use the new rules: an intermediate event before o, with
        # switching after it, and a first endpoint censored by dr1.
        if out[3] == 1 and not c["pre"] and out[0] < d["o"]:
            n_before_o += 1
            if c["post"]:
                n_post_before_o += 1
        if dr1 < min(out[0], d["dr"]):
            n_d1 += 1
    print("cases %d; intermediate event before o: %d (with switching after it: %d); "
          "first endpoint censored by its own censoring: %d"
          % (n, n_before_o, n_post_before_o, n_d1))
    print("Gumbel copula cases %d (theta of 50 or more: %d); intermediate event first: %d; "
          "u_sw = 0: %d" % (n_gumbel + n_big, n_big, n_g_inter, n_g_u0))
    open(f_cases, "w").write("\n".join(lines) + "\n")
    with open(f_ref, "w") as g:
        for r in refs:
            g.write(" ".join(repr(float(v)) if isinstance(v, float) else str(int(v))
                             for v in r) + "\n")


if __name__ == "__main__":
    main()
