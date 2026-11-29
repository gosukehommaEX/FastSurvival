"""Random specifications for harness_trial.cpp and their reference rows.

usage: python3 -B trial_cases.py SEED NSPEC spec_dir

Writes spec_dir/specNNN.txt (the specification as text for the harness) and
spec_dir/refNNN.txt (the rows of trial_reference.py) for NSPEC random
specifications: one to four groups, the permuted or the simple allocation,
no subgroups or two to four cells (drawn from the prevalence or fixed
counts, the prevalence differing between the groups in some), one to three
accrual intervals, the single endpoint (piecewise exponential, Weibull,
lognormal, log-logistic) or the illness-death model with the switching
rules, with or without dropout, the censoring of the first endpoint only,
switching from a calendar time, negative seeds and positive streams.
"""
import math
import os
import random
import sys

from idsubject_cases import rand_pw, PIECES
from trial_reference import trial, M64

COLS_SINGLE = ["group", "cell", "acc", "surv", "dro", "tte", "evt", "cal"]
COLS_ID = ["group", "cell", "acc", "e1s", "e2s", "dro", "d1", "e1t", "e1e",
           "e2t", "e2e", "e1c", "e2c", "inter", "sw", "st"]


def pw_tokens(pw):
    haz, br = pw
    return [str(len(haz))] + [repr(h) for h in haz] + [repr(b) for b in br]


def random_spec(rng):
    G = rng.choice([1, 2, 2, 3, 4])
    n_grp = [rng.randint(1, 40) for _ in range(G)]
    N = sum(n_grp)
    I = rng.choice([1, 2, 3])
    a_time = [0.0] + sorted(rng.uniform(1.0, 24.0) for _ in range(I))
    if rng.random() < 0.5:
        # rates: the expected cumulative numbers from the rates, last = N
        w = [rng.uniform(0.5, 2.0) * (a_time[i + 1] - a_time[i]) for i in range(I)]
    else:
        w = [rng.uniform(0.2, 1.0) for _ in range(I)]
    tot = sum(w)
    acc_cum = [0.0]
    for x in w:
        acc_cum.append(acc_cum[-1] + N * x / tot)
    acc_cum[-1] = float(N)
    n_cell = rng.choice([1, 1, 2, 3, 4])
    cum_prev, cell_prob = [], []
    shared = [rng.uniform(0.2, 1.0) for _ in range(n_cell)]
    for g in range(G):
        p = shared if rng.random() < 0.7 else [rng.uniform(0.2, 1.0) for _ in range(n_cell)]
        s = sum(p)
        q = [x / s for x in p]
        cp = []
        acc = 0.0
        for x in q:
            acc += x
            cp.append(acc)
        cell_prob.append(q)
        cum_prev.append(cp)
    model = rng.choice([0, 1])
    sp = {
        "seed": rng.choice([rng.randrange(0, 1 << 52), -rng.randrange(1, 1 << 31)]),
        "stream": rng.choice([0, 0, rng.randrange(1, 1000)]),
        "nsim": rng.randint(1, 4),
        "n_grp": n_grp, "a_time": a_time, "acc_cum": acc_cum,
        "alloc_method": rng.choice([0, 1]),
        "cum_alloc": [sum(n_grp[:g + 1]) / N for g in range(G)],
        "n_cell": n_cell, "fixed_alloc": rng.random() < 0.5,
        "cum_prev": cum_prev, "cell_prob": cell_prob,
        "model": model, "has_dropout": rng.random() < 0.6,
        "switch_start": 0.0 if rng.random() < 0.5 else rng.uniform(0.0, 30.0),
    }
    sp["cum_alloc"][-1] = 1.0
    cells = []
    any_pre = False
    for g in range(G):
        row = []
        for c in range(n_cell):
            if model == 0:
                dist = rng.choice([0, 0, 1, 2, 3])
                row.append({"e": rand_pw(rng), "dist": dist,
                            "shape": rng.uniform(0.5, 2.5),
                            "scale": rng.uniform(5.0, 30.0), "d": rand_pw(rng)})
            else:
                cs = {p: rand_pw(rng) for p in PIECES}
                cs["pre"] = rng.random() < 0.2
                any_pre = any_pre or cs["pre"]
                cs["post"] = rng.random() < 0.5
                cs["forward"] = rng.random() < 0.5
                cs["same"] = rng.random() < 0.5
                cs["censor"] = cs["pre"] and rng.random() < 0.5
                cs["aft"] = 0.0 if cs["pre"] or rng.random() < 0.6 else rng.uniform(0.5, 2.0)
                cs["sw"] = rng.choice([0.0, rng.uniform(0.1, 0.9), 1.0])
                cs["d"] = rand_pw(rng)
                cs["has_d1"] = rng.random() < 0.5
                cs["d1"] = rand_pw(rng)
                row.append(cs)
        cells.append(row)
    if any_pre:
        sp["switch_start"] = 0.0       # not combined with h0s (as in R)
    sp["cells"] = cells
    return sp


def spec_text(sp):
    G = len(sp["n_grp"])
    L = ["%d %d %d" % (sp["seed"] & M64, sp["stream"], sp["nsim"]),
         " ".join([str(G)] + [str(x) for x in sp["n_grp"]]),
         " ".join([str(len(sp["a_time"]) - 1)] + [repr(x) for x in sp["a_time"]] +
                  [repr(x) for x in sp["acc_cum"]]),
         " ".join([str(sp["alloc_method"])] + [repr(x) for x in sp["cum_alloc"]]),
         "%d %d" % (sp["n_cell"], int(sp["fixed_alloc"]))]
    for g in range(G):
        L.append(" ".join([repr(x) for x in sp["cum_prev"][g]] +
                          [repr(x) for x in sp["cell_prob"][g]]))
    L.append("%d %d %r" % (sp["model"], int(sp["has_dropout"]), sp["switch_start"]))
    for g in range(G):
        for cs in sp["cells"][g]:
            if sp["model"] == 0:
                t = pw_tokens(cs["e"]) + [str(cs["dist"]), repr(cs["shape"]),
                                          repr(cs["scale"])] + pw_tokens(cs["d"])
            else:
                t = [str(int(cs["pre"])), str(int(cs["post"])), str(int(cs["forward"])),
                     str(int(cs["same"])), str(int(cs["censor"])), repr(cs["aft"]),
                     repr(cs["sw"])]
                for p in PIECES:
                    t += pw_tokens(cs[p])
                t += pw_tokens(cs["d"]) + [str(int(cs["has_d1"]))] + pw_tokens(cs["d1"])
            L.append(" ".join(t))
    return "\n".join(L) + "\n"


def main():
    seed, nspec, out_dir = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    os.makedirs(out_dir, exist_ok=True)
    rng = random.Random(seed)
    n_rows = 0
    for i in range(nspec):
        sp = random_spec(rng)
        open(os.path.join(out_dir, "spec%03d.txt" % i), "w").write(spec_text(sp))
        cols = COLS_SINGLE if sp["model"] == 0 else COLS_ID
        with open(os.path.join(out_dir, "ref%03d.txt" % i), "w") as f:
            for s in range(sp["nsim"]):
                for r in trial(sp, s):
                    f.write(" ".join([str(s)] + [repr(float(r[c])) for c in cols]) + "\n")
                    n_rows += 1
    print("specifications %d, rows %d" % (nspec, n_rows))


if __name__ == "__main__":
    main()
