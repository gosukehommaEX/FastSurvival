"""Random specifications for harness_trial.cpp and their reference rows.

usage: python3 -B trial_cases.py SEED NSPEC spec_dir

Writes spec_dir/specNNN.txt (the specification as text for the harness) and
spec_dir/refNNN.txt (the rows of trial_reference.py) for NSPEC random
specifications: one to four groups, the permuted or the simple allocation,
no subgroups or two to four cells (drawn from the prevalence or fixed
counts, the prevalence differing between the groups in some), one to three
accrual intervals, the single endpoint (piecewise exponential, Weibull,
lognormal, log-logistic) or the illness-death model with the switching
rules, with or without dropout (piecewise exponential, or in about 60
percent of the cells Weibull, lognormal or log-logistic, d.dist), the
Gumbel copula of the latent times of the illness-death model in about a third
of those specifications (gumbel.theta: 1, 10, or uniform in (1, 10) per cell,
in all the cells of the specification and its stages, without switching), the
censoring of the first endpoint only,
switching from a calendar time, negative seeds and positive streams; and, in
about half of them, one or two stages that change the trials after an interim
analysis (cutoffs per trial, some missing or not after the previous one,
dropped and added groups, the three kinds of targets, allocation ratios, a
new accrual rate, allowed subgroup cells, stopped follow-up, and new
specifications of the event times). For every specification without stages it
also writes spec_dir/noopNNN.txt, the same specification with a stage that
changes nothing (see trial_noop_check.py).
"""
import math
import os
import random
import sys

from idsubject_cases import rand_pw, PIECES
from trial_reference import trial, M64

COLS_SINGLE = ["group", "cell", "acc", "surv", "dro", "tte", "evt", "cal",
               "stage"]
COLS_ID = ["group", "cell", "acc", "e1s", "e2s", "dro", "d1", "e1t", "e1e",
           "e2t", "e2e", "e1c", "e2c", "inter", "sw", "st", "stage"]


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
    # The Gumbel copula (gumbel.theta, added in 2.1.0): R allows it with no
    # switching rule, so it is drawn for the whole specification
    gumbel = model == 1 and rng.random() < 0.35
    sp = {
        "seed": rng.choice([rng.randrange(0, 1 << 52), -rng.randrange(1, 1 << 31)]),
        "stream": rng.choice([0, 0, rng.randrange(1, 1000)]),
        "nsim": rng.randint(1, 4),
        "n_grp": n_grp, "a_time": a_time, "acc_cum": acc_cum,
        "alloc_method": rng.choice([0, 1]),
        "cum_alloc": [sum(n_grp[:g + 1]) / N for g in range(G)],
        "n_cell": n_cell, "fixed_alloc": rng.random() < 0.5,
        "cum_prev": cum_prev, "cell_prob": cell_prob,
        "model": model, "gumbel": gumbel, "has_dropout": rng.random() < 0.6,
        "switch_start": 0.0 if rng.random() < 0.5 else rng.uniform(0.0, 30.0),
    }
    sp["cum_alloc"][-1] = 1.0
    if gumbel:
        sp["switch_start"] = 0.0       # not combined with the copula (as in R)
    cells, any_pre = random_cells(rng, G, n_cell, model, True, gumbel)
    if any_pre:
        sp["switch_start"] = 0.0       # not combined with h0s (as in R)
    sp["cells"] = cells
    if rng.random() < 0.5:
        sp["stages"] = random_stages(rng, sp)
    return sp


def random_dropout(rng, cs):
    # The distribution of the dropout (d.dist, added in 2.1.0): 0 the
    # piecewise exponential cs["d"], 1 Weibull, 2 lognormal, 3 log-logistic
    cs["d_dist"] = rng.choice([0, 0, 1, 2, 3])
    cs["d_shape"] = rng.uniform(0.5, 2.5)
    cs["d_scale"] = rng.uniform(10.0, 80.0)
    return cs


def random_gumbel(rng, cs):
    # gumbel.theta >= 1 in every cell, and no switching rule
    cs.update(pre=False, post=False, censor=False, aft=0.0, sw=0.0)
    x = rng.random()
    cs["gumbel_theta"] = 1.0 if x < 0.15 else (10.0 if x < 0.25 else
                                               rng.uniform(1.0, 10.0))
    return cs


def random_cells(rng, G, n_cell, model, pre_ok, gumbel=False):
    cells = []
    any_pre = False
    for g in range(G):
        row = []
        for c in range(n_cell):
            if model == 0:
                dist = rng.choice([0, 0, 1, 2, 3])
                row.append(random_dropout(rng, {"e": rand_pw(rng), "dist": dist,
                                                "shape": rng.uniform(0.5, 2.5),
                                                "scale": rng.uniform(5.0, 30.0),
                                                "d": rand_pw(rng)}))
            else:
                cs = {p: rand_pw(rng) for p in PIECES}
                cs["pre"] = pre_ok and rng.random() < 0.2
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
                cs["gumbel_theta"] = 0.0
                if gumbel:
                    random_gumbel(rng, cs)
                    any_pre = False
                row.append(random_dropout(rng, cs))
        cells.append(row)
    return cells, any_pre


def random_prev(rng, n_cell):
    p = [rng.uniform(0.2, 1.0) for _ in range(n_cell)]
    q = [x / sum(p) for x in p]
    cp, acc = [], 0.0
    for x in q:
        acc += x
        cp.append(acc)
    return cp, q


def random_stages(rng, sp):
    stages = []
    G, nsim, nc = len(sp["n_grp"]), sp["nsim"], sp["n_cell"]
    a_end = sp["a_time"][-1]
    N0 = sum(sp["n_grp"])
    last = [None] * nsim
    for s in range(rng.choice([1, 1, 2])):
        Gs = min(G + (1 if rng.random() < 0.2 else 0), 5)
        added = Gs > G
        if added:
            mode = 2 if sp["alloc_method"] == 0 else 1
        else:
            mode = rng.choice([0, 1, 2] if sp["alloc_method"] == 0 else [0, 1])
        st = {"n_groups": Gs, "target_mode": mode, "cutoff": [], "arms": [],
              "total": [], "n_arm": [], "alloc": [], "a_rate": [], "cells": [],
              "stop": []}
        for i in range(nsim):
            if rng.random() < 0.2:
                c = None
            elif last[i] is None:
                c = rng.uniform(0.0, 1.3 * a_end)
            elif rng.random() < 0.05:
                c = last[i] - rng.uniform(0.0, 1.0)     # not after: an error
            else:
                c = last[i] + rng.uniform(0.5, 10.0)
            if c is not None and (last[i] is None or c > last[i]):
                last[i] = c
            arms = [1 if rng.random() < 0.7 else 0 for _ in range(Gs)]
            if added:
                arms[-1] = 1
            if sum(arms) == 0:
                arms[rng.randrange(Gs)] = 1
            st["cutoff"].append(c)
            st["arms"].append(arms)
            st["total"].append(int(round(N0 * rng.uniform(0.5, 1.6))))
            st["n_arm"].append([rng.randint(0, 50) for _ in range(Gs)])
            if rng.random() < 0.5:
                al = [float(x) for x in sp["n_grp"]] + \
                    [10.0] * (Gs - len(sp["n_grp"]))
            else:
                al = [rng.uniform(0.5, 3.0) for _ in range(Gs)]
            st["alloc"].append(al)
            st["a_rate"].append(None if rng.random() < 0.5 else
                                rng.uniform(0.5, 3.0) * N0 / a_end)
            ok = [1] * nc if rng.random() < 0.5 else \
                [1 if rng.random() < 0.7 else 0 for _ in range(nc)]
            if sum(ok) == 0:
                ok[rng.randrange(nc)] = 1
            st["cells"].append(ok)
            st["stop"].append([1 if rng.random() < 0.3 else 0 for _ in range(Gs)])
        prev_cells = stages[-1]["cells_spec"] if stages else sp["cells"]
        prev_cp = stages[-1]["cum_prev"] if stages else sp["cum_prev"]
        prev_pr = stages[-1]["cell_prob"] if stages else sp["cell_prob"]
        if rng.random() < 0.5 and not added:
            st["cells_spec"] = prev_cells
        else:
            new, _ = random_cells(rng, Gs, nc, sp["model"],
                                  sp["switch_start"] == 0.0 and
                                  rng.random() < 0.5, sp["gumbel"])
            st["cells_spec"] = new
        st["cum_prev"], st["cell_prob"] = list(prev_cp), list(prev_pr)
        for g in range(len(prev_cp), Gs):
            cp, q = random_prev(rng, nc)
            st["cum_prev"].append(cp)
            st["cell_prob"].append(q)
        stages.append(st)
        G = Gs
    return stages


def noop_stage(rng, sp):
    """A stage that changes nothing: every group goes on as planned with the
    same allocation, accrual, cells, and specifications."""
    G, nsim, nc = len(sp["n_grp"]), sp["nsim"], sp["n_cell"]
    a_end = sp["a_time"][-1]
    st = {"n_groups": G, "target_mode": 0, "cutoff": [], "arms": [],
          "total": [], "n_arm": [], "alloc": [], "a_rate": [], "cells": [],
          "stop": [], "cells_spec": sp["cells"], "cum_prev": sp["cum_prev"],
          "cell_prob": sp["cell_prob"]}
    for i in range(nsim):
        st["cutoff"].append(None if rng.random() < 0.2 else
                            rng.uniform(0.0, 1.3 * a_end))
        st["arms"].append([1] * G)
        st["total"].append(0)
        st["n_arm"].append([0] * G)
        st["alloc"].append([float(x) for x in sp["n_grp"]])
        st["a_rate"].append(None)
        st["cells"].append([1] * nc)
        st["stop"].append([0] * G)
    return st


def num(x):
    return "nan" if x is None else repr(float(x))


def dropout_tokens(cs):
    return [str(cs["d_dist"]), repr(cs["d_shape"]), repr(cs["d_scale"])]


def cells_text(model, cells):
    L = []
    for row in cells:
        for cs in row:
            if model == 0:
                t = pw_tokens(cs["e"]) + [str(cs["dist"]), repr(cs["shape"]),
                                          repr(cs["scale"])] + pw_tokens(cs["d"]) + \
                    dropout_tokens(cs)
            else:
                t = [str(int(cs["pre"])), str(int(cs["post"])), str(int(cs["forward"])),
                     str(int(cs["same"])), str(int(cs["censor"])), repr(cs["aft"]),
                     repr(cs["sw"])]
                for p in PIECES:
                    t += pw_tokens(cs[p])
                t += pw_tokens(cs["d"]) + dropout_tokens(cs) + [str(int(cs["has_d1"]))] + \
                    pw_tokens(cs["d1"]) + [repr(cs["gumbel_theta"])]
            L.append(" ".join(t))
    return L


def spec_text(sp):
    G = len(sp["n_grp"])
    # The fourth number of the first line (2) tells harness_trial.cpp that the
    # cells have the distribution of the dropout after its piecewise hazard
    # (1 and 2) and that the cells of the illness-death model end with
    # gumbel_theta (2)
    L = ["%d %d %d 2" % (sp["seed"] & M64, sp["stream"], sp["nsim"]),
         " ".join([str(G)] + [str(x) for x in sp["n_grp"]]),
         " ".join([str(len(sp["a_time"]) - 1)] + [repr(x) for x in sp["a_time"]] +
                  [repr(x) for x in sp["acc_cum"]]),
         " ".join([str(sp["alloc_method"])] + [repr(x) for x in sp["cum_alloc"]]),
         "%d %d" % (sp["n_cell"], int(sp["fixed_alloc"]))]
    for g in range(G):
        L.append(" ".join([repr(x) for x in sp["cum_prev"][g]] +
                          [repr(x) for x in sp["cell_prob"][g]]))
    L.append("%d %d %r" % (sp["model"], int(sp["has_dropout"]), sp["switch_start"]))
    L += cells_text(sp["model"], sp["cells"])
    stages = sp.get("stages", [])
    L.append(str(len(stages)))
    for st in stages:
        Gs = st["n_groups"]
        L.append("%d %d" % (Gs, st["target_mode"]))
        for i in range(sp["nsim"]):
            L.append(" ".join([num(st["cutoff"][i])] +
                              [str(x) for x in st["arms"][i]] +
                              [str(st["total"][i])] +
                              [str(x) for x in st["n_arm"][i]] +
                              [repr(x) for x in st["alloc"][i]] +
                              [num(st["a_rate"][i])] +
                              [str(x) for x in st["cells"][i]] +
                              [str(x) for x in st["stop"][i]]))
        for g in range(Gs):
            L.append(" ".join([repr(x) for x in st["cum_prev"][g]] +
                              [repr(x) for x in st["cell_prob"][g]]))
        L += cells_text(sp["model"], st["cells_spec"])
    return "\n".join(L) + "\n"


def ref_text(sp, cols):
    out = []
    for s in range(sp["nsim"]):
        rows = trial(sp, s)
        if isinstance(rows, tuple):
            out.append("error %d %d %d" % (s, rows[1], rows[2]))
            continue
        for r in rows:
            out.append(" ".join([str(s)] + [repr(float(r[c])) for c in cols]))
    return out


def main():
    seed, nspec, out_dir = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    os.makedirs(out_dir, exist_ok=True)
    rng = random.Random(seed)
    n_rows = 0
    n_stage = n_err = n_noop = n_dd = n_gum = n_gum_rows = 0
    for i in range(nspec):
        sp = random_spec(rng)
        open(os.path.join(out_dir, "spec%03d.txt" % i), "w").write(spec_text(sp))
        cols = COLS_SINGLE if sp["model"] == 0 else COLS_ID
        lines = ref_text(sp, cols)
        n_rows += sum(1 for x in lines if not x.startswith("error"))
        n_err += sum(1 for x in lines if x.startswith("error"))
        n_stage += 1 if sp.get("stages") else 0
        all_cells = [cs for st in [sp] + sp.get("stages", [])
                     for row in st.get("cells_spec", st.get("cells")) for cs in row]
        n_dd += 1 if sp["has_dropout"] and any(cs["d_dist"] > 0 for cs in all_cells) else 0
        if sp["gumbel"]:
            n_gum += 1
            n_gum_rows += sum(1 for x in lines if not x.startswith("error"))
        with open(os.path.join(out_dir, "ref%03d.txt" % i), "w") as f:
            f.write("".join(x + "\n" for x in lines))
        if not sp.get("stages"):
            sp2 = dict(sp, stages=[noop_stage(rng, sp)])
            open(os.path.join(out_dir, "noop%03d.txt" % i), "w").write(spec_text(sp2))
            n_noop += 1
    print("specifications %d (with stages %d, no-op copies %d, with a dropout "
          "distribution %d, with the Gumbel copula %d and %d rows), rows %d, trials "
          "with an error %d" % (nspec, n_stage, n_noop, n_dd, n_gum, n_gum_rows, n_rows,
                                n_err))


if __name__ == "__main__":
    main()
