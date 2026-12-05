"""Random cases for the check of graphtest_algo.h against graph_reference.py."""
import json, math, sys
import numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_reference import run_trial, canonical_weights
from scipy import stats
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
# Futility bounds of each trial (2026-12-05, M7b): drawn from a separate
# generator, so that the graphs, statistics and times are those of the cases
# of the run of 2026-11-27
rng_f = np.random.default_rng(10007 + (int(sys.argv[1]) if len(sys.argv) > 1 else 1))

def random_graph(m):
    w = rng.dirichlet(np.ones(m))
    if rng.random() < 0.4:                      # some zero initial weights
        k = rng.integers(0, m)
        w[k] = 0.0; w = w / w.sum() if w.sum() > 0 else np.ones(m) / m
    if rng.random() < 0.2:
        w = w * 0.9                              # total weight below 1
    G = rng.random((m, m)); np.fill_diagonal(G, 0)
    G = G / G.sum(axis=1, keepdims=True)
    for j in range(m):
        if rng.random() < 0.3: G[j] *= rng.random()   # rows below 1
        if rng.random() < 0.2:                         # sparse rows
            keep = rng.integers(0, m)
            row = np.zeros(m); row[keep] = 1.0 if keep != j else 0.0
            G[j] = row
    return w, G

def make_case(idx):
    m = int(rng.integers(2, 7))
    w0, G0 = random_graph(m)
    nlook = [int(rng.integers(1, 4)) for _ in range(m)]
    hyp, look = [], []
    for i in range(m):
        for k in range(nlook[i]):
            hyp.append(i); look.append(k)
    # proportions of the level spent at each look (a nested family)
    props = {i: sorted(rng.random(nlook[i] - 1).tolist()) + [1.0] for i in range(m)}
    def bound(i, level):
        if level <= 0:
            return [math.inf] * nlook[i]
        out = []; prev = 0.0
        for k, p in enumerate(props[i]):
            inc = level * (p - prev); prev = p
            out.append(stats.norm.isf(inc) if inc > 0 else math.inf)
        return out
    design = dict(m=m, hyp=hyp, look=look, nlook=nlook, w0=w0.tolist(), G0=G0.tolist(),
                  alpha=float(rng.choice([0.025, 0.05, 0.2])),
                  look_back=bool(rng.random() < 0.5),
                  fut_hyp=int(rng.integers(-1, m)) if rng.random() < 0.5 else -1)
    design["fut_bound"] = [float(rng.normal(0, 0.5)) for _ in range(nlook[max(design["fut_hyp"], 0)])]
    # In about half of the cases the futility bounds differ between the
    # trials (a bound of the design plus a normal deviation per trial and
    # look, sometimes -Inf for none); otherwise they are those of the design
    per_trial = bool(rng_f.random() < 0.5)
    ntrial = 300
    trials = []
    for s in range(ntrial):
        # analysis times: looks of a hypothesis increase; ties across hypotheses
        grid = sorted(rng.choice(np.arange(1, 7), size=6, replace=False).tolist())
        time = []
        for i in range(m):
            tt = sorted(rng.choice(grid, size=nlook[i], replace=False).tolist())
            if rng.random() < 0.1: tt[-1] = math.inf
            time.extend(tt)
        z = rng.normal(1.5, 1.5, len(hyp))
        if rng.random() < 0.1: z[rng.integers(0, len(hyp))] = float("nan")
        fb = list(design["fut_bound"])
        if per_trial:
            fb = [v + float(rng_f.normal(0, 0.7)) for v in fb]
            fb = [-math.inf if rng_f.random() < 0.1 else v for v in fb]
        rc, ra, rl, fc = run_trial(design, z.tolist(), time, bound, fb)
        trials.append(dict(z=[None if math.isnan(v) else v for v in z.tolist()], time=time,
                           rej_col=rc, rej_at=ra, rej_level=[None if math.isnan(v) else v for v in rl],
                           fut_col=fc, fut_bound=fb))
    # full table of the bounds of every set J with canonical weights
    table = []
    for J in range(1, 2 ** m):
        wJ = canonical_weights(w0, G0, J)
        row = []
        for c, (i, k) in enumerate(zip(hyp, look)):
            row.append(bound(i, design["alpha"] * wJ[i])[k] if (J >> i) & 1 else math.inf)
        table.append(dict(J=J, bounds=row, w=wJ.tolist()))
    return dict(design=design, trials=trials, table=table)

cases = [make_case(i) for i in range(int(sys.argv[2]) if len(sys.argv) > 2 else 40)]
def enc(x):
    if isinstance(x, float) and math.isinf(x): return "Inf"
    return x
json.dump(cases, open(sys.argv[3] if len(sys.argv) > 3 else "cases.json", "w"),
          default=str, allow_nan=True)
print("cases", len(cases), "trials", sum(len(c["trials"]) for c in cases))
