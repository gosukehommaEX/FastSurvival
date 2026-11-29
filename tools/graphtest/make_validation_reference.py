"""Reference data of inst/validation/validate_graph.R (FastSurvival 2.1.0).

Defines the designs of the validation of graphtest_fast(), draws the
statistics of the shared set of simulated trials, and computes the decisions
of the graphical procedure with the independent implementation of
graph_reference.py (the graph is updated along the path of the rejections)
and bounds from the recursion of ../dcs_port/py/gsref.py, both written
without reference to the code of FastSurvival.

Run from this folder (tools/graphtest/ of the development repository):
    python3 -B make_validation_reference.py [output folder]
The output folder defaults to ../../inst/validation/reference. The run takes
a few minutes. It writes:
    graph_designs.csv               designs (one row per hypothesis)
    graph_transition.csv            transition matrices (all entries)
    graph_z.csv                     statistics (benefit-positive scale), one
                                    row per design and trial, columns z1, z2,
                                    ... in the order hypothesis, then look
    graph_reference_decisions.csv   decisions of the reference: per design,
                                    look_back (0 or 1) and trial, the analysis
                                    at which each hypothesis is rejected (a1,
                                    a2, ...; 0 for none), the look whose
                                    statistic crossed (k1, k2, ...; 0 for
                                    none), the analysis of a futility stop
                                    (fut; 0 for none) and the trials chosen
                                    for the comparison with graphicalMCP
                                    (gmcp)
    graph_reference_bounds.csv      bounds of every hypothesis at every level
                                    alpha w_i(J) of its graph (J the sets of
                                    hypotheses that contain it)
    graph_reference_info.txt        versions, settings and MD5 of the files

Statistics: within a design, hypothesis i has the score process
    S_i(t) = theta_i t + sqrt(l_i) W_0(t) + sqrt(1 - l_i) W_i(t)
on the information scale t (its information fractions), with independent
standard Brownian motions W_0 (shared) and W_i, and Z_ij = S_i(t_ij) /
sqrt(t_ij). Within a hypothesis the looks have the correlation sqrt(t_j /
t_k) of a group sequential test; between hypotheses the correlation is
sqrt(l_i l_h) min(t, u) / sqrt(t u). The statistics are rounded to four
decimals and the decisions are computed from the rounded values, which R
reads as the same numbers.
"""
import sys, os, math, hashlib, datetime, platform
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "dcs_port", "py"))
import numpy as np
import scipy
from scipy import stats
from graph_reference import run_trial, canonical_weights
import gsref

ALPHA = 0.025
NGRID = 2001
SEED = 20261129

# Designs. sf: "OF", "Pocock", "HSD" (param gamma), "power" (param rho),
# "HP" (param: nominal one-sided p-value of the interim bounds at the initial
# level). analyses: the analyses (1, 2, ...) at which the hypothesis has its
# looks; info: its information fractions. futility: bounds at the interim
# looks (benefit-positive scale; None for no rule on the hypothesis).
DESIGNS = [
    dict(name="D1", type="gsd", n_sim=300, n_gmcp=100,
         note="PFS and OS: PFS at analyses 1 and 2, OS at 1 to 3, weights 0.8 and 0.2, "
              "full recycling, futility rule on PFS",
         hyps=[dict(name="PFS", w=0.8, sf="Pocock", param=None, analyses=[1, 2],
                    info=[0.6, 1.0], theta=2.6, load=0.8, futility=[0.3]),
               dict(name="OS", w=0.2, sf="OF", param=None, analyses=[1, 2, 3],
                    info=[0.4, 0.7, 1.0], theta=2.2, load=0.8, futility=None)],
         G=[[0, 1], [1, 0]]),
    dict(name="D2", type="gsd", n_sim=300, n_gmcp=50,
         note="Two arms on two endpoints (graph of the case study of Maurer and Bretz 2013), "
              "three analyses, four spending functions, zero initial weights",
         hyps=[dict(name="H1", w=0.5, sf="OF", param=None, analyses=[1, 2, 3],
                    info=[1 / 3, 2 / 3, 1.0], theta=2.8, load=0.7, futility=None),
               dict(name="H2", w=0.5, sf="HSD", param=-4.0, analyses=[1, 2, 3],
                    info=[1 / 3, 2 / 3, 1.0], theta=2.4, load=0.7, futility=None),
               dict(name="H3", w=0.0, sf="Pocock", param=None, analyses=[1, 2, 3],
                    info=[0.4, 0.75, 1.0], theta=2.2, load=0.6, futility=None),
               dict(name="H4", w=0.0, sf="power", param=3.0, analyses=[1, 2, 3],
                    info=[0.4, 0.75, 1.0], theta=1.6, load=0.6, futility=None)],
         G=[[0, 0.5, 0.5, 0], [0.5, 0, 0, 0.5], [0, 1, 0, 0], [1, 0, 0, 0]]),
    dict(name="D3", type="gsd", n_sim=300, n_gmcp=100,
         note="Three hypotheses with different analyses (H2 from analysis 2, H3 at analyses "
              "1 and 3), total weight 0.9, a row of the transition matrix below 1",
         hyps=[dict(name="H1", w=0.4, sf="HSD", param=1.0, analyses=[1, 2, 3],
                    info=[0.3, 0.65, 1.0], theta=2.5, load=0.5, futility=None),
               dict(name="H2", w=0.4, sf="OF", param=None, analyses=[2, 3],
                    info=[0.5, 1.0], theta=2.7, load=0.5, futility=None),
               dict(name="H3", w=0.1, sf="power", param=2.0, analyses=[1, 3],
                    info=[0.45, 1.0], theta=2.0, load=0.5, futility=None)],
         G=[[0, 0.5, 0.3], [0.6, 0, 0.4], [0.5, 0.5, 0]]),
    dict(name="D4", type="gsd", n_sim=300, n_gmcp=80,
         note="Three arms on two endpoints (six hypotheses), two analyses",
         hyps=[dict(name="P1", w=1 / 3, sf="OF", param=None, analyses=[1, 2],
                    info=[0.5, 1.0], theta=3.0, load=0.6, futility=None),
               dict(name="P2", w=1 / 3, sf="OF", param=None, analyses=[1, 2],
                    info=[0.5, 1.0], theta=2.6, load=0.6, futility=None),
               dict(name="P3", w=1 / 3, sf="OF", param=None, analyses=[1, 2],
                    info=[0.5, 1.0], theta=1.5, load=0.6, futility=None),
               dict(name="O1", w=0.0, sf="Pocock", param=None, analyses=[1, 2],
                    info=[0.6, 1.0], theta=2.6, load=0.6, futility=None),
               dict(name="O2", w=0.0, sf="Pocock", param=None, analyses=[1, 2],
                    info=[0.6, 1.0], theta=2.0, load=0.6, futility=None),
               dict(name="O3", w=0.0, sf="Pocock", param=None, analyses=[1, 2],
                    info=[0.6, 1.0], theta=0.8, load=0.6, futility=None)],
         G=[[0, 0.25, 0.25, 0.5, 0, 0], [0.25, 0, 0.25, 0, 0.5, 0],
            [0.25, 0.25, 0, 0, 0, 0.5], [0, 0.5, 0.5, 0, 0, 0],
            [0.5, 0, 0.5, 0, 0, 0], [0.5, 0.5, 0, 0, 0, 0]]),
    dict(name="D5", type="gsd", n_sim=300, n_gmcp=60,
         note="Haybittle-Peto type bounds (interim nominal p-value 0.001 at the initial "
              "level), Hwang-Shih-DeCani and linear spending, three analyses",
         hyps=[dict(name="H1", w=0.5, sf="HP", param=0.001, analyses=[1, 2, 3],
                    info=[1 / 3, 2 / 3, 1.0], theta=2.6, load=0.5, futility=None),
               dict(name="H2", w=0.3, sf="HSD", param=-2.0, analyses=[1, 2, 3],
                    info=[0.4, 0.7, 1.0], theta=2.3, load=0.5, futility=None),
               dict(name="H3", w=0.2, sf="power", param=1.0, analyses=[1, 2, 3],
                    info=[0.5, 0.8, 1.0], theta=2.0, load=0.5, futility=None)],
         G=[[0, 0.5, 0.5], [1, 0, 0], [0.5, 0.5, 0]]),
    dict(name="F1", type="fixed", n_sim=500, n_gmcp=500,
         note="Fixed design: Holm procedure with five hypotheses",
         hyps=[dict(name="H%d" % (i + 1), w=0.2, sf="OF", param=None, analyses=[1],
                    info=[1.0], theta=th, load=0.5, futility=None)
               for i, th in enumerate([2.8, 2.5, 2.2, 1.8, 0.5])],
         G=[[0 if i == j else 0.25 for j in range(5)] for i in range(5)]),
    dict(name="F2", type="fixed", n_sim=500, n_gmcp=500,
         note="Fixed design: graph of the example of gMCPLite::graphTest() (Bretz, Maurer and "
              "Hommel 2011) with six hypotheses",
         hyps=[dict(name="H%d" % (i + 1), w=w, sf="OF", param=None, analyses=[1],
                    info=[1.0], theta=th, load=0.5, futility=None)
               for i, (w, th) in enumerate(zip([1 / 3, 1 / 3, 1 / 3, 0, 0, 0],
                                               [2.6, 3.0, 2.4, 2.0, 2.4, 1.8]))],
         G=[[0, 0.5, 0, 0.5, 0, 0], [1 / 3, 0, 1 / 3, 0, 1 / 3, 0],
            [0, 0.5, 0, 0, 0, 0.5], [0, 1, 0, 0, 0, 0],
            [0.5, 0, 0.5, 0, 0, 0], [0, 1, 0, 0, 0, 0]]),
]


def columns(des):
    hyp, look, ana = [], [], []
    for i, h in enumerate(des["hyps"]):
        for k, a in enumerate(h["analyses"]):
            hyp.append(i); look.append(k); ana.append(float(a))
    return hyp, look, ana


def draw(des, rng):
    """Statistics of n_sim trials (rows) in the column order of columns()."""
    hs = des["hyps"]; n = des["n_sim"]
    tall = sorted(set(t for h in hs for t in h["info"]))
    # shared Brownian motion at the union of the information fractions
    inc = rng.standard_normal((n, len(tall))) * np.sqrt(np.diff([0.0] + tall))
    w0 = dict(zip(tall, np.cumsum(inc, axis=1).T))
    out = []
    for h in hs:
        t = np.asarray(h["info"])
        wi = np.cumsum(rng.standard_normal((n, len(t))) * np.sqrt(np.diff(np.r_[0.0, t])), axis=1)
        for k, tk in enumerate(h["info"]):
            s = h["theta"] * tk + math.sqrt(h["load"]) * w0[tk] + \
                math.sqrt(1 - h["load"]) * wi[:, k]
            out.append(s / math.sqrt(tk))
    z = np.column_stack(out)
    return np.array([[float("%.4f" % v) for v in row] for row in z])


def make_bound(des):
    """bound(i, level): bounds of hypothesis i at the level, memoized."""
    alpha = ALPHA
    cache = {}
    hp = {}
    for i, h in enumerate(des["hyps"]):
        if h["sf"] == "HP":
            hp[i] = gsref.hp_props(h["info"], alpha * h["w"], h["param"], ngrid=NGRID)

    def bound(i, level):
        h = des["hyps"][i]
        key = (i, level)
        if key not in cache:
            if level <= 0:
                b = [math.inf] * len(h["info"])
            elif len(h["info"]) == 1:
                b = [stats.norm.isf(level)]
            elif h["sf"] == "HP":
                b = gsref.bounds(h["info"], level, "user", hp[i], ngrid=NGRID).tolist()
            else:
                b = gsref.bounds(h["info"], level, h["sf"], h["param"], ngrid=NGRID).tolist()
            cache[key] = b
        return cache[key]
    return bound, cache


def fmt(x):
    if x is None:
        return ""
    return repr(float(x))


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    rows_d = ["design,type,alpha,n_sim,n_gmcp,seed,hypothesis,name,weight,sf,param,"
              "analyses,info_frac,theta,loading,futility,note"]
    rows_g = ["design,from,to,g"]
    ncol_max = max(sum(len(h["analyses"]) for h in d["hyps"]) for d in DESIGNS)
    mmax = max(len(d["hyps"]) for d in DESIGNS)
    rows_z = ["design,sim," + ",".join("z%d" % (c + 1) for c in range(ncol_max))]
    rows_r = ["design,look_back,sim,gmcp,fut," + ",".join("a%d" % (i + 1) for i in range(mmax)) +
              "," + ",".join("k%d" % (i + 1) for i in range(mmax))]
    rows_b = ["design,hypothesis,level,look,bound"]
    for di, des in enumerate(DESIGNS):
        seed = SEED + di
        rng = np.random.default_rng(seed)
        hs = des["hyps"]; m = len(hs)
        w0 = [h["w"] for h in hs]; G0 = des["G"]
        for i, h in enumerate(hs):
            fut = "" if h["futility"] is None else ";".join(fmt(v) for v in h["futility"])
            rows_d.append(",".join([des["name"], des["type"], fmt(ALPHA), str(des["n_sim"]),
                                    str(des["n_gmcp"]), str(seed), str(i + 1), h["name"],
                                    fmt(h["w"]), h["sf"], fmt(h["param"]),
                                    ";".join(str(a) for a in h["analyses"]),
                                    ";".join(fmt(t) for t in h["info"]), fmt(h["theta"]),
                                    fmt(h["load"]), fut, '"%s"' % des["note"]]))
        for i in range(m):
            for j in range(m):
                rows_g.append("%s,%d,%d,%s" % (des["name"], i + 1, j + 1, fmt(G0[i][j])))
        hyp, look, ana = columns(des)
        z = draw(des, rng)
        for s in range(des["n_sim"]):
            vals = ["%.4f" % v for v in z[s]] + [""] * (ncol_max - z.shape[1])
            rows_z.append("%s,%d,%s" % (des["name"], s + 1, ",".join(vals)))
        fut_hyp = -1; fut_bound = []
        for i, h in enumerate(hs):
            if h["futility"] is not None:
                fut_hyp = i
                fut_bound = [(-math.inf if v is None else v) for v in h["futility"]] + [-math.inf]
        bound, cache = make_bound(des)
        lbs = [False] if des["type"] == "fixed" else [False, True]
        dec = {}
        for lb in lbs:
            design = dict(m=m, hyp=hyp, look=look, nlook=[len(h["analyses"]) for h in hs],
                          w0=w0, G0=G0, alpha=ALPHA, look_back=lb, fut_hyp=fut_hyp,
                          fut_bound=fut_bound)
            res = []
            for s in range(des["n_sim"]):
                rc, ra, rl, fc = run_trial(design, list(z[s]), ana, bound)
                a = [int(ana[ra[i]]) if rc[i] >= 0 else 0 for i in range(m)]
                k = [look[rc[i]] + 1 if rc[i] >= 0 else 0 for i in range(m)]
                f = int(ana[fc]) if fc >= 0 else 0
                res.append((a, k, f))
            dec[lb] = res
        # trials for graphicalMCP: decisions that differ between the two
        # look_back settings first, then trials with some but not all
        # hypotheses rejected, then the others, in the order of the trials
        def score(s):
            a0 = dec[False][s][0]
            if len(lbs) == 2 and dec[True][s][0] != a0:
                return 0
            nr = sum(1 for v in a0 if v > 0)
            return 1 if 0 < nr < m else 2
        order = sorted(range(des["n_sim"]), key=lambda s: (score(s), s))
        chosen = set(order[:des["n_gmcp"]])
        for lb in lbs:
            for s in range(des["n_sim"]):
                a, k, f = dec[lb][s]
                a = a + [""] * (mmax - m); k = k + [""] * (mmax - m)
                rows_r.append("%s,%d,%d,%d,%d,%s,%s" % (des["name"], int(lb), s + 1,
                                                         int(s in chosen), f,
                                                         ",".join(str(v) for v in a),
                                                         ",".join(str(v) for v in k)))
        # bounds at every level of the graph
        for i, h in enumerate(hs):
            levels = set()
            for J in range(1, 2 ** m):
                if (J >> i) & 1:
                    w = canonical_weights(w0, G0, J)
                    if w[i] > 0:
                        levels.add(ALPHA * w[i])
            for lev in sorted(levels):
                b = bound(i, lev)
                for kk, bb in enumerate(b):
                    rows_b.append("%s,%d,%s,%d,%s" % (des["name"], i + 1, fmt(lev), kk + 1,
                                                      fmt(bb)))
        nrej = [sum(1 for v in dec[False][s][0] if v > 0) for s in range(des["n_sim"])]
        print("%s: %d trials, mean rejections %.2f, look_back changes %d trials, %d levels "
              "computed" % (des["name"], des["n_sim"], float(np.mean(nrej)),
                            sum(1 for s in range(des["n_sim"]) if len(lbs) == 2 and
                                dec[True][s] != dec[False][s]), len(cache)), flush=True)
    files = {"graph_designs.csv": rows_d, "graph_transition.csv": rows_g,
             "graph_z.csv": rows_z, "graph_reference_decisions.csv": rows_r,
             "graph_reference_bounds.csv": rows_b}
    md5 = {}
    for fn, rows in files.items():
        data = ("\n".join(rows) + "\n").encode("ascii")
        with open(os.path.join(outdir, fn), "wb") as f:
            f.write(data)
        md5[fn] = hashlib.md5(data).hexdigest()
    info = ["Reference data of inst/validation/validate_graph.R, written by "
            "tools/graphtest/make_validation_reference.py of the development repository.",
            "Date: %s" % datetime.date.today().isoformat(),
            "Python %s, numpy %s, scipy %s" % (platform.python_version(), np.__version__,
                                                scipy.__version__),
            "Settings: alpha %s, grid of the recursion %d points, seeds %d + design index "
            "(numpy default_rng)" % (ALPHA, NGRID, SEED)]
    info += ["MD5 %s %s" % (md5[fn], fn) for fn in files]
    with open(os.path.join(outdir, "graph_reference_info.txt"), "wb") as f:
        f.write(("\n".join(info) + "\n").encode("ascii"))
    print("\n".join(info))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else
         os.path.join(HERE, "..", "..", "inst", "validation", "reference"))
