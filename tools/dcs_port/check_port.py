"""Check that the code ported from DesignComplexSurvival (DCS) to FastSurvival
is the same as in DCS, apart from the allowed changes.

FastSurvival 2.1.0 takes the computation of the group sequential bounds (and,
later, of the conditional power) from DCS, which has the same author
(release_2.1.0_plan.md, Section 7.2). The function bodies, the variable names
and the algorithms are not changed. The only changes are the names of the
exported functions that the code calls (PORT_RENAMES below) and the names of
the options. For each ported function this script takes the code of the DCS
file and of the FastSurvival file (the lines from the definition of the
function to the end of the file, without the roxygen lines that start with
#'), applies the renames to the DCS code and compares the two texts. Any other
difference is reported as FAIL with a diff, so that a change made in one
package and not in the other is found.

Usage (from any folder):
    python3 -B check_port.py --dcs <DCS package root> --fs <FastSurvival root>
    python3 -B check_port.py --dcs ... --fs ... --self-check

With --self-check the script also changes one character in the code of every
ported function, in a copy held in memory, and confirms that each change is
reported as FAIL (so that the comparison does not pass vacuously). The result
is written to tools/dcs_port/check_port.log of FastSurvival.
"""
import argparse
import difflib
import hashlib
import os
import re
import sys

# (DCS file, DCS function, FastSurvival file, FastSurvival function)
PORTED = [
    ("R/gs_spend.R", "gs_spend", "R/gsspend_fast.R", "gsspend_fast"),
    ("R/gs_bounds.R", "gs_bounds", "R/dot-gs_bounds.R", ".gs_bounds"),
    ("R/gs_prob.R", "gs_prob", "R/gsprob_fast.R", "gsprob_fast"),
    ("R/solve_upper.R", ".solve_upper", "R/dot-solve_upper.R", ".solve_upper"),
    ("R/solve_lower.R", ".solve_lower", "R/dot-solve_lower.R", ".solve_lower"),
    ("R/pmvn.R", ".pmvn", "R/dot-pmvn.R", ".pmvn"),
    ("R/pmvn_genz.R", ".pmvn_genz", "R/dot-pmvn_genz.R", ".pmvn_genz"),
    ("R/is_markov.R", ".is_markov", "R/dot-is_markov.R", ".is_markov"),
    ("R/recycled_upper.R", ".recycled_upper", "R/dot-recycled_upper.R",
     ".recycled_upper"),
    ("R/check_prob.R", ".check_prob", "R/dot-check_prob.R", ".check_prob"),
    ("R/check_info_frac.R", ".check_info_frac", "R/dot-check_info_frac.R",
     ".check_info_frac"),
    ("R/check_sigma.R", ".check_sigma", "R/dot-check_sigma.R", ".check_sigma"),
    ("R/plot_args.R", ".plot_args", "R/dot-plot_args.R", ".plot_args"),
    ("R/plot_colors.R", ".plot_colors", "R/dot-plot_colors.R", ".plot_colors"),
    ("R/cond_probs.R", ".cond_probs", "R/dot-cond_probs.R", ".cond_probs"),
    ("R/cond_moments.R", ".cond_moments", "R/dot-cond_moments.R", ".cond_moments"),
]

# Renames applied to the DCS code: calls of the exported functions of DCS and
# the names of the options. A name is renamed only where it is not part of a
# longer name (for example gs_prob( but not gs_prob_mtp().
PORT_RENAMES = [
    (r"(?<![\w.])gs_spend\(", "gsspend_fast("),
    (r"(?<![\w.])gs_bounds\(", ".gs_bounds("),
    (r"(?<![\w.])gs_prob\(", "gsprob_fast("),
    (r"(?<![\w.])gs_spend <- function\(", "gsspend_fast <- function("),
    (r"(?<![\w.])gs_bounds <- function\(", ".gs_bounds <- function("),
    (r"(?<![\w.])gs_prob <- function\(", "gsprob_fast <- function("),
    (r"DesignComplexSurvival\.miwa_steps", "FastSurvival.miwa_steps"),
    (r"DesignComplexSurvival\.genz_abseps", "FastSurvival.genz_abseps"),
]


def code_of(text, fname):
    """Lines from the definition of fname to the end, without roxygen lines."""
    lines = text.replace("\r\n", "\n").split("\n")
    pat = re.compile(r"^" + re.escape(fname) + r" <- function\(")
    start = None
    for i, ln in enumerate(lines):
        if pat.match(ln):
            start = i
            break
    if start is None:
        return None
    body = [ln for ln in lines[start:] if not ln.lstrip().startswith("#'")]
    while body and body[-1].strip() == "":
        body.pop()
    return "\n".join(body) + "\n"


def renamed(code):
    for pat, rep in PORT_RENAMES:
        code = re.sub(pat, rep, code)
    return code


def compare(dcs_code, fs_code):
    if dcs_code is None or fs_code is None:
        return False, "function definition not found"
    want = renamed(dcs_code)
    if want == fs_code:
        return True, ""
    diff = difflib.unified_diff(want.splitlines(), fs_code.splitlines(),
                                "DCS (renamed)", "FastSurvival", lineterm="")
    return False, "\n".join(diff)


def mutate(code):
    """Change one character of the code (the first digit, or else the first
    letter after the definition line)."""
    first_nl = code.index("\n") + 1
    m = re.search(r"\d", code[first_nl:])
    if m:
        i = first_nl + m.start()
        new = "7" if code[i] != "7" else "8"
    else:
        m = re.search(r"[A-Za-z]", code[first_nl:])
        i = first_nl + m.start()
        new = "Q" if code[i] != "Q" else "Z"
    return code[:i] + new + code[i + 1:]


def md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dcs", required=True)
    ap.add_argument("--fs", required=True)
    ap.add_argument("--self-check", action="store_true")
    a = ap.parse_args()
    out = []
    dcs_desc = open(os.path.join(a.dcs, "DESCRIPTION"), encoding="utf-8").read()
    fs_desc = open(os.path.join(a.fs, "DESCRIPTION"), encoding="utf-8").read()
    ver = lambda d: re.search(r"^Version:\s*(\S+)", d, re.M).group(1)
    out.append("DesignComplexSurvival %s, FastSurvival %s" % (ver(dcs_desc), ver(fs_desc)))
    n_fail = 0
    for dfile, dname, ffile, fname in PORTED:
        dp = os.path.join(a.dcs, dfile)
        fp = os.path.join(a.fs, ffile)
        dc = code_of(open(dp, encoding="utf-8").read(), dname)
        fc = code_of(open(fp, encoding="utf-8").read(), fname) if os.path.exists(fp) else None
        ok, detail = compare(dc, fc)
        n_fail += not ok
        out.append("%s  %s (%s, MD5 %s) -> %s (%s)" % (
            "PASS" if ok else "FAIL", dname, dfile, md5(dp), fname, ffile))
        if not ok:
            out.append(detail)
    out.append("%d ported functions: %d PASS, %d FAIL" % (len(PORTED), len(PORTED) - n_fail, n_fail))
    sc_ok = True
    if a.self_check:
        caught = 0
        for dfile, dname, ffile, fname in PORTED:
            dc = code_of(open(os.path.join(a.dcs, dfile), encoding="utf-8").read(), dname)
            fc = code_of(open(os.path.join(a.fs, ffile), encoding="utf-8").read(), fname)
            ok_fs, _ = compare(dc, mutate(fc))
            ok_dcs, _ = compare(mutate(dc), fc)
            caught += (not ok_fs) and (not ok_dcs)
        sc_ok = caught == len(PORTED)
        out.append("Self-check: a one-character change was reported as FAIL for %d of %d "
                   "functions (in each package): %s" % (caught, len(PORTED),
                                                       "OK" if sc_ok else "FAILED"))
    log = os.path.join(a.fs, "tools", "dcs_port", "check_port.log")
    with open(log, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out))
    sys.exit(0 if (n_fail == 0 and sc_ok) else 1)


if __name__ == "__main__":
    main()
