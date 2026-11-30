"""Writes tests/testthat/test-combtest_fast.R from test_template.R and the
output of test_expected.py (test_expected_output.txt), and reads the values
back from the written file, so that no value is copied by hand.

Run from this folder: python3 -B make_r_test.py ../../tests/testthat/test-combtest_fast.R
"""
import os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
out_path = sys.argv[1]
L = {}
for line in open(os.path.join(HERE, "test_expected_output.txt")).read().splitlines():
    k, v = line.split(": ", 1)
    L[k] = v.split(" ")
tpl = open(os.path.join(HERE, "test_template.R")).read()

def r_tokens(key, kind):
    toks = L[key]
    out = []
    for t in toks:
        if t == "NA":
            out.append("NA")
        elif t in ("TRUE", "FALSE"):
            out.append(t)
        elif kind == "int":
            out.append(t + "L")
        else:
            out.append(t)
    return out

def wrap(tokens, indent, first_col):
    lines, cur, col0 = [], "", first_col
    for t in tokens:
        add = (", " if cur else "") + t
        if col0 + len(cur) + len(add) > 94 and cur:
            lines.append(cur + ",")
            cur = t
            col0 = len(indent)
        else:
            cur += add
    lines.append(cur)
    return ("\n" + indent).join(lines)

def repl(m):
    key, kind = m.group(1), m.group(2)
    line_start = tpl.rfind("\n", 0, m.start()) + 1
    return wrap(r_tokens(key, kind), "    ", m.start() - line_start)

res = re.sub(r"@@([A-Za-z0-9_.]+?)(?::(int))?@@", repl, tpl)
assert "@@" not in res
open(out_path, "w").write(res)

# read back: every c(...) that replaced a placeholder must give the tokens of the output
keys = re.findall(r"c\(@@([A-Za-z0-9_.]+?)(?::(int))?@@\)", tpl)
pieces = re.split(r"c\(@@[A-Za-z0-9_.]+?(?::int)?@@\)", tpl)
pos = 0
checked = 0
for i, (key, kind) in enumerate(keys):
    before = pieces[i]
    pos = res.index(before, pos) + len(before)
    assert res[pos:pos + 2] == "c(", (key, res[pos:pos + 20])
    end = res.index(")", pos)
    body = res[pos + 2:end]
    toks = [t.strip() for t in body.replace("\n", " ").split(",")]
    toks = [t[:-1] if kind == "int" and t.endswith("L") else t for t in toks]
    assert toks == L[key], key
    pos = end + 1
    checked += 1
print("placeholders checked:", checked, "keys:", len(set(k for k, _ in keys)))
