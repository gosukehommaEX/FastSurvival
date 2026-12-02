"""Writes tests/testthat/test-eventtime_fast.R from test_template_eventtime.R
and the output of test_expected.py (test_expected_output.txt), and reads the
values back from the written file, so that no value is copied by hand (the
method of tools/combtest/make_r_test.py).

Run from this folder: python3 -B make_r_test.py ../../tests/testthat/test-eventtime_fast.R
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
out_path = sys.argv[1]
L = {}
for line in open(os.path.join(HERE, "test_expected_output.txt")).read().splitlines():
    k, v = line.split(": ", 1)
    L[k] = v.split(" ")
tpl = open(os.path.join(HERE, "test_template_eventtime.R")).read()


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
    key = m.group(1)
    line_start = tpl.rfind("\n", 0, m.start()) + 1
    return wrap(L[key], "    ", m.start() - line_start)


res = re.sub(r"@@([A-Za-z0-9_.]+?)@@", repl, tpl)
assert "@@" not in res
open(out_path, "w").write(res)

# read back: every c(...) that replaced a placeholder must give the values
keys = re.findall(r"c\(@@([A-Za-z0-9_.]+?)@@\)", tpl)
pieces = re.split(r"c\(@@[A-Za-z0-9_.]+?@@\)", tpl)
pos = 0
for i, key in enumerate(keys):
    pos = res.index(pieces[i], pos) + len(pieces[i])
    assert res[pos:pos + 2] == "c(", (key, res[pos:pos + 20])
    end = res.index(")", pos)
    toks = [t.strip() for t in res[pos + 2:end].replace("\n", " ").split(",")]
    assert toks == L[key], key
    pos = end + 1
print("placeholders checked:", len(keys), "keys:", len(set(keys)))
