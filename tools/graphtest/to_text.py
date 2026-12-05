import json, math, sys
cases = json.load(open(sys.argv[1]))
def f(x):
    if x is None: return "nan"
    if isinstance(x, str): return x
    if isinstance(x, float):
        if math.isinf(x): return "inf" if x > 0 else "-inf"
        if math.isnan(x): return "nan"
        return repr(x)
    return str(x)
out = [str(len(cases))]
for cs in cases:
    d = cs["design"]; ncol = len(d["hyp"])
    out.append(f"{d['m']} {ncol} {int(d['look_back'])} {d['fut_hyp']} {repr(d['alpha'])}")
    out.append(" ".join(map(str, d["hyp"])))
    out.append(" ".join(map(str, d["look"])))
    out.append(" ".join(map(str, d["nlook"])))
    out.append(str(len(d["fut_bound"])) + " " + " ".join(f(v) for v in d["fut_bound"]))
    out.append(str(len(cs["table"])))
    for row in cs["table"]:
        out.append(str(row["J"]) + " " + " ".join(f(v) for v in row["bounds"]) + " " + " ".join(f(v) for v in row["w"]))
    out.append(str(len(cs["trials"])))
    for t in cs["trials"]:
        out.append(" ".join(f(v) for v in t["z"]))
        out.append(" ".join(f(v) for v in t["time"]))
        out.append(" ".join(f(v) for v in t["fut_bound"]))
        out.append(" ".join(map(str, t["rej_col"])) + " " + " ".join(map(str, t["rej_at"])) + " " + str(t["fut_col"]))
        out.append(" ".join(f(v) for v in t["rej_level"]))
open(sys.argv[2], "w").write("\n".join(out) + "\n")
