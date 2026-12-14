"""Pricing test: branch-and-price with and without dropping demand nodes with pi_j <= 0
from the pricing graph, by number of demand nodes.

Baseline (filter off): method bp in ../2026-12_lagrangian/runs. Filter on: method
bpnopos in ./runs. Only instances solved to optimality in both runs are used; the
others are listed and left out. Differing optima are reported as warnings (the filter
is exact, so they should not occur).

Columns per group (all medians over the instances of the group, except n and faster):
  n               instances used
  time base / drop        total solution time (s)
  pricing base / drop     time spent in pricing (s)
  labels base / drop      labels created in pricing (millions), both passes
  LP base / drop          master LP solves (the trees can differ: pricing returns
                          other columns with the filter, so later nodes can differ)
  time ratio      median over instances of (time with filter) / (time without)
  pricing ratio   same for the pricing time
  faster          instances where the run with the filter is faster in total

Usage: .venv\\Scripts\\python.exe experiments\\2026-12_pricing\\summarize.py
Writes summary.csv next to this script and prints the table.
"""
import csv
import glob
import json
import os
import statistics

here = os.path.dirname(os.path.abspath(__file__))
GROUPS = ("d30", "d40", "d50", "d60", "d90")
BASE, DROP = "bp", "bpnopos"
RUNS = {BASE: os.path.join(here, "..", "2026-12_lagrangian", "runs"), DROP: os.path.join(here, "runs")}


def load(method, group):
    out = {}
    for d in sorted(glob.glob(os.path.join(RUNS[method], "P*_%s_*_%s" % (group, method)))):
        js = glob.glob(os.path.join(d, "*.bp.json"))
        if not js:
            continue
        b = json.load(open(js[0]))
        cg = b["cg"]
        label = os.path.basename(d).split("_", 1)[1].rsplit("_", 1)[0]
        out[label] = {"time": b["time"], "pricing": b["pricing_time"], "obj": b["obj"],
                      "tl": b["status"] != "optimal", "lp": b["lp_solves"],
                      "labels": sum(cg[p]["heur_labels"] + cg[p]["exact_labels"] for p in "AB")}
    return out


def median(xs):
    return statistics.median(xs) if xs else None


rows = []
for g in GROUPS:
    a, b = load(BASE, g), load(DROP, g)
    common = set(a) & set(b)
    if not common:
        continue
    tl = sorted(lab for lab in common if a[lab]["tl"] or b[lab]["tl"])
    if tl:
        print("%s: excluded (time limit in a variant): %s" % (g, ", ".join(tl)))
    labs = sorted(common - set(tl))
    for lab in labs:
        if abs(a[lab]["obj"] - b[lab]["obj"]) > 1e-3:
            print("WARNING %s: optimum %.4f without the filter, %.4f with"
                  % (lab, a[lab]["obj"], b[lab]["obj"]))
    row = {"group": g, "n": len(labs)}
    for key in ("time", "pricing", "labels", "lp"):
        row[key + "_base"] = median([a[l][key] for l in labs])
        row[key + "_drop"] = median([b[l][key] for l in labs])
    row["time_ratio"] = median([b[l]["time"] / a[l]["time"] for l in labs])
    row["pricing_ratio"] = median([b[l]["pricing"] / a[l]["pricing"] for l in labs])
    row["faster"] = sum(b[l]["time"] < a[l]["time"] for l in labs)
    rows.append(row)

if not rows:
    raise SystemExit("no instance finished in both runs yet")

with open(os.path.join(here, "summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)


def fmt(v, d=1):
    return "-" if v is None else ("%.*f" % (d, v))


print("%-5s %3s | %8s %8s | %8s %8s | %7s %7s | %6s %6s | %5s %7s %6s"
      % ("group", "n", "time", "", "pricing", "", "labels", "(M)", "LP", "",
         "time", "pricing", ""))
print("%-5s %3s | %8s %8s | %8s %8s | %7s %7s | %6s %6s | %5s %7s %6s"
      % ("", "", "base", "drop", "base", "drop", "base", "drop", "base", "drop",
         "ratio", "ratio", "faster"))
for r in rows:
    print("%-5s %3d | %8s %8s | %8s %8s | %7s %7s | %6s %6s | %5s %7s %6s"
          % (r["group"], r["n"], fmt(r["time_base"]), fmt(r["time_drop"]),
             fmt(r["pricing_base"]), fmt(r["pricing_drop"]),
             fmt(r["labels_base"] / 1e6, 2), fmt(r["labels_drop"] / 1e6, 2),
             fmt(r["lp_base"], 0), fmt(r["lp_drop"], 0), fmt(r["time_ratio"], 2),
             fmt(r["pricing_ratio"], 2), "%d/%d" % (r["faster"], r["n"])))
print("All columns except n and faster are medians over the instances of the group.")
