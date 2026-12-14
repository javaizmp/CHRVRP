"""Effect of the Lagrangian bound in the branch-and-price, by number of demand nodes.

With the bound: method bp in ./runs (re-run of the 2026-10 bp jobs with the current code,
which records the counters). Without: method bpnolagr in ./runs.
Only instances solved to optimality in both variants are used; instances that hit the
time limit in either variant are listed and left out.

Columns per group (d30, d40, d50, d60), all medians over the instances of the group:
  n             instances used
  time with / without
                solution time (s) with and without the bound
  LP with / without
                LP solves (master LP re-optimisations, all bisection steps)
  ratio         median over instances of (LP solves with) / (LP solves without);
                below 1 means the bound saves work on a typical instance
  fewer         instances where the run with the bound needs fewer LP solves
  pruned early  share of the nodes of the run with the bound (%) that were pruned
                because the Lagrangian bound z_RMP + sum_k min_rc_k was positive while
                pricing was still generating columns (cg.inf_early); without the bound,
                column generation would have continued at such a node until no column
                was found

The two variants do not explore the same tree (stopping column generation early leaves a
different column pool, so incumbents and branching differ later), which is why "ratio"
and "fewer" are reported next to the medians.

Usage: .venv\\Scripts\\python.exe experiments\\2026-12_lagrangian\\summarize.py
Writes summary.csv next to this script and prints the table.
"""
import csv
import glob
import json
import os
import statistics

here = os.path.dirname(os.path.abspath(__file__))
GROUPS = ("d30", "d40", "d50", "d60")
WITH, WITHOUT = "bp", "bpnolagr"
RUNS = os.path.join(here, "runs")


def load(method, group):
    out = {}
    for d in sorted(glob.glob(os.path.join(RUNS, "P*_%s_*_%s" % (group, method)))):
        js = glob.glob(os.path.join(d, "*.bp.json"))
        if not js:
            continue
        b = json.load(open(js[0]))
        cg = b["cg"]
        nodes = sum(cg[p][k] for p in "AB" for k in ("nodes_feasible", "inf_early", "inf_conv"))
        label = os.path.basename(d).split("_", 1)[1].rsplit("_", 1)[0]
        out[label] = {"time": b["time"], "obj": b["obj"], "tl": b["status"] != "optimal",
                      "lp": b["lp_solves"],
                      "early": 100.0 * sum(cg[p]["inf_early"] for p in "AB") / max(nodes, 1)}
    return out


def median(xs):
    return statistics.median(xs) if xs else None


rows = []
for g in GROUPS:
    a, b = load(WITH, g), load(WITHOUT, g)
    common = set(a) & set(b)
    if not common:
        continue
    tl = sorted(lab for lab in common if a[lab]["tl"] or b[lab]["tl"])
    if tl:
        print("%s: excluded (time limit in a variant): %s" % (g, ", ".join(tl)))
    labs = sorted(common - set(tl))
    for lab in labs:
        if abs(a[lab]["obj"] - b[lab]["obj"]) > 1e-3:
            print("WARNING %s: optimum %.4f with the bound, %.4f without"
                  % (lab, a[lab]["obj"], b[lab]["obj"]))
    rows.append({
        "group": g, "n": len(labs),
        "time_with": median([a[l]["time"] for l in labs]),
        "time_without": median([b[l]["time"] for l in labs]),
        "lp_with": median([a[l]["lp"] for l in labs]),
        "lp_without": median([b[l]["lp"] for l in labs]),
        "lp_ratio": median([a[l]["lp"] / b[l]["lp"] for l in labs]),
        "fewer_lp": sum(a[l]["lp"] < b[l]["lp"] for l in labs),
        "pruned_early_pct": median([a[l]["early"] for l in labs]),
    })

if not rows:
    raise SystemExit("no instance finished in both variants yet")

with open(os.path.join(here, "summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)


def fmt(v, d=1):
    return "-" if v is None else ("%.*f" % (d, v))


head = ("group", "n", "time with", "time w/o", "LP with", "LP w/o", "ratio", "fewer",
        "pruned early %")
print("%-5s %3s | %9s %9s | %8s %8s | %5s %6s | %14s" % head)
for r in rows:
    print("%-5s %3d | %9s %9s | %8s %8s | %5s %6s | %14s"
          % (r["group"], r["n"], fmt(r["time_with"]), fmt(r["time_without"]),
             fmt(r["lp_with"], 0), fmt(r["lp_without"], 0), fmt(r["lp_ratio"], 2),
             "%d/%d" % (r["fewer_lp"], r["n"]), fmt(r["pruned_early_pct"])))
print("All columns except n and fewer are medians over the instances of the group.")
