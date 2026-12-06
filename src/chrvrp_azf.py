"""
Aggregated flow-based model A_{z-f} for the crowdsourced humanitarian relief
vehicle routing problem (CHR-VRP), solved as a compact MILP with CPLEX (docplex).

Equation numbers refer to main_IL.tex.

Nodes
    depots    N_k : one per vehicle (Layer 1)
    suppliers N_s : supply points    (Layer 2)
    demand    N_d : people in need   (Layer 3)
Arcs
    depot -> supplier, supplier -> demand, demand -> demand, demand -> depot
Variables
    x[i,j]      binary      arc (i,j) is used by some vehicle (aggregated)
    w[i,k]      binary      node i is visited by vehicle k
    f[i,j,m,k]  continuous  flow of vehicle k towards node m on arc (i,j)
    z           continuous  min-max rescue time (latest arrival at a demand node)

Requirements:  pip install docplex cplex
(the free Community Edition of CPLEX is limited to 1000 variables/constraints)

Two solution methods are available:
    compact (default)  the full model with flow variables, solved by CPLEX
    --bc               branch-and-cut: the flow variables are projected out and replaced
                       by the cut-set inequalities (5.8) and the tailored Benders cuts
                       (7.3), with the closed-form coefficients of Proposition 9

Usage
    python chrvrp_azf.py --random 3 2 8 --Q 4 --seed 1
    python chrvrp_azf.py --random 3 2 8 --Q 4 --seed 1 --bc
    python chrvrp_azf.py --instance my_instance.json
    python chrvrp_azf.py --random 2 1 4 --Q 3 --check     (compare with brute force)

JSON instance format
    {"depots": [[x,y],...], "suppliers": [[x,y],...], "demand": [[x,y],...], "Q": 4}
    Travel times are Euclidean distances. Alternatively give a full matrix under
    "t" (rows/columns ordered depots, suppliers, demand) instead of coordinates.
"""

import argparse
import itertools
import json
import math
import random

from cplex.callbacks import LazyConstraintCallback
from docplex.mp.callbacks.cb_mixin import ConstraintCallbackMixin
from docplex.mp.model import Model


# --------------------------------------------------------------------------- #
# Instance
# --------------------------------------------------------------------------- #
class Instance:
    """Node ids: depots 0..nK-1, then suppliers, then demand nodes."""

    def __init__(self, n_vehicles, n_suppliers, n_demand, Q, t):
        self.nK, self.nS, self.nD, self.Q = n_vehicles, n_suppliers, n_demand, Q
        self.K = list(range(n_vehicles))
        self.Nk = list(range(n_vehicles))                       # depot of vehicle k is node k
        self.Ns = list(range(n_vehicles, n_vehicles + n_suppliers))
        self.Nd = list(range(n_vehicles + n_suppliers, n_vehicles + n_suppliers + n_demand))
        self.Nsd = self.Ns + self.Nd
        self.N = self.Nk + self.Nsd
        self.t = t                                              # t[i][j], full matrix
        if n_vehicles * Q < n_demand:
            raise ValueError("infeasible: total capacity is smaller than the number of demand nodes")

        # arc set A
        self.A = ([(k, s) for k in self.Nk for s in self.Ns]
                  + [(s, j) for s in self.Ns for j in self.Nd]
                  + [(i, j) for i in self.Nd for j in self.Nd if i != j]
                  + [(i, k) for i in self.Nd for k in self.Nk])
        # A0: arcs that do not enter a depot (the only arcs that may carry flow, (3.11))
        self.A0 = [(i, j) for (i, j) in self.A if j not in set(self.Nk)]

    def depot(self, k):
        return k

    def h(self, k, j):
        """Shortest time from the depot of vehicle k to demand node j through a supplier."""
        return min(self.t[self.depot(k)][s] + self.t[s][j] for s in self.Ns)

    @staticmethod
    def from_coordinates(depots, suppliers, demand, Q):
        pts = list(depots) + list(suppliers) + list(demand)
        t = [[math.dist(p, q) for q in pts] for p in pts]
        return Instance(len(depots), len(suppliers), len(demand), Q, t)

    @staticmethod
    def random(n_vehicles, n_suppliers, n_demand, Q, seed=0, size=100.0):
        rng = random.Random(seed)
        pt = lambda: (rng.uniform(0, size), rng.uniform(0, size))
        return Instance.from_coordinates([pt() for _ in range(n_vehicles)],
                                         [pt() for _ in range(n_suppliers)],
                                         [pt() for _ in range(n_demand)], Q)

    @staticmethod
    def from_json(path):
        with open(path) as fh:
            d = json.load(fh)
        if "t" in d:
            return Instance(d["n_vehicles"], d["n_suppliers"], d["n_demand"], d["Q"], d["t"])
        return Instance.from_coordinates(d["depots"], d["suppliers"], d["demand"], d["Q"])


# --------------------------------------------------------------------------- #
# Lower bounds of Section 4
# --------------------------------------------------------------------------- #
def lower_bound_data(inst):
    """Returns (LB2, LB3, mu, ts) where ts[s] is the supplier term of LB4."""
    t, Nd, Ns, K = inst.t, inst.Nd, inst.Ns, inst.K
    mu = max(inst.nD - (inst.nK - 1) * inst.Q, 0)               # (4.3)
    kappa = math.ceil(inst.nD / inst.Q)                         # (4.4)

    lb2 = max(min(inst.h(k, m) for k in K) for m in Nd)         # (4.2)

    # paths through min(mu, 2) demand nodes
    def ell(k, n):                                              # from depot k through a supplier
        if n == 0:
            return 0.0
        if n == 1:
            return min(inst.h(k, j) for j in Nd)
        return min(inst.h(k, j1) + t[j1][j2] for j1 in Nd for j2 in Nd if j1 != j2)

    def from_supplier(s, n):                                    # without the leg from the depot
        if n == 1:
            return min(t[s][j] for j in Nd)
        return min(t[s][j1] + t[j1][j2] for j1 in Nd for j2 in Nd if j1 != j2)

    n = min(mu, 2) if inst.nD >= 2 else min(mu, 1)
    ell1 = sorted(ell(k, 1) for k in K)
    lb3 = max(max(ell(k, n) for k in K), ell1[kappa - 1])       # (4.5)
    ts = {s: from_supplier(s, n) for s in Ns} if mu > 0 else None
    return lb2, lb3, mu, ts


# --------------------------------------------------------------------------- #
# Model A_{z-f}
# --------------------------------------------------------------------------- #
def build_model(inst, lower_bounds=True, name="A_z-f"):
    t, K, Nk, Ns, Nd, Nsd, N, A, A0 = (inst.t, inst.K, inst.Nk, inst.Ns, inst.Nd,
                                       inst.Nsd, inst.N, inst.A, inst.A0)
    mdl = Model(name=name)

    x = mdl.binary_var_dict(A, name="x")
    w = mdl.binary_var_dict([(i, k) for i in N for k in K], name="w")
    # (3.11): flow variables exist only on the arcs of A0, i.e. f = 0 on arcs entering a depot
    f = mdl.continuous_var_dict([(i, j, m, k) for (i, j) in A0 for m in Nsd for k in K],
                                lb=0, name="f")
    z = mdl.continuous_var(lb=0, name="z")
    mdl.minimize(z)

    in_arcs = {j: [] for j in N}
    out_arcs = {i: [] for i in N}
    for (i, j) in A:
        out_arcs[i].append((i, j))
        in_arcs[j].append((i, j))
    in0 = {j: [a for a in in_arcs[j] if a[1] not in Nk] for j in N}     # restricted to A0
    out0 = {i: [a for a in out_arcs[i] if a[1] not in Nk] for i in N}

    # (3.6d) every demand node is visited by exactly one vehicle
    for j in Nd:
        mdl.add_constraint(mdl.sum(w[j, k] for k in K) == 1, ctname=f"visit_{j}")

    for k in K:
        kd = inst.depot(k)
        # (3.6f) a vehicle that visits a node leaves its depot
        for i in Nsd:
            mdl.add_constraint(w[i, k] <= w[kd, k], ctname=f"depot_use_{i}_{k}")
        # (3.6g) a vehicle does not visit the depot of another vehicle
        for i in Nk:
            if i != kd:
                mdl.add_constraint(w[i, k] == 0, ctname=f"other_depot_{i}_{k}")
        # (3.6i) capacity: Q demand nodes + depot + supplier
        mdl.add_constraint(mdl.sum(w[i, k] for i in N) <= inst.Q + 2, ctname=f"cap_{k}")
        # (3.6e), aggregated: at most one supplier per vehicle
        mdl.add_constraint(mdl.sum(x[kd, s] for s in Ns) <= 1, ctname=f"one_supplier_{k}")

    for j in N:
        # (3.6b), aggregated: balance of incoming and outgoing arcs
        mdl.add_constraint(mdl.sum(x[a] for a in in_arcs[j]) == mdl.sum(x[a] for a in out_arcs[j]),
                           ctname=f"balance_{j}")
        # (3.8) in-degree equals the number of vehicles visiting the node
        mdl.add_constraint(mdl.sum(x[a] for a in in_arcs[j]) == mdl.sum(w[j, k] for k in K),
                           ctname=f"indeg_{j}")

    # (3.9) no two-node sub-tours among demand nodes
    for i, j in itertools.combinations(Nd, 2):
        mdl.add_constraint(x[i, j] + x[j, i] <= 1, ctname=f"two_cycle_{i}_{j}")

    # (3.10) an arc leaving a demand node stays with the same vehicle
    for (i, j) in A:
        if i in Nd:                                   # j is a demand node or a depot
            for k in K:
                mdl.add_constraint(x[i, j] + w[i, k] - w[j, k] <= 1, ctname=f"same_veh_{i}_{j}_{k}")

    for k in K:
        kd = inst.depot(k)
        for m in Nsd:
            # (3.6j) flow conservation: w[m,k] units from the depot of k to m
            for i in N:
                rhs = -w[m, k] if i == kd else (w[m, k] if i == m else 0)
                mdl.add_constraint(mdl.sum(f[a[0], a[1], m, k] for a in in0[i])
                                   - mdl.sum(f[a[0], a[1], m, k] for a in out0[i]) == rhs,
                                   ctname=f"flow_{i}_{m}_{k}")
            # (3.6k), aggregated: flow only on selected arcs
            for (i, j) in A0:
                mdl.add_constraint(f[i, j, m, k] <= x[i, j], ctname=f"link_{i}_{j}_{m}_{k}")
            # (3.7) z is at least the arrival time of vehicle k at m
            mdl.add_constraint(mdl.sum(t[i][j] * f[i, j, m, k] for (i, j) in A0) <= z,
                               ctname=f"time_{m}_{k}")

    if lower_bounds:
        lb2, lb3, mu, ts = lower_bound_data(inst)
        mdl.add_constraint(z >= max(lb2, lb3), ctname="LB2_LB3")
        for k in K:
            kd = inst.depot(k)
            for m in Nd:                              # LB1, (4.1)
                mdl.add_constraint(
                    z >= mdl.sum(w[s, k] * t[kd][s] + (w[m, k] + w[s, k] - 1) * t[s][m] for s in Ns),
                    ctname=f"LB1_{k}_{m}")
            if mu > 0:                                # LB4, (4.6)
                mdl.add_constraint(z >= mdl.sum((t[kd][s] + ts[s]) * w[s, k] for s in Ns),
                                   ctname=f"LB4_{k}")

    return mdl, x, w, f, z


# --------------------------------------------------------------------------- #
# Solution handling
# --------------------------------------------------------------------------- #
def extract_routes(inst, sol, x, w):
    """Returns {k: (supplier, [demand nodes in visiting order])}; idle vehicles are omitted."""
    succ = {}
    for (i, j) in inst.A:
        if sol.get_value(x[i, j]) > 0.5:
            succ.setdefault(i, []).append(j)
    routes = {}
    for k in inst.K:
        kd = inst.depot(k)
        if not succ.get(kd):
            continue
        s = succ[kd][0]
        mine = {j for j in inst.Nd if sol.get_value(w[j, k]) > 0.5}
        heads = [j for j in succ.get(s, []) if j in mine]   # a supplier may feed several vehicles
        assert len(heads) == 1, f"vehicle {k}: expected one first demand node, found {heads}"
        seq, cur = [], heads[0]
        while cur in mine:
            seq.append(cur)
            cur = succ[cur][0]
        assert cur == kd and set(seq) == mine, f"vehicle {k}: route is not consistent with w"
        routes[k] = (s, seq)
    return routes


def route_time(inst, k, s, seq):
    time = inst.t[inst.depot(k)][s] + inst.t[s][seq[0]]
    for a, b in zip(seq, seq[1:]):
        time += inst.t[a][b]
    return time


def check_solution(inst, routes, z_value, tol=1e-5):
    """Independent feasibility check; returns the recomputed min-max rescue time."""
    served = [j for (_, seq) in routes.values() for j in seq]
    assert sorted(served) == sorted(inst.Nd), "every demand node must be served exactly once"
    assert all(len(seq) <= inst.Q for (_, seq) in routes.values()), "capacity violated"
    makespan = max(route_time(inst, k, s, seq) for k, (s, seq) in routes.items())
    assert abs(makespan - z_value) <= tol * max(1.0, makespan), \
        f"objective {z_value} differs from recomputed makespan {makespan}"
    return makespan


def solve(inst, lower_bounds=True, time_limit=3600, threads=None, log=True):
    mdl, x, w, f, z = build_model(inst, lower_bounds)
    mdl.parameters.timelimit = time_limit
    if threads:
        mdl.parameters.threads = threads
    sol = mdl.solve(log_output=log)
    if sol is None:
        return {"status": mdl.solve_details.status, "routes": None}
    routes = extract_routes(inst, sol, x, w)
    details = mdl.solve_details
    optimal = details.status_code in (101, 102)
    result = {"status": details.status, "optimal": optimal, "objective": sol.objective_value,
              "best_bound": details.best_bound, "gap": details.mip_relative_gap,
              "time": details.time, "routes": routes}
    if optimal:                                       # at a non-optimal incumbent z may exceed the makespan
        check_solution(inst, routes, sol.objective_value)
    return result


def lp_relaxation(inst, lower_bounds=True):
    """Value of the LP relaxation of A_{z-f}."""
    mdl, *_ = build_model(inst, lower_bounds)
    from docplex.mp.relax_linear import LinearRelaxer
    sol = LinearRelaxer().linear_relaxation(mdl).solve()
    return sol.objective_value


# --------------------------------------------------------------------------- #
# Branch-and-cut: cut-set inequalities and tailored Benders cuts
# --------------------------------------------------------------------------- #
def build_master(inst, lower_bounds=True, name="A_z-f_master"):
    """A_{z-f} without the flow variables: constraints (3.6j), (3.6k), (3.11) and (3.7)
    are projected out and separated in the callback below."""
    t, K, Nk, Ns, Nd, Nsd, N, A = inst.t, inst.K, inst.Nk, inst.Ns, inst.Nd, inst.Nsd, inst.N, inst.A
    mdl = Model(name=name)
    x = mdl.binary_var_dict(A, name="x")
    w = mdl.binary_var_dict([(i, k) for i in N for k in K], name="w")
    z = mdl.continuous_var(lb=0, name="z")
    mdl.minimize(z)

    in_arcs = {j: [] for j in N}
    out_arcs = {i: [] for i in N}
    for (i, j) in A:
        out_arcs[i].append((i, j))
        in_arcs[j].append((i, j))

    for j in Nd:                                                          # (3.6d)
        mdl.add_constraint(mdl.sum(w[j, k] for k in K) == 1)
    for k in K:
        kd = inst.depot(k)
        for i in Nsd:                                                     # (3.6f)
            mdl.add_constraint(w[i, k] <= w[kd, k])
        for i in Nk:                                                      # (3.6g)
            if i != kd:
                mdl.add_constraint(w[i, k] == 0)
        mdl.add_constraint(mdl.sum(w[i, k] for i in N) <= inst.Q + 2)     # (3.6i)
        mdl.add_constraint(mdl.sum(x[kd, s] for s in Ns) <= 1)            # (3.6e)
        for s in Ns:                                                      # (5.8) for S = {s}
            mdl.add_constraint(x[kd, s] >= w[s, k])
    for j in N:
        mdl.add_constraint(mdl.sum(x[a] for a in in_arcs[j]) == mdl.sum(x[a] for a in out_arcs[j]))  # (3.6b)
        mdl.add_constraint(mdl.sum(x[a] for a in in_arcs[j]) == mdl.sum(w[j, k] for k in K))         # (3.8)
    for i, j in itertools.combinations(Nd, 2):                            # (3.9)
        mdl.add_constraint(x[i, j] + x[j, i] <= 1)
    for (i, j) in A:                                                      # (3.10)
        if i in Nd:
            for k in K:
                mdl.add_constraint(x[i, j] + w[i, k] - w[j, k] <= 1)

    if lower_bounds:
        lb2, lb3, mu, ts = lower_bound_data(inst)
        mdl.add_constraint(z >= max(lb2, lb3))
        for k in K:
            kd = inst.depot(k)
            for m in Nd:
                mdl.add_constraint(
                    z >= mdl.sum(w[s, k] * t[kd][s] + (w[m, k] + w[s, k] - 1) * t[s][m] for s in Ns))
            if mu > 0:
                mdl.add_constraint(z >= mdl.sum((t[kd][s] + ts[s]) * w[s, k] for s in Ns))
    return mdl, x, w, z


def benders_coefficients(inst, k, m, d):
    """Closed-form optimal dual solution of Proposition 9 for vehicle k and demand node m.
    d[i] is the distance from the depot of k to i on the selected arcs (inf if unreachable).
    Returns (alpha_m, {(i,j): beta_ij > 0})."""
    t, L = inst.t, d[m]

    def t_G(i):                                   # shortest-path distance from i to m in (N, A0)
        if i == m:
            return 0.0
        if i in inst.Nk:
            return inst.h(i, m)                   # depot of vehicle i: through a supplier
        return t[i][m]                            # supplier or demand node: direct arc

    alpha = {i: min(d[i], L - t_G(i)) for i in inst.N}
    beta = {}
    for (i, j) in inst.A0:
        b = alpha[j] - alpha[i] - t[i][j]
        if b > 1e-9:
            beta[i, j] = b
    return alpha[m], beta


class CutCallback(ConstraintCallbackMixin, LazyConstraintCallback):
    """Separates cut-set inequalities (5.8) and tailored Benders cuts (7.3) at integer solutions."""

    def __init__(self, env):
        LazyConstraintCallback.__init__(self, env)
        ConstraintCallbackMixin.__init__(self)
        self.n_cutset = 0
        self.n_benders = 0

    def __call__(self):
        inst, x, w, z = self.inst, self.x, self.w, self.z
        sol = self.make_solution_from_vars(self.var_list)
        zbar = sol.get_value(z)
        succ = {i: [] for i in inst.N}            # selected arcs that do not enter a depot
        pred = {i: [] for i in inst.N}
        for (i, j) in inst.A0:
            if sol.get_value(x[i, j]) > 0.5:
                succ[i].append(j)
                pred[j].append(i)
        cuts = []
        for k in inst.K:
            kd = inst.depot(k)
            visited = [m for m in inst.Nsd if sol.get_value(w[m, k]) > 0.5]
            if not visited:
                continue
            d = {i: math.inf for i in inst.N}     # distances from kd on the selected arcs
            d[kd] = 0.0
            stack = [kd]
            while stack:
                i = stack.pop()
                for j in succ[i]:
                    if d[i] + inst.t[i][j] < d[j] - 1e-12:
                        d[j] = d[i] + inst.t[i][j]
                        stack.append(j)
            unreachable = [m for m in visited if d[m] == math.inf]
            if unreachable:
                # feasibility: S = nodes of N_sd from which m can be reached on the selected arcs
                done = set()
                for m in unreachable:
                    if m in done:
                        continue
                    S, stack = {m}, [m]
                    while stack:
                        j = stack.pop()
                        for i in pred[j]:
                            if i not in S and i not in inst.Nk:
                                S.add(i)
                                stack.append(i)
                    lhs = (self.model.sum(x[kd, s] for s in inst.Ns if s in S)
                           + self.model.sum(x[i, j] for (i, j) in inst.A0
                                            if j in S and i not in S and i not in inst.Nk))
                    for mm in unreachable:
                        if mm in S and mm not in done:
                            cuts.append(lhs >= w[mm, k])
                            done.add(mm)
                            self.n_cutset += 1
            else:
                # optimality: the demand node that vehicle k reaches last
                m = max((j for j in visited if j in inst.Nd), key=lambda j: d[j], default=None)
                if m is not None and d[m] > zbar + 1e-6:
                    alpha_m, beta = benders_coefficients(inst, k, m, d)
                    cuts.append(z >= alpha_m * w[m, k]
                                - self.model.sum(b * x[a] for a, b in beta.items()))
                    self.n_benders += 1
        for ct in cuts:
            lhs, sense, rhs = self.linear_ct_to_cplex(ct)
            self.add(lhs, sense, rhs)


def solve_bc(inst, lower_bounds=True, time_limit=3600, threads=None, log=True):
    """Branch-and-cut for A_{z-f} with cut-set inequalities and tailored Benders cuts."""
    mdl, x, w, z = build_master(inst, lower_bounds)
    mdl.parameters.timelimit = time_limit
    if threads:
        mdl.parameters.threads = threads
    cb = mdl.register_callback(CutCallback)
    cb.inst, cb.x, cb.w, cb.z = inst, x, w, z
    cb.var_list = list(x.values()) + list(w.values()) + [z]
    sol = mdl.solve(log_output=log)
    if sol is None:
        return {"status": mdl.solve_details.status, "routes": None}
    routes = extract_routes(inst, sol, x, w)
    details = mdl.solve_details
    optimal = details.status_code in (101, 102)
    result = {"status": details.status, "optimal": optimal, "objective": sol.objective_value,
              "best_bound": details.best_bound, "gap": details.mip_relative_gap,
              "time": details.time, "routes": routes,
              "cutset_cuts": cb.n_cutset, "benders_cuts": cb.n_benders}
    if optimal:
        check_solution(inst, routes, sol.objective_value)
    return result


# --------------------------------------------------------------------------- #
# Brute force for tiny instances (uses the reduction through h_k)
# --------------------------------------------------------------------------- #
def brute_force(inst):
    best = math.inf
    Nd = inst.Nd

    def best_route(k, subset):
        if not subset:
            return 0.0
        return min(inst.h(k, p[0]) + sum(inst.t[a][b] for a, b in zip(p, p[1:]))
                   for p in itertools.permutations(subset))

    for assign in itertools.product(inst.K, repeat=len(Nd)):
        groups = [[j for j, a in zip(Nd, assign) if a == k] for k in inst.K]
        if any(len(g) > inst.Q for g in groups):
            continue
        best = min(best, max(best_route(k, g) for k, g in zip(inst.K, groups)))
    return best


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="A_{z-f} model for the CHR-VRP (docplex / CPLEX)")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--instance", help="JSON instance file")
    src.add_argument("--random", nargs=3, type=int, metavar=("VEHICLES", "SUPPLIERS", "DEMAND"))
    ap.add_argument("--Q", type=int, help="vehicle capacity (random instances)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-lb", action="store_true", help="do not add the lower bounds LB1-LB4")
    ap.add_argument("--bc", action="store_true",
                    help="branch-and-cut with cut-set inequalities and tailored Benders cuts")
    ap.add_argument("--time-limit", type=float, default=3600)
    ap.add_argument("--threads", type=int)
    ap.add_argument("--lp", action="store_true", help="also report the LP relaxation value")
    ap.add_argument("--check", action="store_true", help="compare with brute force (tiny instances)")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    if args.instance:
        inst = Instance.from_json(args.instance)
    else:
        nk, ns, nd = args.random
        inst = Instance.random(nk, ns, nd, args.Q or math.ceil(nd / nk) + 1, args.seed)

    print(f"instance: {inst.nK} vehicles, {inst.nS} suppliers, {inst.nD} demand nodes, Q = {inst.Q}")
    if args.lp:
        print(f"LP relaxation: {lp_relaxation(inst, not args.no_lb):.4f}")
    if args.bc:
        res = solve_bc(inst, not args.no_lb, args.time_limit, args.threads, log=not args.quiet)
    else:
        res = solve(inst, not args.no_lb, args.time_limit, args.threads, log=not args.quiet)
    if res["routes"] is None:
        print("no solution found:", res["status"])
        return
    print(f"status: {res['status']}   objective: {res['objective']:.4f}   "
          f"bound: {res['best_bound']:.4f}   gap: {100 * res['gap']:.2f}%   time: {res['time']:.2f}s")
    if args.bc:
        print(f"cuts added: {res['cutset_cuts']} cut-set, {res['benders_cuts']} Benders")
    for k, (s, seq) in sorted(res["routes"].items()):
        print(f"  vehicle {k}: depot {inst.depot(k)} -> supplier {s} -> "
              + " -> ".join(map(str, seq)) + f"   (time {route_time(inst, k, s, seq):.2f})")
    if args.check:
        bf = brute_force(inst)
        print(f"brute force optimum: {bf:.4f}   ->  {'MATCH' if abs(bf - res['objective']) < 1e-4 else 'MISMATCH'}")


if __name__ == "__main__":
    main()
