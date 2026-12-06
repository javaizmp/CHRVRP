"""Driver for IL's branch-and-cut for A_z-f (chrvrp_azf.py, unchanged) on our .tsp instances.

This is the project's branch-and-cut for A_z-f (cut-set inequalities + tailored Benders cuts);
it replaced expt_agg.py mode 2, which was about 2.8x slower on S1-S10.

Usage (run by experiments/2026-10/run_jobs.ps1, method 'azfil', in the job's run folder):
    python azf_il.py <instance.tsp> <Q>
Threads and time limit come from CHRVRP_THREADS / CHRVRP_TIMELIMIT, as for the other solvers.

This follows chrvrp_azf.solve_bc with all lower bounds LB1-LB4. The only additions are CPLEX
parameters that keep the search tree on disk, so long runs do
not exhaust RAM; they do not change the search. Writes agg<base>.rs in the format of
expt_agg.py: summary line, objective, status, time, gap, bound, nodes.
"""
import os
import sys
import time

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import chrvrp_io
import chrvrp_azf as M

path, Q = sys.argv[1], int(sys.argv[2])
threads = int(os.environ.get('CHRVRP_THREADS', 6))
time_limit = float(os.environ.get('CHRVRP_TIMELIMIT', 3600))

# ours: suppliers 0..s-1, demand s..s+d-1, depots s+d..; IL's: depots, suppliers, demand
s, v, d, dist = chrvrp_io.read_dat_file(path)
order = list(range(s + d, s + d + v)) + list(range(s)) + list(range(s, s + d))
inst = M.Instance(v, s, d, Q, [[dist[i][j] for j in order] for i in order])

mdl, x, w, z = M.build_master(inst, lower_bounds=True)
mdl.parameters.timelimit = time_limit
mdl.parameters.threads = threads
mdl.parameters.mip.strategy.file = 3
mdl.parameters.workdir = '.'
mdl.parameters.mip.limits.treememory = 60000
cb = mdl.register_callback(M.CutCallback)
cb.inst, cb.x, cb.w, cb.z = inst, x, w, z
cb.var_list = list(x.values()) + list(w.values()) + [z]
log = open('azf_il.log', 'w')
t0 = time.time()
sol = mdl.solve(log_output=log)
wall = time.time() - t0
log.close()

det = mdl.solve_details
print('status', det.status, det.status_code, 'time', det.time, 'wall', wall)
print('cuts: cut-set', cb.n_cutset, 'Benders', cb.n_benders)
if sol is None:
    sys.exit(1)
obj = sol.objective_value
if det.status_code in (101, 102):
    routes = M.extract_routes(inst, sol, x, w)
    print('CHECK OK, makespan', M.check_solution(inst, routes, obj))
base = os.path.splitext(os.path.basename(path))[0]
with open('agg' + base + '.rs', 'w') as f:
    f.write('SUMMARY ######### current_val,sol_status,total_time,last_gap,last_bound,nodes \n')
    f.write('%s\n%d\n%s\n%s\n%s\n%d\n' % (round(obj, 2), det.status_code, round(det.time, 2),
                                         round(det.mip_relative_gap, 2), round(det.best_bound, 2),
                                         det.nb_nodes_processed))
