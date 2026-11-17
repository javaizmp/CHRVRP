"""Summarise the supplier-layer test (run from the project root):
    .venv\\Scripts\\python.exe experiments\\2026-11_nosupplier\\summarize.py
Per instance: LP relaxations with/without suppliers, and median / mean time and nodes
of zxgsec vs zxgsec_nosup over the seeds (time = CPLEX time from the .tsprs file).
"""
import csv
import os
import statistics as st

here = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(here, 'results_runs.csv'), encoding='utf-8-sig')))
by = {}
for r in rows:
    by.setdefault((r['label'], r['method'], r['LPREL'], r['LB']), []).append(r)

labels = sorted({r['label'] for r in rows}, key=lambda s: int(s[1:]))
print('%-4s %9s %9s %9s %9s | %8s %8s %7s %7s | %8s %8s | %s'
      % ('inst', 'LP', 'LPnosup', 'LP1234', 'LPns1234', 't_med', 'tns_med', 'n_med', 'nns_med',
         't_mean', 'tns_mean', 'obj (all seeds)'))
tot = {'zxgsec': [], 'zxgsec_nosup': []}
wins = 0
for lab in labels:
    lp = [by.get((lab, m, '1', lb), [{'lp': ''}])[0]['lp'] for m in ('zxdefault', 'zxdefault_nosup') for lb in ('', '1234')]
    g = {m: by.get((lab, m, '0', '1234'), []) for m in tot}
    t = {m: [float(r['time']) for r in g[m] if r['time']] for m in tot}
    n = {m: [int(r['nodes']) for r in g[m] if r['nodes']] for m in tot}
    objs = sorted({r['obj'] for m in tot for r in g[m]})
    stats = {m: (st.median(t[m]), st.median(n[m]), st.mean(t[m])) if t[m] else (float('nan'),) * 3 for m in tot}
    for m in tot:
        tot[m] += t[m]
    if t['zxgsec_nosup'] and t['zxgsec'] and stats['zxgsec_nosup'][0] < stats['zxgsec'][0]:
        wins += 1
    print('%-4s %9s %9s %9s %9s | %8.2f %8.2f %7d %7d | %8.2f %8.2f | %s'
          % (lab, lp[0][:9], lp[2][:9], lp[1][:9], lp[3][:9],
             stats['zxgsec'][0], stats['zxgsec_nosup'][0], stats['zxgsec'][1], stats['zxgsec_nosup'][1],
             stats['zxgsec'][2], stats['zxgsec_nosup'][2], ' '.join(objs)))
for m in tot:
    if tot[m]:
        print('%s: total %.1f s over %d runs, mean %.2f s' % (m, sum(tot[m]), len(tot[m]), st.mean(tot[m])))
print('nosup faster by median on %d of %d instances' % (wins, len(labels)))
