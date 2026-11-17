"""Generate CHR-VRP instances (.tsp) with the scheme of `Instance Generator.py`.

Demand nodes are uniform on [0,100]^2, suppliers uniform on [20,80]^2, depots
(one per vehicle) uniform on [0,100]^2. Seeds follow the original generator:
demand 100+x, suppliers 14+x, depots 40+x for instance x. Coordinates are
written as <value>e+03, as in the existing size30/size40 files (chrvrp_io.py
divides distances by 1000). The vehicle capacity Q is not stored in the file;
it is passed to the solver.

Usage (from the project root):
    .venv\\Scripts\\python.exe data\\generator\\make_instances.py <demand> <suppliers> <vehicles> <n_instances> <out_dir>
e.g.
    .venv\\Scripts\\python.exe data\\generator\\make_instances.py 50 3 7 10 data\\instances\\size50
"""
import os
import sys

import numpy as np


def make(d, s, v, x):
    r = np.random
    r.seed(100 + x)
    dx = r.rand(d) * 100
    dy = r.rand(d) * 100
    r.seed(14 + x)
    sx = r.uniform(20, 80, 10)[:s]
    sy = r.uniform(20, 80, 10)[:s]
    r.seed(40 + x)
    vx = r.uniform(0, 100, 100)[:v]
    vy = r.uniform(0, 100, 100)[:v]
    lines = ['NAME : CHRVRP', 'COMMENT : master instance for CHRVRP',
             'EDGE_WEIGHT_TYPE : EUC_2D', 'NODE_COORD_SECTION']
    lines += ['V%d %.3fe+03 %.3fe+03' % (k + 100, vx[k], vy[k]) for k in range(v)]
    lines += ['S%d %.3fe+03 %.3fe+03' % (k, sx[k], sy[k]) for k in range(s)]
    lines += ['D%d %.3fe+03 %.3fe+03' % (k + 10, dx[k], dy[k]) for k in range(d)]
    lines.append('EOF')
    return '\n'.join(lines) + '\n'


def main():
    d, s, v, n = (int(a) for a in sys.argv[1:5])
    out = sys.argv[5]
    if v > 100 or s > 10:
        sys.exit('at most 100 vehicles and 10 suppliers')
    os.makedirs(out, exist_ok=True)
    for x in range(n):
        path = os.path.join(out, 'instance_size_%d_inst_%d.tsp' % (d, x))
        if os.path.exists(path):
            sys.exit('refusing to overwrite ' + path)
        with open(path, 'w', newline='\n') as f:
            f.write(make(d, s, v, x))
    print('%d instances written to %s' % (n, out))


if __name__ == '__main__':
    main()
