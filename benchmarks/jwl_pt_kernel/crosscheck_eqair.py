#!/usr/bin/env python3
"""Fortran rules of m_jwl_pt with equilibrium air (mat%air = 1) against the paper's Python (checks/eqair.py).
Columns of dump_eqair.txt: CW pressure and temperature, then the products volume fraction of CW, CWS (CW without
stiffness), TSG(rho), TSG(CW) and the ideal-limit start alpha_0.
Usage: python3 crosscheck_eqair.py <paper checks folder>"""

import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import eqair
import ptcw

head = open("cells_eqair.txt").readline().split()
A, B, R1, R2, om, r0, _, cvp, cva, G, pi = map(float, head[:11])
assert int(head[11]) == 1
m = ptcw.Mat(A, B, R1, R2, om, r0, cvp, 0.0, G, pi, cva)
cells = np.loadtxt("cells_eqair.txt", skiprows=2)
fortran_out = np.loadtxt("dump_eqair.txt")
labels = ("p_CW", "T_CW", "a_CW", "a_CWS", "a_TSG(rho)", "a_TSG(CW)", "a_0")
worst, n, miss = np.zeros(7), np.zeros(7, int), np.zeros(7, int)
for (mj, ma, rhoe, *_), f in zip(cells, fortran_out):
    rho = mj + ma
    c = eqair.Cell(m, rho, rhoe / rho, mj / rho)
    p, T = c.cw()
    cw = c.cw_partition()
    tr, tc = c.tsg_partition("rho"), c.tsg_partition("cw")
    ref = [p if T > 0 and p > 0 else -1, T if T > 0 and p > 0 else -1, cw[0] if cw else -1, cw[0] if cw else -1, tr[0] if tr else -1, tc[0] if tc else -1, c.start_left()[0]]
    for k, (r, g) in enumerate(zip(ref, f)):
        if r > 0 and g > 0:
            worst[k] = max(worst[k], abs(g - r) / abs(r))
            n[k] += 1
        elif (r > 0) != (g > 0):
            miss[k] += 1
print("eqair", " ".join(f"{lab} {w:.1e} ({k}, {d} disagree on existence)" for lab, w, k, d in zip(labels, worst, n, miss)))
