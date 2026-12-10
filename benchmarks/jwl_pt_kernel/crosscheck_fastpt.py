#!/usr/bin/env python3
"""s_fast_pt of m_jwl_pt from the CW start against Cell.solve(cw_first=True) of the paper's Python (checks/ptcw.py).
Compares the volume fraction, pressure, temperature and the step count cell by cell.
Run after `build/dump_fastpt cells_<amb>.txt > fastpt_<amb>.txt`.  Usage: python3 crosscheck_fastpt.py <paper checks folder>"""

import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import ptcw

for amb in ("air", "water"):
    head = open(f"cells_{amb}.txt").readline().split()
    A, B, R1, R2, om, r0, _, cvp, cva, G, pi = map(float, head[:11])
    m = ptcw.Mat(A, B, R1, R2, om, r0, cvp, 0.0, G, pi, cva)
    cells = np.loadtxt(f"cells_{amb}.txt", skiprows=2)
    out = [line.split() for line in open(f"fastpt_{amb}.txt")]
    worst = np.zeros(3)
    same_steps = steps_f = steps_p = fallback = bad = 0
    for (mj, ma, rhoe, pex, *_), f in zip(cells, out):
        rho = mj + ma
        c = ptcw.Cell(m, rho, rhoe / rho, mj / rho)
        al, s, n, ns = c.solve(cw_first=True)
        p, T = c.rep(al, s)
        fallback += c.cw_fallback
        if f[4] != "T" or c.flag > 1:
            bad += 1
            continue
        got = [float(f[0]), float(f[1]), float(f[2])]
        worst = np.maximum(worst, [abs(got[0] - al) / min(al, s), abs(got[1] - p) / (p + pi), abs(got[2] / T - 1)])
        same_steps += int(f[3]) == n + ns
        steps_f += int(f[3])
        steps_p += n + ns
    N = len(cells)
    print(f"{amb}: cells {N}, unsolved in either code {bad}, CW start refused {fallback}")
    print(f"  largest difference: split {worst[0]:.1e} (relative to the smaller fraction), shifted pressure {worst[1]:.1e}, temperature {worst[2]:.1e}")
    print(f"  mean steps Fortran {steps_f/N:.3f}, Python {steps_p/N:.3f}, same count in {same_steps} cells")
