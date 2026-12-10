#!/usr/bin/env python3
"""Fortran rules in m_jwl_pt against the paper's Python (checks/ptcw.py, t35_tsg.py, t53_cws_water.py).
Run after run.sh and `build/dump cells_<amb>.txt > dump_<amb>.txt`.
Usage: python3 crosscheck.py <paper checks folder>"""

import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import ptcw
from t35_tsg import tsg

for amb in ("air", "water"):
    head = open(f"cells_{amb}.txt").readline().split()
    A, B, R1, R2, om, r0, _, cvp, cva, G, pi = map(float, head[:11])
    m = ptcw.Mat(A, B, R1, R2, om, r0, cvp, 0.0, G, pi, cva)
    cells = np.loadtxt(f"cells_{amb}.txt", skiprows=2)
    fortran_out = np.loadtxt(f"dump_{amb}.txt")
    worst = np.zeros(6)
    n = np.zeros(6, int)
    for (mj, ma, rhoe, *_), f in zip(cells, fortran_out):
        rho = mj + ma
        c = ptcw.Cell(m, rho, rhoe / rho, mj / rho)
        ec, pc, _ = ptcw.cold(m, rho)
        pih = (1 - c.w) * pi
        p = c.ob * rho * (c.e - c.w * ec) + c.w * pc - (1 + c.ob) * pih
        T = (c.e - c.w * ec - pih / rho) / c.cvm
        acw = 1 - c.b * rho * T / (p + pi) if p + pi > 0 and T > 0 else -1
        E = c.e - c.w * ec
        K = pi + c.ob * rho * E + c.w * pc
        Aq, Bq, Cq = (1 + c.ob) * pi, K + c.b * pi / c.cvm, c.b * rho * E / c.cvm
        acws = 1 - 2 * Cq / (Bq + np.sqrt(Bq * Bq - 4 * Aq * Cq)) if Bq * Bq >= 4 * Aq * Cq and E > 0 else -1
        r = tsg(c, 1 / rho)
        atr = r[0] if r else -1
        r = tsg(c, acw / (c.Y * rho)) if acw > 0 else None
        atc = r[0] if r else -1
        asg = c.a / (c.a + c.b) if pi == 0 else -1
        for k, (ref, got) in enumerate([(p, f[0]), (T, f[1]), (acw, f[2]), (acws, f[3]), (atr, f[4]), (atc, f[5])]):
            if ref > 0 and got > 0:
                worst[k] = max(worst[k], abs(got - ref) / abs(ref))
                n[k] += 1
        if pi == 0 and f[6] > 0:
            worst[5] = max(worst[5], abs(f[6] - asg) / asg)
    print(amb, " ".join(f"{lab} {w:.1e} ({k})" for lab, w, k in zip(("p_CW", "T_CW", "a_CW", "a_CWS", "a_TSG(rho)", "a_TSG(CW)/SG"), worst, n)))
