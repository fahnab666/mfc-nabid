#!/usr/bin/env python3
"""Cells with a known PT equilibrium for the kernel benchmark.

p, T and the products volume fraction are drawn at random, each material density follows from its own
equation of state at (p, T), and the two are mixed. The cell (m_j, m_a, rho e) then has the drawn state
as its exact equilibrium. Same construction as checks/t53_cws_water.py of the paper.

TNT products (Lee, Hornig and Kury 1968 set as tabulated by Dobratz 1981, c_v a model input) mixed with
perfect-gas air or stiffened water, as in checks/ptcw.py, or with the equilibrium air of air/eqair_fit.json
(the paper's checks/eqair.py), whose energy u_a(T) and molar mass M(T) are quadratic in T on each piece.
The last number of the header line is the air flag of m_jwl_pt (1 for equilibrium air).

Usage: python3 make_cells.py [n] [seed]   writes cells_air.txt, cells_water.txt and cells_eqair.txt
"""

import json
import sys
from pathlib import Path

import numpy as np

TNT = dict(A=371.2e9, B=3.231e9, R1=4.15, R2=0.95, om=0.30, r0=1630.0, cvp=613.5)
AMBIENT = {"air": dict(G=0.4, pi=0.0, cva=718.0), "water": dict(G=3.4, pi=6.0e8, cva=588.3)}
FIT = json.loads((Path(__file__).parent / "air" / "eqair_fit.json").read_text())
AMBIENT["eqair"] = dict(G=FIT["R_u"] / (FIT["M_L"] * FIT["cv_L"]), pi=0.0, cva=FIT["cv_L"])


def eqair(T):
    """u_a(T) from u_a(0) = 0 and M(T) of the equilibrium air, constant c_v and M below the fit"""
    lo = np.array([x[0] for x in FIT["u_pieces"]])
    k = np.clip(np.searchsorted(lo, T, "right") - 1, 0, len(lo) - 1)
    U, M = np.array(FIT["u_pieces"])[k], np.array(FIT["M_pieces"])[k]
    u = (U[:, 2] * T + U[:, 3]) * T + U[:, 4]
    m = (M[:, 2] * T + M[:, 3]) * T + M[:, 4]
    low = T <= FIT["T_lo"]
    return np.where(low, FIT["cv_L"] * T, u), np.where(low, FIT["M_L"], m)


def cold(rho):
    V = TNT["r0"] / rho
    ea, eb = TNT["A"] * np.exp(-TNT["R1"] * V), TNT["B"] * np.exp(-TNT["R2"] * V)
    return (ea / TNT["R1"] + eb / TNT["R2"]) / TNT["r0"], ea + eb


def cells(amb, n, rng):
    a = AMBIENT[amb]
    p = 10 ** rng.uniform(5, 10.3, n)
    T = 10 ** rng.uniform(np.log10(300.0), 4.0, n)
    al = rng.uniform(0.02, 0.98, n)
    f = lambda lv: cold(TNT["r0"] / np.exp(lv))[1] + TNT["om"] * TNT["cvp"] * TNT["r0"] / np.exp(lv) * T - p
    lo = np.full(n, np.log(0.05))
    hi = np.full(n, np.log(1e6))
    ok = f(lo) >= 0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        up = f(mid) > 0
        lo = np.where(up, mid, lo)
        hi = np.where(up, hi, mid)
    rp = TNT["r0"] / np.exp(0.5 * (lo + hi))
    if amb == "eqair":
        ua, M = eqair(T)
        ra = p * M / (FIT["R_u"] * T)
        mj, ma = al * rp, (1 - al) * ra
        rhoe = mj * (cold(rp)[0] + TNT["cvp"] * T) + ma * ua
    else:
        ra = (p + a["pi"]) / (a["G"] * a["cva"] * T)
        mj, ma = al * rp, (1 - al) * ra
        rhoe = mj * (cold(rp)[0] + TNT["cvp"] * T) + ma * (a["cva"] * T + a["pi"] / ra)
    return a, np.column_stack([mj, ma, rhoe, p, T, al])[ok]


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 2026
    for k, amb in enumerate(("air", "water", "eqair")):
        a, c = cells(amb, n, np.random.default_rng(seed + k))
        with open(f"cells_{amb}.txt", "w") as fh:
            fh.write(f"{TNT['A']!r} {TNT['B']!r} {TNT['R1']!r} {TNT['R2']!r} {TNT['om']!r} {TNT['r0']!r} 0.0 " f"{TNT['cvp']!r} {a['cva']!r} {a['G']!r} {a['pi']!r} {int(amb == 'eqair')}\n{len(c)}\n")
            np.savetxt(fh, c, fmt="%.17e")
        print(f"cells_{amb}.txt: {len(c)} cells")


if __name__ == "__main__":
    main()
