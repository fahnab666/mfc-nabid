#!/usr/bin/env python3
"""Fortran parameter block of the equilibrium air in src/common/m_jwl_pt.fpp, from eqair_fit.json.

eqair_fit.json is written by checks/t65_eqair_fit.py of the paper (Cantera 3.2.0, airNASA9.yaml, air in chemical
equilibrium along the 300 bar isobar, 20 equal quadratic pieces from 300 to 20 000 K, M nonincreasing).
Usage: python3 air_table.py   prints the block between the '! equilibrium air table' markers."""

import json
from pathlib import Path

F = json.loads((Path(__file__).parent / "eqair_fit.json").read_text())
U, M = F["u_pieces"], F["M_pieces"]
widths = {round(hi - lo, 9) for lo, hi, *_ in U}
assert len(widths) == 1 and [x[:2] for x in U] == [x[:2] for x in M] and U[0][0] == F["T_lo"]


def num(x):
    s = repr(float(x))
    return s + "_wp"


def block(name, P):
    """one line per piece, closed by a comment with its temperature range (constant pieces would otherwise repeat a line)"""
    lines = [f"    real(wp), parameter :: {name}(3, air_pieces) = reshape([ &"]
    for k, (lo, hi, *c) in enumerate(P):
        sep = ", &" if k + 1 < len(P) else "], [3, air_pieces])"
        lines.append("        & " + ", ".join(num(v) for v in c) + sep + f" ! {lo:.0f} to {hi:.0f} K")
    return "\n".join(lines)


print("    ! equilibrium air table (benchmarks/jwl_pt_kernel/air/air_table.py)")
print(f"    integer, parameter :: air_pieces = {len(U)}")
print(f"    real(wp), parameter, public :: air_tlo = {num(F['T_lo'])}, air_dt = {num(widths.pop())}, air_ru = {num(F['R_u'])}")
print(f"    real(wp), parameter, public :: air_cvl = {num(F['cv_L'])}, air_ml = {num(F['M_L'])}")
print(block("air_u", U))
print(block("air_m", M))
print("    ! end of equilibrium air table")
