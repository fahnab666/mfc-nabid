#!/usr/bin/env python3
"""Products-ambient shock tube for comparing JWL mixture closures.

MFC_JWL_MODE    pt (Fast PT relaxation, default), matrix (4x4 PT), frozen (no relaxation),
                cw, ed, additive (closed-form closure, jwl_closure = 1, 2, 3)
MFC_JWL_START   start of the PT solve, jwl_pt_start 0 to 7 (pt and matrix only)
MFC_JWL_AMBIENT air (default) or water
MFC_JWL_CELLS   cells (default 400)

Synthetic JWL coefficients: a solver comparison case, not a material calibration.
"""

import json
import math
import os

mode = os.environ.get("MFC_JWL_MODE", "pt").strip().lower()
start = int(os.environ.get("MFC_JWL_START", "0"))
ambient = os.environ.get("MFC_JWL_AMBIENT", "air").strip().lower()
cells = int(os.environ.get("MFC_JWL_CELLS", "400"))
closure = {"cw": 1, "ed": 2, "additive": 3}.get(mode, 0)
if mode not in ("pt", "matrix", "frozen", "cw", "ed", "additive") or ambient not in ("air", "water"):
    raise ValueError("unknown MFC_JWL_MODE or MFC_JWL_AMBIENT")

A, B, R1, R2, omega, rho0, cv_j, t0 = 2e10, 1e8, 4.0, 1.1, 0.3, 1000.0, 1000.0, 300.0
if ambient == "air":
    gamma_a, pi_a, cv_a, rho_r, eos_a = 0.4, 0.0, 718.0, 1.2, "ideal_gas"
else:
    gamma_a, pi_a, cv_a, rho_r, eos_a = 3.4, 6.0e8, 588.3, 1000.0, "stiffened_gas"
p_r, p_l, rho_l, trace = 1.0e5, 3.0e7, 50.0, 1.0e-6

# products temperature at (rho_l, p_l), and each trace phase at the pressure and temperature of its side
pref = A * math.exp(-R1 * rho0 / rho_l) + B * math.exp(-R2 * rho0 / rho_l)
T_l = (p_l - pref) / (omega * rho_l * cv_j) + t0 * (rho_l / rho0) ** omega
T_r = (p_r + pi_a) / (gamma_a * rho_r * cv_a)
rho_a_l = (p_l + pi_a) / (gamma_a * cv_a * T_l)


def products_density(p, T):
    lo, hi = 1e-3, 3 * rho0
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        f = A * math.exp(-R1 * rho0 / mid) + B * math.exp(-R2 * rho0 / mid) + omega * mid * cv_j * (T - t0 * (mid / rho0) ** omega) - p
        lo, hi = (lo, mid) if f > 0 else (mid, hi)
    return math.sqrt(lo * hi)


rho_j_r = products_density(p_r, T_r)
case = {
    "run_time_info": "T",
    "x_domain%beg": 0.0,
    "x_domain%end": 1.0,
    "m": cells - 1,
    "n": 0,
    "p": 0,
    "cfl_adap_dt": "T",
    "cfl_target": 0.4,
    "n_start": 0,
    "t_stop": 2.0e-4 if ambient == "air" else 1.0e-4,
    "t_save": 5.0e-5 if ambient == "air" else 2.5e-5,
    "num_patches": 2,
    "model_eqns": 2,
    "num_fluids": 2,
    "relax": "T" if mode in ("pt", "matrix") else "F",
    "mpp_lim": "T",
    "mixture_err": "T",
    "alt_soundspeed": "F",
    "time_stepper": 3,
    "weno_order": 5,
    "weno_eps": 1e-16,
    "mapped_weno": "T",
    "riemann_solver": 2,
    "wave_speeds": 1,
    "avg_state": 2,
    "bc_x%beg": -3,
    "bc_x%end": -3,
    "format": 1,
    "precision": 2,
    "prim_vars_wrt": "T",
    "parallel_io": "T",
    "patch_icpp(1)%geometry": 1,
    "patch_icpp(1)%x_centroid": 0.15,
    "patch_icpp(1)%length_x": 0.3,
    "patch_icpp(1)%vel(1)": 0.0,
    "patch_icpp(1)%pres": p_l,
    "patch_icpp(1)%alpha_rho(1)": (1 - trace) * rho_l,
    "patch_icpp(1)%alpha_rho(2)": trace * rho_a_l,
    "patch_icpp(1)%alpha(1)": 1 - trace,
    "patch_icpp(1)%alpha(2)": trace,
    "patch_icpp(2)%geometry": 1,
    "patch_icpp(2)%x_centroid": 0.65,
    "patch_icpp(2)%length_x": 0.7,
    "patch_icpp(2)%vel(1)": 0.0,
    "patch_icpp(2)%pres": p_r,
    "patch_icpp(2)%alpha_rho(1)": trace * rho_j_r,
    "patch_icpp(2)%alpha_rho(2)": (1 - trace) * rho_r,
    "patch_icpp(2)%alpha(1)": trace,
    "patch_icpp(2)%alpha(2)": 1 - trace,
    "fluid_pp(1)%eos": "jwl",
    "fluid_pp(1)%jwl_a": A,
    "fluid_pp(1)%jwl_b": B,
    "fluid_pp(1)%jwl_r1": R1,
    "fluid_pp(1)%jwl_r2": R2,
    "fluid_pp(1)%jwl_omega": omega,
    "fluid_pp(1)%jwl_rho0": rho0,
    "fluid_pp(1)%jwl_t0": t0,
    "fluid_pp(1)%cv": cv_j,
    "fluid_pp(2)%eos": eos_a,
    "fluid_pp(2)%gamma": 1 / gamma_a,
    "fluid_pp(2)%cv": cv_a,
}
if eos_a == "stiffened_gas":
    case["fluid_pp(2)%pi_inf"] = (1 + 1 / gamma_a) * pi_a
if mode in ("pt", "matrix"):
    case["relax_model"] = 5 if mode == "pt" else 7
    case["jwl_pt_start"] = start
if closure:
    case["jwl_closure"] = closure
print(json.dumps(case))
