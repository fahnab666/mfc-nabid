#!/usr/bin/env python3
"""Three-dimensional spherical products charge in a closed box, for comparing JWL mixture closures.

A sphere of hot products at the corner of an eighth domain expands into the ambient fluid. Every boundary reflects, so
the blast returns from the far walls and crosses the mixed zone at the products front again.

MFC_JWL_MODE    pt (Fast PT relaxation, default), matrix (4x4 PT), frozen (no relaxation),
                cw, ed, additive (closed-form closure, jwl_closure = 1, 2, 3)
MFC_JWL_START   start of the PT solve, jwl_pt_start 0 to 7 (pt and matrix only)
MFC_JWL_AMBIENT air (default) or water
MFC_JWL_CELLS   cells per direction (default 64)
MFC_JWL_TSTOP   end time in seconds (default: two blast transits of the box)
MFC_JWL_SAVES   number of saves (default 8)
MFC_JWL_WENO    WENO order, 3 or 5 (default 3: with WENO5 the reconstruction drove the energy of a 3D products cell
                negative in air and water, a scheme limit, not the closure)

Products EOS: Lee, Hornig and Kury (1968), as tabulated in Dobratz (1981), Table 8-7.
The constant-caloric model uses the same TNT coefficients, products heat capacity
and zero cold-curve constant as the paper's standalone model. The initial charge
is an expanded, hot products state from the original corner-charge verification
geometry, not a CJ initiation calculation.
Pending diagnostic extension (do not set these on the present solver):
MFC_PT_TOL, MFC_MATRIX_TOL: optional solver tolerances (unset uses legacy defaults).
MFC_PT_DIAGNOSTICS: 1 enables above-root and acoustic statistics; 0 is legacy behavior.
MFC_PT_RESTORE: 1 optionally accepts an admissible below-root correction.
"""

import json
import math
import os

mode = os.environ.get("MFC_JWL_MODE", "pt").strip().lower()
start = int(os.environ.get("MFC_JWL_START", "0"))
ambient = os.environ.get("MFC_JWL_AMBIENT", "air").strip().lower()
cells = int(os.environ.get("MFC_JWL_CELLS", "64"))
saves = int(os.environ.get("MFC_JWL_SAVES", "8"))
weno = int(os.environ.get("MFC_JWL_WENO", "3"))
closure = {"cw": 1, "ed": 2, "additive": 3}.get(mode, 0)
if mode not in ("pt", "matrix", "frozen", "cw", "ed", "additive") or ambient not in ("air", "water"):
    raise ValueError("unknown MFC_JWL_MODE or MFC_JWL_AMBIENT")

A, B, R1, R2, omega, rho0, cv_j, t0 = 371.2e9, 3.231e9, 4.15, 0.95, 0.30, 1630.0, 613.5, 0.0
if ambient == "air":
    gamma_a, pi_a, cv_a, rho_r, eos_a = 0.4, 0.0, 718.0, 1.2, "ideal_gas"
else:
    gamma_a, pi_a, cv_a, rho_r, eos_a = 3.4, 6.0e8, 588.3, 1000.0, "stiffened_gas"
p_r, p_l, rho_l, trace = 1.0e5, 3.0e7, 50.0, 1.0e-6
L, radius = 0.5, 0.15
t_stop = float(os.environ.get("MFC_JWL_TSTOP", "8.0e-4" if ambient == "air" else "4.0e-4"))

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
dirs = "xyz"[:3]
case = {
    "run_time_info": "T",
    "m": cells - 1,
    "n": cells - 1,
    "p": cells - 1,
    "cfl_adap_dt": "T",
    "cfl_target": 0.4,
    "n_start": 0,
    "t_stop": t_stop,
    "t_save": t_stop / saves,
    "num_patches": 2,
    "model_eqns": 2,
    "num_fluids": 2,
    "relax": "T" if mode in ("pt", "matrix") else "F",
    "mpp_lim": "T",
    "mixture_err": "T",
    "alt_soundspeed": "F",
    "time_stepper": 3,
    "weno_order": weno,
    "weno_eps": 1e-16,
    "mapped_weno": "T",
    "riemann_solver": 2,
    "wave_speeds": 1,
    "avg_state": 2,
    "format": 2,
    "precision": 2,
    "prim_vars_wrt": "F",
    "pres_wrt": "T",
    "alpha_wrt(1)": "T",
    "rank_time_wrt": "T",
    "parallel_io": "T",
    # ambient fluid everywhere, then the charge at the corner
    "patch_icpp(1)%geometry": 9,
    "patch_icpp(1)%pres": p_r,
    "patch_icpp(1)%alpha_rho(1)": trace * rho_j_r,
    "patch_icpp(1)%alpha_rho(2)": (1 - trace) * rho_r,
    "patch_icpp(1)%alpha(1)": trace,
    "patch_icpp(1)%alpha(2)": 1 - trace,
    "patch_icpp(2)%geometry": 8,
    "patch_icpp(2)%radius": radius,
    "patch_icpp(2)%alter_patch(1)": "T",
    "patch_icpp(2)%pres": p_l,
    "patch_icpp(2)%alpha_rho(1)": (1 - trace) * rho_l,
    "patch_icpp(2)%alpha_rho(2)": trace * rho_a_l,
    "patch_icpp(2)%alpha(1)": 1 - trace,
    "patch_icpp(2)%alpha(2)": trace,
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
for i, d in enumerate(dirs, 1):
    case[f"{d}_domain%beg"] = 0.0
    case[f"{d}_domain%end"] = L
    case[f"bc_{d}%beg"] = -2
    case[f"bc_{d}%end"] = -2
    case[f"patch_icpp(1)%{d}_centroid"] = L / 2
    case[f"patch_icpp(1)%length_{d}"] = L
    case[f"patch_icpp(2)%{d}_centroid"] = 0.0
    for k in (1, 2):
        case[f"patch_icpp({k})%vel({i})"] = 0.0
if eos_a == "stiffened_gas":
    case["fluid_pp(2)%pi_inf"] = (1 + 1 / gamma_a) * pi_a
if mode in ("pt", "matrix"):
    case["relax_model"] = 5 if mode == "pt" else 7
    case["jwl_pt_start"] = start
    for env, parameter in (("MFC_PT_TOL", "jwl_pt_tol"), ("MFC_MATRIX_TOL", "jwl_matrix_tol")):
        if env in os.environ:
            case[parameter] = float(os.environ[env])
    if os.environ.get("MFC_PT_DIAGNOSTICS", "0") == "1":
        case["jwl_pt_diagnostics"] = "T"
    if os.environ.get("MFC_PT_RESTORE", "0") == "1":
        case["jwl_pt_restore"] = "T"
if closure:
    case["jwl_closure"] = closure
print(json.dumps(case))
