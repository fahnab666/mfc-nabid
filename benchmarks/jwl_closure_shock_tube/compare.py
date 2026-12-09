#!/usr/bin/env python3
"""Final pressure of every run against Fast PT with the default start, and the cost of each.
Needs h5py (MFC's build/venv has it). Writes RESULTS.md."""

import glob
import os
import re

import h5py
import numpy as np


def field(d, name="pres"):
    ranks = sorted(glob.glob(f"{d}/silo_hdf5/p[0-9]*"), key=lambda r: int(r.split("/p")[-1]))
    step = max(int(os.path.basename(f)[:-5]) for f in glob.glob(f"{ranks[0]}/*.silo"))
    out = []
    for r in ranks:
        with h5py.File(f"{r}/{step}.silo", "r") as f:
            out.append(np.array(f[f[name].attrs["silo"]["value0"].decode()]).ravel())
    return np.concatenate(out)


def cost(d):
    log = open(f"{d}/run.log").read()
    blk = log.split("JWL PT relaxation")[-1] if log.count("JWL PT relaxation") > 1 else ""
    m = re.search(r"mean\s+([\d.]+), max (\d+)", blk)
    ns = re.search(r"\(all ranks\)\s+([\dE.+-]+)", blk)
    srhs = float(open(f"{d}/time_data.dat").read().split()[-2])
    return srhs, (m.group(1), m.group(2)) if m else ("", ""), f"{float(ns.group(1)):.0f}" if ns else ""


lines = [
    "# Shock tube: closures and PT starts",
    "",
    "Error is max|p - p_ref|/max p_ref at t_stop, p_ref from Fast PT with the default start. "
    "Time per RHS is the whole step on the slowest rank. Newton counts and ns per cell are the relaxation loop alone.",
]
for amb in ("air", "water"):
    ref = field(f"runs/{amb}_pt_0")
    lines += ["", f"## {amb}", "", "| Run | p error | s per RHS | mean Newton | max Newton | ns per cell |", "|---|---|---|---|---|---|"]
    for d in sorted(glob.glob(f"runs/{amb}_*")):
        p = field(d)
        srhs, (mean, mx), ns = cost(d)
        err = np.max(np.abs(p - ref)) / np.max(np.abs(ref)) if np.all(np.isfinite(p)) else float("nan")
        lines.append(f"| {os.path.basename(d)[len(amb) + 1:]} | {err:.2e} | {srhs:.2e} | {mean} | {mx} | {ns} |")
open("RESULTS.md", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
