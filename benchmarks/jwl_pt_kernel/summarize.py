#!/usr/bin/env python3
"""Table of cost (ns per cell, Newton updates) and pressure error per method from the bench output.
Error is |p - p_PT|/(p_PT + pi), the shifted error, on the cells where the method returns a state."""

import json

import numpy as np


def load(amb):
    rows = []
    for line in open(f"results_{amb}_summary.txt"):
        if line.startswith("#"):
            continue
        name = line[:24].strip()
        ns, ok, n, mean, mx = line[24:].split()
        rows.append(dict(method=name, ns_per_cell=float(ns), returned=int(ok), cells=int(n), mean_newton=float(mean), max_newton=int(mx)))
    with open(f"results_{amb}_errors.bin", "rb") as fh:
        ncell, nmeth = np.fromfile(fh, np.int32, 2)
        err = np.fromfile(fh, np.float64, ncell * nmeth).reshape(nmeth, ncell)
        good = np.fromfile(fh, np.int32, ncell * nmeth).reshape(nmeth, ncell).astype(bool)
    for k, r in enumerate(rows):
        e = err[k][good[k]]
        r["err_median"] = float(np.median(e)) if e.size else None
        r["err_max"] = float(e.max()) if e.size else None
    return rows


out, lines = {}, []
LABEL = {"air": "perfect-gas air", "water": "water", "eqair": "equilibrium air"}
for amb in ("air", "water", "eqair"):
    rows = load(amb)
    out[amb] = rows
    lines += [
        f'\n## TNT and {LABEL[amb]}, {rows[0]["cells"]} cells\n',
        "| Method | ns per cell | states returned | mean Newton | max Newton | median error | max error |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        f = lambda x: "" if x is None else f"{x:.2e}"
        lines.append(f'| {r["method"]} | {r["ns_per_cell"]:.0f} | {r["returned"]} | {r["mean_newton"]:.2f} | {r["max_newton"]} | {f(r["err_median"])} | {f(r["err_max"])} |')
json.dump(out, open("results.json", "w"), indent=1)
open("RESULTS.md", "w").write(
    "# JWL PT kernel benchmark\n\nOne core. Error is the shifted pressure error |p - p_PT|/(p_PT + pi) on the cells where a method returns a state.\n" + "\n".join(lines) + "\n"
)
print("\n".join(lines))
