# Mixing rules of the CW / Fast PT paper in MFC

This branch (`PT_paper_code`) puts the closed-form mixing rules of the paper 'A composition-weighted closure for detonation products mixed with an ambient fluid, and its correction to pressure-temperature equilibrium' into MFC, next to the Fast PT relaxation already on the JWL branch.

Base: `fix/jwl-ibm-pt-on-master-20261116` of fahnab666/mfc-nabid at `aa15ab5c6`, which is upstream MFlowCode/MFC master `cd2180c3` plus the JWL, Fast PT and IBM work. Upstream master has moved on since, and this branch has not been merged with it.

## What is in it

Two case parameters, both off by default. With both at 0 every path runs the code of the base branch.

### `jwl_pt_start`: the start of the PT solve (`relax = T`, `relax_model = 5` or `7`)

| Value | Start | Paper name |
|---|---|---|
| 0 | default: CW split for an ideal-gas ambient (as on the base branch), TSG(CWS) for a stiffened ambient | CW or TSG(CWS) |
| 1 | CW split | CW |
| 2 | CW with the stiffness fraction solved with T and p | CWS |
| 3 | tangent stiffened gas, tangent at the mixture density | TSG(rho) |
| 4 | tangent at the products density of the CW split | TSG(CW) |
| 5 | tangent at the products density of the CWS split | TSG(CWS) |
| 6 | equal density, alpha_j = Y | ED |
| 7 | root without the cold curve (stiffened-gas start, alpha_0 in an ideal gas) | 1 - s_SG, alpha_0 |

A split carried from the previous step is still tried first. The chosen start replaces the CW gate and is also where the Newton iteration begins when the gate fails. Where a rule has no admissible split, the solve falls back to the default start. The 4x4 solve (`relax_model = 7`) uses the start only when the carried split fails, so in a flow its start rarely matters.

### `jwl_closure`: a closed-form closure in place of PT (`relax = F`)

| Value | Closure |
|---|---|
| 1 | CW: one JWL law for the cell, cold terms at the mixture density weighted by the products heat-capacity share w, stiffness weighted by 1 - w |
| 2 | equal density: the same law with weight Y (the representation at alpha = Y) |
| 3 | additive (Dalton, Kuhl and Khasainov): each material at its partial density and the mixture temperature |

Each is one law p = ob (rho e - E_c) + P_c - (1 + ob) S pi in (rho, Y, e), so it enters MFC as mixture coefficients (`s_compute_mixture_coefficients`) with a consistent sound speed. The advected volume fractions are not used. The rules that only assign a volume fraction (CWR, TSG, CWS) are not offered as closures. MFC's five-equation pressure at a given volume fraction assumes equal pressures and not a common temperature, so it is not the representation the paper analyses. These rules enter as starts.

The validator refuses `jwl_closure` with relaxation on, with IBM, with heat conduction and with characteristic boundaries. Those paths still read the per-phase law.

### Cost report

With JWL PT relaxation on, the end of a simulation prints the number of mixed-cell solves, the mean and largest Newton updates per solve, and the wall time of the relaxation loop (slowest rank) with its time per cell.

### Changes to the kernel

- `s_pt_cw_guess`: the stiffness term of the CW pressure now uses 1 + mixture Grueneisen coefficient, as in the paper, in place of 1 + the ambient one. In an ideal ambient gas this term is zero, so air results are unchanged.
- `s_jwl_pt_equilibrium` and `s_jwl_pt_equilibrium_matrix` take the start and return the number of Newton updates.
- Default start for a stiffened ambient (pi > 0) is TSG(CWS) (`f_pt_start`). In water the CW split is missing in 42% of cells and Fast PT from it averaged 24 Newton updates. From TSG(CWS) it needs 2.7. Air keeps the CW start and is bit-identical.

## Files

- `src/common/m_jwl_pt.fpp`: the rules (`s_pt_law`, `s_pt_closed_form`, `s_pt_assigned_state`, `s_pt_cws_fraction`, `s_pt_tsg_fraction`, `s_pt_sg_fraction`, `s_pt_rule_fraction`) and the start selection.
- `src/common/m_eos.fpp`: the closure in the mixture coefficients and sound speed, and `s_jwl_pt_material` shared with the relaxation.
- `src/common/m_phase_change.fpp`: start passed to the solver, cost counters and report.
- `toolchain/mfc/params/definitions.py`, `toolchain/mfc/case_validator.py`, `toolchain/mfc/params/generators/fortran_gen.py`: the two parameters.
- `examples/1D_jwl_closure_shock_tube`: products against air or water, any closure or start through environment variables.
- `benchmarks/jwl_pt_kernel`: per-cell timing and accuracy of every rule and start on cells with a known equilibrium, and a cross-check of the Fortran rules against the paper's Python.
- `benchmarks/jwl_closure_shock_tube`: the shock tube with every closure and start, final pressure against Fast PT and the cost of the relaxation.
- `benchmarks/README.md`: the timing results so far.
- `toolchain/mfc/test_jwl_pt.py`, `docs/documentation/case.md`, `toolchain/mfc/params/descriptions.py`: unit-test wrapper and CW reference updated, parameters documented.

## Running

Build and check (6 ranks on a laptop, more on the HPC):

```
./mfc.sh build -j 6
./mfc.sh test --only ED75D01D 6AE3FB4E B43894C4 F919050E E60E4AF8 70846B2E E0341661 -j 6
cd toolchain && ../build/venv/bin/python3 -m pytest -q mfc/test_jwl_pt.py
```

Kernel benchmark, one core, a few minutes:

```
cd benchmarks/jwl_pt_kernel
PAPER_CHECKS=<folder with ptcw.py and t35_tsg.py> ./run.sh 20000   # RESULTS.md, results.json, crosscheck.txt
```

All closures and starts in the shock tube, then the comparison:

```
benchmarks/jwl_closure_shock_tube/run_all.sh 4 2000
cd benchmarks/jwl_closure_shock_tube && ../../build/venv/bin/python3 compare.py
```

Shock tube, for example CW against Fast PT with the TSG(CWS) start in water:

```
MFC_JWL_AMBIENT=water MFC_JWL_MODE=cw ./mfc.sh run examples/1D_jwl_closure_shock_tube/case.py -n 4
MFC_JWL_AMBIENT=water MFC_JWL_MODE=pt MFC_JWL_START=5 ./mfc.sh run examples/1D_jwl_closure_shock_tube/case.py -n 4
```

## State on 2026-12-09

- Builds on CPU (gfortran 15, macOS). The 18 state-dependent EOS and JWL golden tests pass, including F919050E (stiffened ambient), so neither the CW coefficient fix nor the TSG(CWS) default for stiffened ambients moves that golden beyond its tolerance.
- DB77B9DD (JWL PT IBM cylinder) has no golden file on the base branch, so it cannot pass or fail here.
- `test_jwl_pt.py` passes (73 tests). `./mfc.sh precheck` passes except 7 tests in `test_deps_cache.py` and `test_frontier_deps.py`, which fail the same way on the base branch.
- Nothing is committed.

## Not done yet

- Temperature output (`T_wrt`) still uses the per-phase temperature, not the closure temperature.
- The closures are not wired into the IBM ghost state or characteristic boundaries.
- No golden tests for the new options.
- GPU builds not yet compiled or timed.
