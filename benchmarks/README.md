# Timing benchmarks for the JWL mixing rules

Two benchmarks. The kernel benchmark times each rule and each start on one cell at a time, on cells whose exact equilibrium is known. The shock tube runs the same rules inside MFC.

Numbers below: Apple M4 Pro, one core per rank, GNU Fortran 15.2, `-O3 -march=native` for the kernel and the default MFC CPU build (2 ranks) for the shock tube, 2026-12-09, after the default start for stiffened ambients changed to TSG(CWS). Repeat them on the HPC nodes before quoting them.

## 1. Kernel (`jwl_pt_kernel/`)

`./run.sh 20000` draws 20 000 exact pressure-temperature equilibria per ambient. Pressure ranges from 1e5 to 2e10 Pa, temperature from 300 to 1e4 K, and the products volume fraction from 0.02 to 0.98. The products are TNT with the Lee, Hornig and Kury coefficients. Each rule then runs on every cell with the products volume fraction unknown. Cells where the products have no density at the drawn state are dropped. That leaves 20 000 air cells and 20 000 water cells.

- Closed forms (CW, ED, additive) return their own pressure.
- Volume-fraction rules (CWR, CWS-R, TSG, SG) return the pressure of the representation at their volume fraction.
- Fast PT and the 4x4 solve start cold (no carried split). 'warm' passes the exact split times (1 + 1e-6), standing in for the split carried from the previous step.

Error is |p - p_PT|/(p_PT + pi), the median and largest over the cells where a method returns a state. Full tables are in `jwl_pt_kernel/RESULTS.md`.

### TNT and air (pi = 0)

| Method | ns per cell | states returned | mean Newton | median error | max error |
|---|---|---|---|---|---|
| CW | 18 | 17707 | | 1.2e-08 | 3.7 |
| ED | 18 | 17505 | | 2.8e-09 | 3.7 |
| additive | 14 | 20000 | | 3.3e-04 | 0.39 |
| TSG(CWS) state | 69 | 16571 | | 1.6e-04 | 4.0 |
| Fast PT, default start (CW in air) | 363 | 20000 | 3.24 | 4.0e-16 | 3.5e-09 |
| Fast PT, TSG(CWS) start | 408 | 20000 | 3.54 | 5.1e-16 | 4.2e-09 |
| Fast PT, ED start | 478 | 20000 | 5.47 | 1.3e-14 | 9.6e-11 |
| 4x4, default start | 467 | 20000 | 2.75 | 6.5e-16 | 9.6e-11 |
| Fast PT, warm | 320 | 20000 | 2.62 | 4.3e-16 | 3.5e-09 |
| 4x4, warm | 199 | 20000 | 1.00 | 2.7e-14 | 8.4e-12 |

### TNT and water (pi = 6e8 Pa)

| Method | ns per cell | states returned | mean Newton | median error | max error |
|---|---|---|---|---|---|
| CW | 31 | 7856 | | 7.2e-02 | 0.89 |
| ED | 30 | 7816 | | 7.0e-02 | 0.85 |
| additive | 22 | 5660 | | 0.22 | 0.68 |
| CWS-R state | 41 | 18724 | | 5.9e-04 | 1.1 |
| TSG(CWS) state | 73 | 19120 | | 9.6e-10 | 0.95 |
| Fast PT, default start (TSG(CWS) in water) | 346 | 20000 | 2.68 | 2.0e-16 | 8.4e-10 |
| Fast PT, CW start | 1243 | 20000 | 23.97 | 6.1e-17 | 8.1e-11 |
| Fast PT, CWS start | 350 | 20000 | 3.36 | 1.8e-16 | 2.6e-10 |
| Fast PT, ED start | 1295 | 20000 | 24.72 | 5.7e-17 | 8.5e-11 |
| 4x4, default start (TSG(CWS) in water) | 411 | 20000 | 1.88 | 3.7e-17 | 8.1e-11 |
| Fast PT, warm | 370 | 20000 | 2.68 | 2.0e-16 | 8.4e-10 |
| 4x4, warm | 251 | 20000 | 1.42 | 2.2e-14 | 5.2e-12 |

What the kernel shows:

- A closed form costs 14 to 31 ns, which is 10 to 20 times less than one Fast PT solve. In water a closed form returns a state on fewer than half of the cells.
- In air the start hardly matters. Fast PT from the CW split needs 3.2 Newton updates on average.
- In water the CW split often does not exist. It is missing in 8 395 of the 20 000 cells, and in 77% of the cells below 1e7 Pa. There the solve falls back to the scan (2 863 cells), and the mean rises to 24 updates and 1.2 us per cell. The modified CW (CWS) split exists in 18 724 cells and is 5 times closer to the exact split (median 0.007 against 0.035). Fast PT from TSG(CWS) needs 2.7 updates, 3.6 times faster than from CW, and never uses the scan. The 4x4 solve from the CW split missed 624 water cells. From TSG(CWS) it returns all of them.
- Since 2026-12-09 the default start is therefore CW for an ideal-gas ambient and TSG(CWS) for a stiffened one (`f_pt_start` in `m_jwl_pt.fpp`). Air is bit-identical to before. `jwl_pt_start = 1` still gives the plain CW start.
- Mean Newton counts include the scan fallback, which adds 128 per use. The 'FastPT SG' maximum of 136 to 138 is that fallback.

Absolute times vary by about 35% between repeats on the laptop with other load. Compare rows within one run.

`crosscheck.py` compares the Fortran rules in `m_jwl_pt` with the paper's Python (`ptcw.py`, `t35_tsg.py`, `t53_cws_water.py`) on the same cells. Largest relative difference, air and water:

| Quantity | air | water |
|---|---|---|
| CW pressure | 8.8e-16 | 2.6e-12 |
| CW temperature | 3.8e-12 | 2.8e-13 |
| CW volume fraction | 3.5e-14 | 2.4e-11 |
| CWS volume fraction | 3.7e-14 | 1.3e-12 |
| TSG(rho) volume fraction | 2.3e-15 | 9.0e-15 |
| TSG(CW) volume fraction | 1.3e-13 | 9.4e-12 |

The water differences are the cancellation in p + pi with pi = 6e8 Pa, not a difference in the formulas.

## 2. Shock tube in MFC (`jwl_closure_shock_tube/`)

`./run_all.sh 2 400`, then `compare.py` with MFC's venv Python. Each case is the 1D example `examples/1D_jwl_closure_shock_tube`: 400 cells, products at 3e7 Pa and 50 kg/m3 against the ambient at 1e5 Pa, trace volume fraction 1e-6. It is run with every start, every closure, the 4x4 solve and no relaxation. The reference is Fast PT with the default start. The JWL coefficients in this case are synthetic, not TNT.

| Run | air p error | air ns per cell | air mean Newton | water p error | water ns per cell | water mean Newton |
|---|---|---|---|---|---|---|
| Fast PT, default | 0 | 168 | 0.45 | 0 | 375 | 1.06 |
| Fast PT, CW | 0 | 169 | 0.45 | 1.7e-07 | 387 | 1.33 |
| Fast PT, CWS | 3.9e-11 | 165 | 0.45 | 1.3e-07 | 369 | 1.19 |
| Fast PT, TSG(rho) | 1.1e-10 | 164 | 0.39 | 1.8e-08 | 500 | 1.94 |
| Fast PT, TSG(CW) | 1.1e-10 | 177 | 0.39 | 1.9e-08 | 426 | 1.11 |
| Fast PT, TSG(CWS) | 1.1e-10 | 177 | 0.39 | 0 | 371 | 1.06 |
| Fast PT, ED | 2.2e-10 | 286 | 1.14 | 3.0e-08 | 734 | 3.21 |
| Fast PT, SG | 4.8e-11 | 286 | 1.16 | 1.3e-07 | 478 | 1.96 |
| 4x4, default | 1.5e-10 | 179 | 0.33 | 1.3e-08 | 269 | 0.60 |
| no relaxation | 2.2e-02 | | | 0.35 | | |
| CW closure | 1.9e-04 | | | 0.16 | | |
| ED closure | 2.4e-04 | | | 0.20 | | |
| additive closure | 3.7e-04 | | | 0.45 | | |

The default start is CW in air and TSG(CWS) in water, so the water default and TSG(CWS) rows are the same run. Against the earlier CW default the air fields are bit-identical and the water pressure moves by 1.7e-7, the Newton tolerance.

ns per cell is the relaxation loop alone, summed over ranks, per cell visited. Time per right-hand side for the whole step is in `RESULTS.md`. At 400 cells it is within timer noise for every run (about 1e-4 s in air), and it moved by 40% between two repeats of the water set. Use larger grids on the HPC for whole-step cost.

What the shock tube shows:

- Every start converges to the same solution, to 2e-10 in air and 2e-7 in water relative to the peak pressure. That is the Newton tolerance, not a difference in the physics.
- In the flow a carried split is tried before any start, so most cells take 0 to 1 updates whatever the start. The start matters only where the carried split fails. The 4x4 solve always tries the carried split first, so its start never changes the result here.
- The closures differ from Fast PT by 2e-4 of the peak pressure in air and by 16 to 45% in water. This matches the kernel ranking.
