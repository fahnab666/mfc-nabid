# Shock tube: closures and PT starts

Error is max|p - p_ref|/max p_ref at t_stop, p_ref from Fast PT with the default start. Time per RHS is the whole step on the slowest rank. Newton counts and ns per cell are the relaxation loop alone.

## air

| Run | p error | s per RHS | mean Newton | max Newton | ns per cell |
|---|---|---|---|---|---|
| additive_0 | 3.71e-04 | 7.20e-05 |  |  |  |
| cw_0 | 1.86e-04 | 7.70e-05 |  |  |  |
| ed_0 | 2.39e-04 | 7.10e-05 |  |  |  |
| frozen_0 | 2.20e-02 | 6.40e-05 |  |  |  |
| matrix_0 | 1.48e-10 | 6.40e-05 | 0.3299 | 9 | 179 |
| matrix_5 | 1.48e-10 | 5.90e-05 | 0.3299 | 9 | 180 |
| pt_0 | 0.00e+00 | 5.90e-05 | 0.4523 | 4 | 168 |
| pt_1 | 0.00e+00 | 6.30e-05 | 0.4523 | 4 | 169 |
| pt_2 | 3.92e-11 | 6.40e-05 | 0.4523 | 4 | 165 |
| pt_3 | 1.12e-10 | 6.40e-05 | 0.3903 | 7 | 164 |
| pt_4 | 1.12e-10 | 6.40e-05 | 0.3903 | 7 | 177 |
| pt_5 | 1.12e-10 | 6.00e-05 | 0.3903 | 7 | 177 |
| pt_6 | 2.23e-10 | 6.50e-05 | 1.1381 | 5 | 286 |
| pt_7 | 4.77e-11 | 5.80e-05 | 1.1628 | 5 | 286 |

## water

| Run | p error | s per RHS | mean Newton | max Newton | ns per cell |
|---|---|---|---|---|---|
| additive_0 | 4.49e-01 | 7.40e-05 |  |  |  |
| cw_0 | 1.56e-01 | 7.30e-05 |  |  |  |
| ed_0 | 1.99e-01 | 7.80e-05 |  |  |  |
| frozen_0 | 3.51e-01 | 5.80e-05 |  |  |  |
| matrix_0 | 1.32e-08 | 6.50e-05 | 0.5993 | 5 | 269 |
| matrix_5 | 1.32e-08 | 6.50e-05 | 0.5993 | 5 | 262 |
| pt_0 | 0.00e+00 | 6.50e-05 | 1.0562 | 7 | 375 |
| pt_1 | 1.70e-07 | 6.00e-05 | 1.3258 | 11 | 387 |
| pt_2 | 1.25e-07 | 6.50e-05 | 1.1889 | 8 | 369 |
| pt_3 | 1.82e-08 | 6.50e-05 | 1.9374 | 15 | 500 |
| pt_4 | 1.94e-08 | 5.90e-05 | 1.1148 | 10 | 426 |
| pt_5 | 0.00e+00 | 6.00e-05 | 1.0562 | 7 | 371 |
| pt_6 | 3.00e-08 | 6.40e-05 | 3.2130 | 14 | 734 |
| pt_7 | 1.34e-07 | 6.00e-05 | 1.9641 | 7 | 478 |
