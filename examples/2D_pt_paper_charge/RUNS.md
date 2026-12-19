# Paper runs on Tuolumne

Prepared cases and Flux batch templates for the production runs. The diagnostic options (`jwl_pt_tol`, `jwl_matrix_tol`, `jwl_pt_diagnostics`, `jwl_pt_restore`) are implemented and off by default; the batch guard stops a script if the checkout lacks them. Fill BANK, QUEUE, NODES and TIME_LIMIT in the Flux directives before submission. The scripts launch through the Tuolumne template (`-c tuo --gpu mp`, so `flux run --exclusive` with one GPU per rank), create isolated run folders and refuse existing ones. Build the GPU executables on a compute node first, with the same `--gpu mp` configuration. The common nominal residual tolerance is 1e-10; the two methods use distinct residual normalizations, so matched physical accuracy must be checked from the returned states. No production timings are available yet. The cost proxy is spatial cells per step; the number of steps and GPU occupancy depend on CFL and decomposition. The matrix solver may first try the carried split. Start 7 is the cold-free start, start 1 CW, start 0 the default.

| Grid | Solver | Start | Ambient | Target | End time (s) | Cells per step | Batch script |
|---|---|---|---|---|---|---:|---|
| 256^2 | pt | 7 | air | 1e-10 | 8.0e-4 | 65,536 | `2d_256_pt_air_start7.sh` |
| 256^2 | pt | 7 | water | 1e-10 | 4.0e-4 | 65,536 | `2d_256_pt_water_start7.sh` |
| 256^2 | matrix | 7 | air | 1e-10 | 8.0e-4 | 65,536 | `2d_256_matrix_air_start7.sh` |
| 256^2 | matrix | 7 | water | 1e-10 | 4.0e-4 | 65,536 | `2d_256_matrix_water_start7.sh` |
| 512^2 | pt | 7 | air | 1e-10 | 8.0e-4 | 262,144 | `2d_512_pt_air_start7.sh` |
| 512^2 | pt | 7 | water | 1e-10 | 4.0e-4 | 262,144 | `2d_512_pt_water_start7.sh` |
| 512^2 | matrix | 7 | air | 1e-10 | 8.0e-4 | 262,144 | `2d_512_matrix_air_start7.sh` |
| 512^2 | matrix | 7 | water | 1e-10 | 4.0e-4 | 262,144 | `2d_512_matrix_water_start7.sh` |
| 1024^2 | pt | 7 | air | 1e-10 | 8.0e-4 | 1,048,576 | `2d_1024_pt_air_start7.sh` |
| 1024^2 | pt | 7 | water | 1e-10 | 4.0e-4 | 1,048,576 | `2d_1024_pt_water_start7.sh` |
| 1024^2 | matrix | 7 | air | 1e-10 | 8.0e-4 | 1,048,576 | `2d_1024_matrix_air_start7.sh` |
| 1024^2 | matrix | 7 | water | 1e-10 | 4.0e-4 | 1,048,576 | `2d_1024_matrix_water_start7.sh` |
| 512^2 | pt | 1 | air | 1e-10 | 8.0e-4 | 262,144 | `2d_512_pt_air_start1.sh` |
| 512^2 | pt | 0 | air | 1e-10 | 8.0e-4 | 262,144 | `2d_512_pt_air_start0.sh` |
| 128^3 | pt | 7 | air | 1e-10 | 8.0e-4 | 2,097,152 | `3d_128_pt_air_start7.sh` |
| 128^3 | matrix | 7 | air | 1e-10 | 8.0e-4 | 2,097,152 | `3d_128_matrix_air_start7.sh` |
| 256^3 | pt | 7 | air | 1e-10 | 8.0e-4 | 16,777,216 | `3d_256_pt_air_start7.sh` |
| 256^3 | matrix | 7 | air | 1e-10 | 8.0e-4 | 16,777,216 | `3d_256_matrix_air_start7.sh` |
