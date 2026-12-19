#!/bin/bash
# flux: --job-name=2d_1024_matrix_water_start7
# flux: --bank=BANK
# flux: --queue=QUEUE
# flux: --nodes=NODES
# flux: --time-limit=TIME_LIMIT
# flux: --output=2d_1024_matrix_water_start7.{{id}}.out
# flux: --error=2d_1024_matrix_water_start7.{{id}}.err
# flux: --exclusive
# flux: --setattr=thp=always
# Fill BANK, QUEUE, NODES and TIME_LIMIT above before using flux batch.
set -euo pipefail
: "${MFC_REPO:?Set MFC_REPO to the checkout of PT_paper_runs_2026-12-19}"
: "${RUN_ROOT:?Set RUN_ROOT to an existing scratch directory}"
# The requested matched-tolerance/counter parameters require a validated solver extension.
# The case-only branch deliberately stops here until that extension is available.
if ! grep -q 'jwl_pt_tol' "$MFC_REPO/toolchain/mfc/params/definitions.py"; then
    echo 'Matched-tolerance diagnostics are pending; use a validated diagnostic-enabled checkout.' >&2
    exit 2
fi
NODES=$(flux getattr size)
RANKS_PER_NODE=4
RUN="${RUN_ROOT}/2d_1024_matrix_water_start7"
mkdir "$RUN"
cp "$MFC_REPO/examples/2D_pt_paper_charge/case.py" "$RUN/case.py"
export MFC_JWL_MODE=matrix MFC_JWL_START=7 MFC_JWL_AMBIENT=water
export MFC_JWL_CELLS=1024 MFC_JWL_TSTOP=4.0e-4 MFC_JWL_SAVES=8 MFC_JWL_WENO=5
export MFC_PT_TOL=1e-10 MFC_MATRIX_TOL=1e-10 MFC_PT_DIAGNOSTICS=1 MFC_PT_RESTORE=0
cd "$MFC_REPO"
source ./mfc.sh load -c t -m g
python3 "$RUN/case.py" > "$RUN/case_parameters.json"
./mfc.sh run "$RUN/case.py" -c tuo --gpu mp -N "$NODES" -n "$RANKS_PER_NODE" -t pre_process simulation post_process 2>&1 | tee "$RUN/run.log"
echo "Paper run finished: $(date -u +%Y-%m-%dT%H:%M:%SZ)" | tee -a "$RUN/run.log"
