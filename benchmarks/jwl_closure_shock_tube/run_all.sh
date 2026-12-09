#!/usr/bin/env bash
# Shock tube of examples/1D_jwl_closure_shock_tube for every closure and PT start, in air and water.
# Usage: ./run_all.sh [ranks] [cells]   then python3 compare.py   (run from this folder, MFC built)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
cd "$ROOT"
NP=${1:-2}
export MFC_JWL_CELLS=${2:-400}
for amb in air water; do
    for run in pt:0 pt:1 pt:2 pt:3 pt:4 pt:5 pt:6 pt:7 matrix:0 matrix:5 frozen:0 cw:0 ed:0 additive:0; do
        m=${run%:*}; st=${run#*:}; d=$HERE/runs/${amb}_${m}_${st}
        mkdir -p "$d"; cp "$ROOT/examples/1D_jwl_closure_shock_tube/case.py" "$d/"
        export MFC_JWL_AMBIENT=$amb MFC_JWL_MODE=$m MFC_JWL_START=$st
        ./mfc.sh run "$d/case.py" -n "$NP" -t pre_process simulation > "$d/run.log" 2>&1
        ./mfc.sh run "$d/case.py" -n "$NP" -t post_process > "$d/post.log" 2>&1
        echo "$amb $m $st done"
    done
done
