#!/usr/bin/env bash
# Build and run the JWL PT kernel benchmark on one core. Needs gfortran (or set FC) and python3 with numpy.
# Usage: ./run.sh [ncells]   (default 20000 per ambient)
set -euo pipefail
cd "$(dirname "$0")"
FC=${FC:-gfortran}
FFLAGS=${FFLAGS:--O3 -march=native}
SRC=../../src/common
mkdir -p build
# m_jwl_pt.fpp holds only Fypp GPU annotations and its include line; dropping them gives plain Fortran
sed -e '/^#:include/d' -e '/GPU_ROUTINE/d' $SRC/m_jwl_pt.fpp > build/m_jwl_pt.f90
cd build
$FC $FFLAGS -cpp -c ../$SRC/m_precision_select.f90 m_jwl_pt.f90
$FC $FFLAGS m_precision_select.o m_jwl_pt.o ../bench.f90 -o bench
$FC $FFLAGS m_precision_select.o m_jwl_pt.o ../dump.f90 -o dump
$FC $FFLAGS m_precision_select.o m_jwl_pt.o ../dump_fastpt.f90 -o dump_fastpt
cd ..
python3 make_cells.py "${1:-20000}"
for amb in air water eqair; do
    ./build/bench cells_$amb.txt results_$amb
    ./build/dump cells_$amb.txt > dump_$amb.txt
done
python3 summarize.py
# PAPER_CHECKS=<folder with ptcw.py and t35_tsg.py> compares the rules with the paper's Python
if [ -n "${PAPER_CHECKS:-}" ]; then
    python3 crosscheck.py "$PAPER_CHECKS" | tee crosscheck.txt
    python3 crosscheck_eqair.py "$PAPER_CHECKS" | tee -a crosscheck.txt
    for amb in air water; do ./build/dump_fastpt cells_$amb.txt > fastpt_$amb.txt; done
    python3 crosscheck_fastpt.py "$PAPER_CHECKS" | tee -a crosscheck.txt
fi
