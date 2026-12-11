#!/usr/bin/env bash
set -euo pipefail

# Run this test from any directory.  Optional overrides include NX, NY, M, N,
# MPI_NPROCS, MPIEXEC, PYTHON, and TEST_DIR.
ROOT_DIR=$(cd "$(dirname "$0")/../../.." && pwd)
TEST_DIR=${TEST_DIR:-$(cd "$(dirname "$0")" && pwd)}
PYTHON_SCRIPT="$ROOT_DIR/tests/analytical_vel_Helmholtz_decomp_test/analytical_full_sphere_helmholtz_test.py"
PYTHON=${PYTHON:-python}
MPIEXEC=${MPIEXEC:-mpirun}
MPI_NPROCS=${MPI_NPROCS:-1}
PETSC_OPTIONS=${PETSC_OPTIONS:-''}
NX=${NX:-256}
NY=${NY:-128}
M=${M:-3}
N=${N:-5}
GRID_TYPE=${GRID_TYPE:-C}

mkdir -p "$TEST_DIR/input" "$TEST_DIR/output"

echo "[1/4] Building FlowSieve Fortran"
make -C "$ROOT_DIR" configure MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
make -C "$ROOT_DIR/build/FlowSieve_Fortran" -j4 FlowSieve_Fortran

echo "[2/4] Generating ${NX}x${NY} spherical-harmonic input (m=${M}, n=${N})"
"$PYTHON" "$PYTHON_SCRIPT" \
    --production-input "$TEST_DIR/input/input.nc" \
    --nx "$NX" --ny "$NY" --m "$M" --n "$N" --grid-type "$GRID_TYPE"

echo "[3/4] Running decomposition with $MPI_NPROCS MPI processes"
(cd "$TEST_DIR" && \
    "$MPIEXEC" -n "$MPI_NPROCS" "$ROOT_DIR/build/FlowSieve_Fortran/FlowSieve_Fortran" \
    $PETSC_OPTIONS \
    < flowsieve.in)

echo "[4/4] Verifying decomposition and writing plots"
"$PYTHON" "$PYTHON_SCRIPT" \
    --production-input "$TEST_DIR/input/input.nc" \
    --production-output "$TEST_DIR/output/input_phi_psi_time001.nc" \
    --plot-dir "$TEST_DIR/plots" --tolerance 1.0e-6

echo "Test artifacts: $TEST_DIR"
