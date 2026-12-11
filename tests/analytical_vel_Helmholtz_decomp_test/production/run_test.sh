#!/usr/bin/env bash
set -euo pipefail

# Run this test from any directory.  Optional overrides include NX, NY, M, N,
# MPI_NPROCS, MPIEXEC, PYTHON, TEST_DIR, FLOWSEIVE_EXE, and CONDA_ENV.
ROOT_DIR=$(cd "$(dirname "$0")/../../.." && pwd)
TEST_DIR=${TEST_DIR:-$(cd "$(dirname "$0")" && pwd)}
PYTHON_SCRIPT="$ROOT_DIR/tests/analytical_vel_Helmholtz_decomp_test/analytical_full_sphere_helmholtz_test.py"
MPIEXEC=${MPIEXEC:-mpirun}
MPI_NPROCS=${MPI_NPROCS:-1}
FLOWSEIVE_EXE=${FLOWSEIVE_EXE:-$ROOT_DIR/build/FlowSieve_Fortran/FlowSieve_Fortran}
CONDA_ENV=${CONDA_ENV:-mpiNetCDF}
PETSC_OPTIONS=${PETSC_OPTIONS:-''}
NX=${NX:-256}
NY=${NY:-128}
M=${M:-3}
N=${N:-5}
GRID_TYPE=${GRID_TYPE:-C}

activate_python_environment() {
    if ! command -v conda >/dev/null 2>&1; then
        if [[ -f /opt/anaconda3/etc/profile.d/conda.sh ]]; then
            # shellcheck disable=SC1091
            source /opt/anaconda3/etc/profile.d/conda.sh
        else
            echo "conda was not found; cannot activate $CONDA_ENV" >&2
            exit 1
        fi
    fi
    eval "$(conda shell.bash hook)"
    conda activate "$CONDA_ENV"
    PYTHON=${PYTHON:-python}
}

mkdir -p "$TEST_DIR/input" "$TEST_DIR/output"

if [[ ! -x "$FLOWSEIVE_EXE" ]]; then
    echo "FlowSieve executable not found or not executable: $FLOWSEIVE_EXE" >&2
    echo "Build it once first; see README.md and source/Building-this-code.md." >&2
    exit 1
fi

echo "[1/4] Activating $CONDA_ENV and generating ${NX}x${NY} spherical-harmonic input (m=${M}, n=${N})"
activate_python_environment
"$PYTHON" "$PYTHON_SCRIPT" \
    --production-input "$TEST_DIR/input/input.nc" \
    --nx "$NX" --ny "$NY" --m "$M" --n "$N" --grid-type "$GRID_TYPE"

echo "[2/4] Deactivating $CONDA_ENV and running decomposition with $MPI_NPROCS MPI processes"
conda deactivate
(cd "$TEST_DIR" && \
    "$MPIEXEC" -n "$MPI_NPROCS" "$FLOWSEIVE_EXE" \
    $PETSC_OPTIONS \
    < flowsieve.in)

echo "[3/4] Reactivating $CONDA_ENV for verification"
activate_python_environment

echo "[4/4] Verifying decomposition and writing plots"
"$PYTHON" "$PYTHON_SCRIPT" \
    --production-input "$TEST_DIR/input/input.nc" \
    --production-output "$TEST_DIR/output/input_phi_psi_time001.nc" \
    --plot-dir "$TEST_DIR/plots" --tolerance 1.0e-6

echo "Test artifacts: $TEST_DIR"
