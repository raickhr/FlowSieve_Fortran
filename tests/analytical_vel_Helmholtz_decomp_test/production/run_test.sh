#!/usr/bin/env bash
set -euo pipefail

# Generate the fixture, run an existing executable with TEST_DIR/flowsieve.in
# and compare its reconstruction to the analytical input. No build occurs here.
# Run this test from any directory.  Optional overrides include NX, NY, M, N,
# MPI_NPROCS, MPIEXEC, MPIEXEC_PATH, PYTHON, TEST_DIR, FLOWSEIVE_EXE,
# CONDA_ENV, CONDA_INIT_SCRIPT, and MPI_OUTPUT.
ROOT_DIR=$(cd "$(dirname "$0")/../../.." && pwd)
TEST_DIR=${TEST_DIR:-$(cd "$(dirname "$0")" && pwd)}
PYTHON_SCRIPT="$ROOT_DIR/tests/analytical_vel_Helmholtz_decomp_test/analytical_full_sphere_helmholtz_test.py"
MPIEXEC=${MPIEXEC:-mpirun}
MPIEXEC_PATH=${MPIEXEC_PATH:-}
MPI_NPROCS=${MPI_NPROCS:-1}
FLOWSEIVE_EXE=${FLOWSEIVE_EXE:-$ROOT_DIR/build/FlowSieve_Fortran/FlowSieve_Fortran}
CONDA_ENV=${CONDA_ENV:-mpiNetCDF}
CONDA_INIT_SCRIPT=${CONDA_INIT_SCRIPT:-$HOME/runConda.sh}
CONDA_DEACTIVATE_COUNT=${CONDA_DEACTIVATE_COUNT:-2}
export PETSC_OPTIONS="${PETSC_OPTIONS:-} -ksp_converged_reason -ksp_error_if_not_converged"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OMP_PROC_BIND=${OMP_PROC_BIND:-close}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1} MKL_DYNAMIC=FALSE
NX=${NX:-256}
NY=${NY:-128}
M=${M:-3}
N=${N:-5}
GRID_TYPE=${GRID_TYPE:-C}
MPI_OUTPUT=${MPI_OUTPUT:-$TEST_DIR/flowsieve_mpi.out}

activate_python_environment() {
    # Keep Python generation and verification separate from the compiler's MPI stack.
    # Conda activation hooks may reference intentionally unset variables.
    set +u
    if [[ -f "$CONDA_INIT_SCRIPT" ]]; then
        # shellcheck disable=SC1090
        source "$CONDA_INIT_SCRIPT"
        local init_status=$?
        if [[ "$init_status" -ne 0 ]]; then
            set -u
            return "$init_status"
        fi
    fi
    if ! command -v conda >/dev/null 2>&1; then
        if [[ -f /opt/anaconda3/etc/profile.d/conda.sh ]]; then
            # shellcheck disable=SC1091
            source /opt/anaconda3/etc/profile.d/conda.sh
        else
            echo "conda was not found; cannot activate $CONDA_ENV" >&2
            set -u
            exit 1
        fi
    fi
    eval "$(conda shell.bash hook)"
    conda activate "$CONDA_ENV"
    local conda_status=$?
    set -u
    PYTHON=${PYTHON:-python}
    return "$conda_status"
}

mkdir -p "$TEST_DIR/input" "$TEST_DIR/output"

if [[ ! -x "$FLOWSEIVE_EXE" ]]; then
    echo "FlowSieve executable not found or not executable: $FLOWSEIVE_EXE" >&2
    echo "Build it once first; see https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html" >&2
    exit 1
fi

echo "[1/4] Activating $CONDA_ENV and generating ${NX}x${NY} spherical-harmonic input (m=${M}, n=${N})"
activate_python_environment
"$PYTHON" "$PYTHON_SCRIPT" \
    --production-input "$TEST_DIR/input/input.nc" \
    --nx "$NX" --ny "$NY" --m "$M" --n "$N" --grid-type "$GRID_TYPE"

# Resolve mpirun after leaving both the Python environment and its base layer.
echo "[2/4] Deactivating Conda and running decomposition with $MPI_NPROCS MPI processes"
for ((deactivate_index=1; deactivate_index<=CONDA_DEACTIVATE_COUNT; deactivate_index++)); do
    set +u
    conda deactivate
    conda_status=$?
    set -u
    if [[ "$conda_status" -ne 0 ]]; then
        exit "$conda_status"
    fi
done
if [[ -z "$MPIEXEC_PATH" ]]; then
    MPIEXEC_PATH=$(command -v "$MPIEXEC" || true)
fi
if [[ -z "$MPIEXEC_PATH" || ! -x "$MPIEXEC_PATH" ]]; then
    echo "MPI launcher not found after Conda deactivation: $MPIEXEC" >&2
    exit 1
fi
(cd "$TEST_DIR" && \
    "$MPIEXEC_PATH" -n "$MPI_NPROCS" "$FLOWSEIVE_EXE" \
    < flowsieve.in) 2>&1 | tee "$MPI_OUTPUT"

echo "MPI output log: $MPI_OUTPUT"

echo "[3/4] Reactivating $CONDA_ENV for verification"
activate_python_environment

echo "[4/4] Verifying decomposition and writing plots"
"$PYTHON" "$PYTHON_SCRIPT" \
    --production-input "$TEST_DIR/input/input.nc" \
    --production-output "$TEST_DIR/output/input_phi_psi_time001.nc" \
    --plot-dir "$TEST_DIR/plots" --tolerance 1.0e-6 | tee "$TEST_DIR/output/diagnostics.txt"

echo "Test artifacts: $TEST_DIR"
