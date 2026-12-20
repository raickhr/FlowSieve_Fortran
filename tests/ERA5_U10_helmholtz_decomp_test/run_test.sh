#!/usr/bin/env bash
# Read an existing ERA5 fixture, run the prebuilt solver in the case
# directory and diagnose its first time record. TEST_DIR can isolate a run.
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
ROOT_DIR=$(cd "$SCRIPT_DIR/../.." && pwd)
TEST_DIR=${TEST_DIR:-$SCRIPT_DIR}
FLOWSEIVE_EXE=${FLOWSEIVE_EXE:-$ROOT_DIR/build/FlowSieve_Fortran/FlowSieve_Fortran}
MPIEXEC=${MPIEXEC:-mpirun}
MPIEXEC_PATH=${MPIEXEC_PATH:-}
MPI_NPROCS=${MPI_NPROCS:-1}
CONDA_ENV=${CONDA_ENV:-mpiNetCDF}
CONDA_INIT_SCRIPT=${CONDA_INIT_SCRIPT:-$HOME/runConda.sh}
CONDA_DEACTIVATE_COUNT=${CONDA_DEACTIVATE_COUNT:-2}
PYTHON=${PYTHON:-python}

if [[ ! -x "$FLOWSEIVE_EXE" ]]; then
    echo "FlowSieve executable not found or not executable: $FLOWSEIVE_EXE" >&2
    echo "Build it once first; see https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html" >&2
    exit 1
fi

if [[ ! -f "$TEST_DIR/INPUT/ERA5_test.nc" ]]; then
    echo "Missing ERA5 input: $TEST_DIR/INPUT/ERA5_test.nc" >&2
    exit 1
fi

activate_python_environment() {
    # Use Conda for ncdump and plotting, never to select the Fortran MPI runtime.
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
    return "$conda_status"
}

mkdir -p "$TEST_DIR/OUTPUT" "$TEST_DIR/plots"

echo "[1/3] Activating $CONDA_ENV for ERA5 metadata and Python diagnostics"
activate_python_environment
ncdump -h "$TEST_DIR/INPUT/ERA5_test.nc" > "$TEST_DIR/ERA5_test.ncdump.txt"
echo "ERA5 metadata saved to $TEST_DIR/ERA5_test.ncdump.txt"

# Unwind mpiNetCDF and (on Kumo) base before resolving the MPI launcher.
echo "[2/3] Deactivating Conda and running production decomposition with $MPI_NPROCS MPI processes"
for ((deactivate_index=1; deactivate_index<=CONDA_DEACTIVATE_COUNT; deactivate_index++)); do
    set +u
    conda deactivate
    conda_status=$?
    set -u
    [[ "$conda_status" -eq 0 ]] || exit "$conda_status"
done
if [[ -z "$MPIEXEC_PATH" ]]; then
    MPIEXEC_PATH=$(command -v "$MPIEXEC" || true)
fi
if [[ -z "$MPIEXEC_PATH" || ! -x "$MPIEXEC_PATH" ]]; then
    echo "MPI launcher not found after Conda deactivation: $MPIEXEC" >&2
    exit 1
fi

# Keep MPI-rank comparisons reproducible: one OpenMP/MKL thread per pinned
# core, with Intel MPI binding each rank to a single core.
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OMP_PROC_BIND=${OMP_PROC_BIND:-close}
export OMP_PLACES=${OMP_PLACES:-cores}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1}
export MKL_DYNAMIC=${MKL_DYNAMIC:-FALSE}
export I_MPI_PIN=${I_MPI_PIN:-1}
export I_MPI_PIN_DOMAIN=${I_MPI_PIN_DOMAIN:-core}

export PETSC_OPTIONS="${PETSC_OPTIONS:-} -ksp_converged_reason -ksp_error_if_not_converged"
echo "MPI launcher: $MPIEXEC_PATH; ranks=$MPI_NPROCS OMP_NUM_THREADS=$OMP_NUM_THREADS OMP_PROC_BIND=$OMP_PROC_BIND"
(cd "$TEST_DIR" && "$MPIEXEC_PATH" -n "$MPI_NPROCS" "$FLOWSEIVE_EXE" < flowsieve.in) 2>&1 | tee "$TEST_DIR/flowsieve_mpi.out"

echo "[3/3] Reactivating $CONDA_ENV and creating ERA5 diagnostics"
activate_python_environment
"$PYTHON" "$SCRIPT_DIR/plot_era5_helmholtz.py" \
    --input "$TEST_DIR/INPUT/ERA5_test.nc" \
    --output "$TEST_DIR/OUTPUT/ERA5_test_phi_psi_time001.nc" \
    --plot-dir "$TEST_DIR/plots" | tee "$TEST_DIR/OUTPUT/diagnostics.txt"

echo "ERA5 test artifacts: $TEST_DIR"
