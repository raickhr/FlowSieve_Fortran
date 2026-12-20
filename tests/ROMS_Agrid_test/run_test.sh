#!/usr/bin/env bash
# Run from a shell with the production compiler/MPI libraries loaded.
set -eo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)
exe=${FLOWSEIVE_EXE:-"$script_dir/../../build/FlowSieve_Fortran/FlowSieve_Fortran"}
cd "${TEST_DIR:-$script_dir}"
input=INPUT/ROMS_test.nc
output=OUTPUT/ROMS_test_phi_psi_time001.nc
[[ -x "$exe" ]] || { echo "Build FlowSieve first: missing $exe" >&2; exit 1; }
[[ -f "$input" && -f flowsieve.in ]] || { echo "Missing ROMS input or namelist" >&2; exit 1; }
mkdir -p OUTPUT plots

# Use the Python environment for ncdump and plotting, not for MPI.
init=${CONDA_INIT_SCRIPT:-"$HOME/runConda.sh"}
if [[ -f "$init" ]]; then source "$init"; fi
eval "$(conda shell.bash hook)"
conda activate "${CONDA_ENV:-mpiNetCDF}"
ncdump -h "$input" > ROMS_test.ncdump.txt
for ((i=0; i<${CONDA_DEACTIVATE_COUNT:-2}; i++)); do conda deactivate; done

launcher=${MPIEXEC_PATH:-$(command -v "${MPIEXEC:-mpirun}")}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OMP_PROC_BIND=${OMP_PROC_BIND:-close} OMP_PLACES=${OMP_PLACES:-cores}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1} MKL_DYNAMIC=FALSE
export I_MPI_PIN=${I_MPI_PIN:-1} I_MPI_PIN_DOMAIN=${I_MPI_PIN_DOMAIN:-core}
export PETSC_OPTIONS="${PETSC_OPTIONS:-} -ksp_converged_reason -ksp_error_if_not_converged"
echo "MPI launcher: $launcher; ranks=${MPI_NPROCS:-1}; threads=$OMP_NUM_THREADS"
"$launcher" -n "${MPI_NPROCS:-1}" "$exe" < flowsieve.in 2>&1 | tee flowsieve_mpi.out
grep -q 'Ending program' flowsieve_mpi.out

conda activate "${CONDA_ENV:-mpiNetCDF}"
ncdump -h "$output" > OUTPUT/ROMS_output.ncdump.txt
MPLBACKEND=Agg "${PYTHON:-python}" "$script_dir/plot_roms_helmholtz.py" \
    --input "$input" --output "$output" --plot-dir plots | tee OUTPUT/diagnostics.txt
