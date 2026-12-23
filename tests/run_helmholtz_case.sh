#!/usr/bin/env bash
# Run the three production fixtures in separate, mode-specific directories.
set -eo pipefail
tests_dir=$(cd "$(dirname "$0")" && pwd)
case_dir=$(cd "${TEST_DIR:-$1}" && pwd)
dataset=$2
plotter=$3
shift 3
exe=${FLOWSEIVE_EXE:-"$tests_dir/../build/FlowSieve_Fortran/FlowSieve_Fortran"}
case "${1:---a-to-a}" in
    --a-to-a) modes=(a_to_a) ;;
    --a-to-c) modes=(a_to_c) ;;
    --c-to-c) modes=(c_to_c) ;;
    --all) modes=(a_to_a a_to_c c_to_c) ;;
    *) echo "Usage: run_test.sh [--a-to-a|--a-to-c|--c-to-c|--all]" >&2; exit 2 ;;
esac
[[ $# -le 1 ]] || { echo "Choose one mode or --all" >&2; exit 2; }
[[ -x "$exe" ]] || { echo "Build FlowSieve first: missing $exe" >&2; exit 1; }
[[ -f "$case_dir/flowsieve.in" ]] || { echo "Missing $case_dir/flowsieve.in" >&2; exit 1; }

init=${CONDA_INIT_SCRIPT:-"$HOME/runConda.sh"}
if [[ -f "$init" ]]; then
    source "$init"
elif ! command -v conda >/dev/null && [[ -f /opt/anaconda3/etc/profile.d/conda.sh ]]; then
    source /opt/anaconda3/etc/profile.d/conda.sh
fi
eval "$(conda shell.bash hook)"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OMP_PROC_BIND=${OMP_PROC_BIND:-close} OMP_PLACES=${OMP_PLACES:-cores}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1} MKL_DYNAMIC=${MKL_DYNAMIC:-FALSE}
export I_MPI_PIN=${I_MPI_PIN:-1} I_MPI_PIN_DOMAIN=${I_MPI_PIN_DOMAIN:-core}
export PETSC_OPTIONS="${PETSC_OPTIONS:-} -ksp_converged_reason -ksp_error_if_not_converged"
export MPLBACKEND=${MPLBACKEND:-Agg}
if [[ $dataset == analytical && -n ${MPI_OUTPUT:-} && $MPI_OUTPUT != /* ]]; then
    MPI_OUTPUT=$PWD/$MPI_OUTPUT
fi

run_mode() (
    mode=$1
    stem=${dataset}_test
    input=INPUT/$stem.nc
    output=OUTPUT/${stem}_phi_psi_time001.nc
    faces=$case_dir/a_to_c/OUTPUT/${stem}_phi_psi_c_time001.nc
    mkdir -p "$case_dir/$mode"/{INPUT,OUTPUT,plots}
    cd "$case_dir/$mode"
    conda activate "${CONDA_ENV:-mpiNetCDF}"
    in_grid=A
    out_grid=A
    if [[ $mode == c_to_c ]]; then
        in_grid=C
        out_grid=C
    elif [[ $mode == a_to_c ]]; then
        out_grid=C
        output=OUTPUT/${stem}_phi_psi_c_time001.nc
    fi
    verify=(--input "$input" --output "$output")
    if [[ $dataset == analytical ]]; then
        # Generate native C faces independently, not by passing A winds through a second solve.
        "${PYTHON:-python}" "$plotter" --production-input "$input" --grid-type "$in_grid" \
            --nx "${NX:-256}" --ny "${NY:-128}" --m "${M:-3}" --n "${N:-5}"
        verify=(--production-input "$input" --production-output "$output")
    elif [[ $mode == c_to_c ]]; then
        [[ -f "$faces" ]] || { echo "Run --a-to-c first: missing $faces" >&2; exit 1; }
        "${PYTHON:-python}" "$tests_dir/prepare_c_input.py" "$faces" "$input"
    else
        [[ -f "$case_dir/$input" ]] || { echo "Missing $case_dir/$input" >&2; exit 1; }
        if [[ ! -e "$input" ]]; then ln -s "../../$input" "$input"; fi
    fi
    # Leave the case template untouched. All three namelists use local INPUT and OUTPUT.
    sed -e "s/^grid_type[[:space:]]*=.*/grid_type = '$in_grid'/" \
        -e "s/^output_grid[[:space:]]*=.*/output_grid = '$out_grid'/" \
        -e '/^! Fit velocities at their original locations/d' \
        "$case_dir/flowsieve.in" > flowsieve.in
    if [[ $mode == c_to_c ]]; then
        sed -e "s/^\(vector[23]DX_xcoord_names\)[[:space:]]*=.*/\1 = 'lon_u'/" \
            -e "s/^\(vector[23]DY_ycoord_names\)[[:space:]]*=.*/\1 = 'lat_v'/" \
            flowsieve.in > faces.in
        mv faces.in flowsieve.in
    fi
    ncdump -h "$input" > "$stem.ncdump.txt"

    # Use the production MPI runtime, not the Python environment's MPI.
    for ((i=0; i<${CONDA_DEACTIVATE_COUNT:-2}; i++)); do conda deactivate; done
    launcher=${MPIEXEC_PATH:-$(command -v "${MPIEXEC:-mpirun}" || true)}
    [[ -x "$launcher" ]] || { echo "MPI launcher not found: $launcher" >&2; exit 1; }
    echo "$dataset $mode: $launcher, ranks=${MPI_NPROCS:-1}, threads=$OMP_NUM_THREADS"
    "$launcher" -n "${MPI_NPROCS:-1}" "$exe" < flowsieve.in 2>&1 | tee flowsieve_mpi.out
    grep -q 'Ending program' flowsieve_mpi.out
    if [[ $dataset == analytical && -n ${MPI_OUTPUT:-} && ! flowsieve_mpi.out -ef $MPI_OUTPUT ]]; then
        cat flowsieve_mpi.out >> "$MPI_OUTPUT"
    fi

    conda activate "${CONDA_ENV:-mpiNetCDF}"
    ncdump -h "$output" > "OUTPUT/${dataset}_output.ncdump.txt"
    "${PYTHON:-python}" "$plotter" "${verify[@]}" \
        --plot-dir plots | tee OUTPUT/diagnostics.txt
)

for mode in "${modes[@]}"; do run_mode "$mode"; done
