#!/usr/bin/env bash
# Called by each production case's run_scripts/run_test.sh.
set -eo pipefail
tests_dir=$(cd "$(dirname "$0")/../.." && pwd)
source_dir=$(cd "$1" && pwd)
case_dir=$(cd "${TEST_DIR:-$source_dir}" && pwd)
reports_dir="$tests_dir/../build/tests/${source_dir#"$tests_dir"/}"
export PYTHONDONTWRITEBYTECODE=1
dataset=$2
scripts="$source_dir/python_scripts_for_diagnostics_input_preparation_and_plotting"
plotter="$scripts/$3"
shift 3
exe=${FLOWSEIVE_EXE:-"$tests_dir/../build/FlowSieve_Fortran/FlowSieve_Fortran"}
[[ -x "$exe" ]] || { echo "Build FlowSieve first: missing $exe" >&2; exit 1; }
[[ $# -le 1 ]] || { echo "Choose one mode or --all" >&2; exit 2; }

default=--a-to-a
if [[ $dataset == MOM6 ]]; then
    default=--c-to-c
elif [[ $dataset == analytical && $# == 0 ]]; then
    case "${GRID_TYPE:-A}" in
        A) default=--a-to-a ;;
        C) default=--c-to-c ;;
        *) echo "GRID_TYPE must be A or C" >&2; exit 2 ;;
    esac
fi
case "${1:-$default}" in
    --a-to-a) modes=(AtoA) ;;
    --a-to-c) modes=(AtoC) ;;
    --c-to-a) modes=(CtoA) ;;
    --c-to-c) modes=(CtoC) ;;
    --all)
        # AtoC must precede CtoC for collocated inputs.
        case "$dataset" in
            analytical) modes=(AtoA AtoC CtoA CtoC) ;;
            ERA5|ROMS|GLORYS) modes=(AtoA AtoC CtoC) ;;
            MOM6) modes=(CtoC CtoA AtoA) ;;
            *) echo "Unknown dataset: $dataset" >&2; exit 2 ;;
        esac ;;
    *) echo "Usage: run_test.sh [--a-to-a|--a-to-c|--c-to-a|--c-to-c|--all]" >&2; exit 2 ;;
esac
for mode in "${modes[@]}"; do
    [[ -f "$source_dir/$mode/flowsieve.in" ]] || { echo "$dataset has no $mode case" >&2; exit 2; }
done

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
    if [[ $dataset == MOM6 ]]; then stem=MOM6_ocean_out_test; fi
    mkdir -p "$case_dir/$mode/OUTPUT/plots"
    cd "$case_dir/$mode"
    # Keep custom TEST_DIR runs self-contained.
    headers=OUTPUT
    if [[ $case_dir == "$source_dir" ]]; then
        headers="$reports_dir/$mode"
        mkdir -p "$headers"
    fi
    # A custom TEST_DIR may start empty. Never regenerate an edited namelist.
    if [[ ! -f flowsieve.in ]]; then cp "$source_dir/$mode/flowsieve.in" .; fi
    input=../INPUT/$stem.nc
    output=OUTPUT/${stem}_phi_psi_time001.nc
    if [[ $mode == AtoC ]]; then output=OUTPUT/${stem}_phi_psi_c_time001.nc; fi
    conda activate "${CONDA_ENV:-mpiNetCDF}"
    if [[ $dataset == analytical ]]; then
        mkdir -p "../INPUT/$mode"
        input=../INPUT/$mode/$stem.nc
        "${PYTHON:-python}" "$plotter" --production-input "$input" --grid-type "${mode:0:1}" \
            --nx "${NX:-256}" --ny "${NY:-128}" --m "${M:-3}" --n "${N:-5}"
    elif [[ ( $dataset == MOM6 && $mode == AtoA ) || ( $dataset == GLORYS && $mode != CtoC ) ]]; then
        mkdir -p ../INPUT/AtoA
        "${PYTHON:-python}" "$scripts/prepare_a_input.py" "$input" "../INPUT/AtoA/$stem.nc"
        input=../INPUT/AtoA/$stem.nc
    elif [[ $dataset != MOM6 && $mode == CtoC ]]; then
        faces=../AtoC/OUTPUT/${stem}_phi_psi_c_time001.nc
        [[ -f "$faces" ]] || { echo "Run --a-to-c first: missing $faces" >&2; exit 1; }
        mkdir -p ../INPUT/CtoC
        input=../INPUT/CtoC/$stem.nc
        "${PYTHON:-python}" "$scripts/prepare_c_input.py" "$faces" "$input"
    fi
    [[ -f "$input" ]] || { echo "Missing $input in $PWD" >&2; exit 1; }
    verify=(--input "$input" --output "$output")
    if [[ $dataset == analytical ]]; then verify=(--production-input "$input" --production-output "$output"); fi
    ncdump -h "$input" > "$headers/$stem.ncdump.txt"

    # Use the production MPI runtime, not the Python environment's MPI.
    for ((i=0; i<${CONDA_DEACTIVATE_COUNT:-2}; i++)); do conda deactivate; done
    launcher=${MPIEXEC_PATH:-$(command -v "${MPIEXEC:-mpirun}" || true)}
    [[ -x "$launcher" ]] || { echo "MPI launcher not found: $launcher" >&2; exit 1; }
    echo "$dataset $mode: $launcher, ranks=${MPI_NPROCS:-1}, threads=$OMP_NUM_THREADS"
    "$launcher" -n "${MPI_NPROCS:-1}" "$exe" < flowsieve.in 2>&1 | tee OUTPUT/run.out
    grep -q 'Ending program' OUTPUT/run.out
    if [[ $dataset == analytical && -n ${MPI_OUTPUT:-} && ! OUTPUT/run.out -ef $MPI_OUTPUT ]]; then
        cat OUTPUT/run.out >> "$MPI_OUTPUT"
    fi

    conda activate "${CONDA_ENV:-mpiNetCDF}"
    ncdump -h "$output" > "$headers/${dataset}_output.ncdump.txt"
    "${PYTHON:-python}" "$plotter" "${verify[@]}" \
        --plot-dir OUTPUT/plots | tee OUTPUT/diangnostic.txt
)

for mode in "${modes[@]}"; do run_mode "$mode"; done

# Comparison notebooks need all outputs, except MOM6's native-only check.
if [[ $case_dir == "$source_dir" && -f "$scripts/Diagnostic.ipynb" ]] &&
   [[ ${1:-} == --all || ( $dataset == MOM6 && ${modes[0]} == CtoC ) ]]; then
    conda activate "${CONDA_ENV:-mpiNetCDF}"
    cd "$scripts"
    "${PYTHON:-python}" -m nbconvert --execute --to notebook \
        --ExecutePreprocessor.timeout=-1 --output-dir "$reports_dir" --output Diagnostic.executed Diagnostic.ipynb
    "${PYTHON:-python}" -m nbconvert --to markdown --stdout "$reports_dir/Diagnostic.executed.ipynb" > "$reports_dir/Diagnostic.txt"
fi
