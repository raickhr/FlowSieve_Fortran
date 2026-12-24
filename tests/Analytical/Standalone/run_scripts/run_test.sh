#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1

case_dir=$(cd "$(dirname "$0")/.." && pwd)
root=$(cd "$case_dir/../../.." && pwd)
cd "$case_dir"
export BUILD_DIR=${BUILD_DIR:-$root/build/tests/Analytical/Standalone}
export FC=${FC:-mpifort}
export PETSC_DIR=${PETSC_DIR:-${PETSC_PREFIX:-/opt/homebrew/opt/petsc}}
export NF_CONFIG=${NF_CONFIG:-nf-config}
export NC_CONFIG=${NC_CONFIG:-nc-config}
script="python_scripts_for_diagnostics_input_preparation_and_plotting/analytical_full_sphere_helmholtz_test.py"
python_cmd=${PYTHON:-python}
fixture_value() {
    awk -v key="$1" '$1 == key && $2 == "=" {print $3; exit}' flowsieve.in
}

mkdir -p INPUT OUTPUT/plots
exec > >(tee OUTPUT/run.out) 2>&1
"$python_cmd" "$script" --output INPUT/input.nc \
    --nx "${NX:-$(fixture_value nx)}" --ny "${NY:-$(fixture_value ny)}" \
    --m "${M:-$(fixture_value m)}" --n "${N:-$(fixture_value n)}"
bash "$root/scripts/build_analytical_full_sphere_helmholtz_test.sh"
"$BUILD_DIR/analytical_full_sphere_helmholtz_test" INPUT/input.nc OUTPUT/fortran_output.nc
"$python_cmd" "$script" --verify OUTPUT/fortran_output.nc --plot-dir OUTPUT/plots \
    --tolerance "$(fixture_value tolerance)" | tee OUTPUT/diangnostic.txt
