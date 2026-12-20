#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR=$(cd "$(dirname "$0")/../../.." && pwd)
TEST_DIR=$(cd "$(dirname "$0")" && pwd)
BUILD_DIR=${BUILD_DIR:-$ROOT_DIR/build/tests/analytical_vel_Helmholtz_decomp_test/standalone}
TEST_EXECUTABLE="$BUILD_DIR/analytical_full_sphere_helmholtz_test"
PYTHON_SCRIPT="$ROOT_DIR/tests/analytical_vel_Helmholtz_decomp_test/analytical_full_sphere_helmholtz_test.py"
PYTHON=${PYTHON:-python}
FC=${FC:-mpifort}
NX=${NX:-256}
NY=${NY:-128}
M=${M:-3}
N=${N:-5}

mkdir -p "$TEST_DIR/input" "$TEST_DIR/output"
mkdir -p "$BUILD_DIR"

"$PYTHON" "$PYTHON_SCRIPT" \
    --output "$TEST_DIR/input/input.nc" --nx "$NX" --ny "$NY" --m "$M" --n "$N"

NF_CONFIG=${NF_CONFIG:-nf-config}
NETCDF_FFLAGS=$($NF_CONFIG --fflags)
NETCDF_LIBS=$($NF_CONFIG --flibs)
PETSC_PREFIX=${PETSC_PREFIX:-/opt/homebrew/opt/petsc}
NETCDF_PREFIX=${NETCDF_PREFIX:-/opt/homebrew/opt/netcdf}

"$FC" $NETCDF_FFLAGS -I"$PETSC_PREFIX/include" \
    "$TEST_DIR/analytical_full_sphere_helmholtz_test.F90" \
    -L"$PETSC_PREFIX/lib" -lpetsc -L"$NETCDF_PREFIX/lib" $NETCDF_LIBS \
    -o "$TEST_EXECUTABLE"

"$TEST_EXECUTABLE" \
    "$TEST_DIR/input/input.nc" "$TEST_DIR/output/fortran_output.nc"

"$PYTHON" "$PYTHON_SCRIPT" \
    --verify "$TEST_DIR/output/fortran_output.nc" \
    --plot-dir "$TEST_DIR/plots" --tolerance 1.0e-6 | tee "$TEST_DIR/output/diagnostics.txt"

echo "Standalone C-grid test artifacts: $TEST_DIR"
