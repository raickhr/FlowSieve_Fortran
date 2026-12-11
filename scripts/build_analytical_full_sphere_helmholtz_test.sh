#!/usr/bin/env bash
set -eu

ROOT_DIR=$(cd "$(dirname "$0")/.." && pwd)
BUILD_DIR=${BUILD_DIR:-$ROOT_DIR/tests/analytical_vel_Helmholtz_decomp_test/standalone}
FC=${FC:-/opt/homebrew/bin/mpifort}
PETSC_DIR=${PETSC_DIR:-/opt/homebrew/opt/petsc}
NF_CONFIG=${NF_CONFIG:-/opt/homebrew/bin/nf-config}
NC_CONFIG=${NC_CONFIG:-/opt/homebrew/bin/nc-config}

mkdir -p "$BUILD_DIR"
"$FC" -cpp $("$NF_CONFIG" --fflags) -I"$PETSC_DIR/include" \
    "$ROOT_DIR/tests/analytical_vel_Helmholtz_decomp_test/standalone/analytical_full_sphere_helmholtz_test.F90" \
    -o "$BUILD_DIR/analytical_full_sphere_helmholtz_test" \
    -L"$PETSC_DIR/lib" -lpetsc $("$NF_CONFIG" --flibs) \
    -L$("$NC_CONFIG" --prefix)/lib

echo "Built $BUILD_DIR/analytical_full_sphere_helmholtz_test"
