#!/usr/bin/env bash
# Clean Intel build followed by all production cases, stopping on failure.
set -eo pipefail
cd "$(dirname "$0")/.."

source "$HOME/myLibraries/netcdf_intel/setEnvVars.sh"
export PETSC_DIR="$HOME/myLibraries/petsc"
export NF_CONFIG="$HOME/myLibraries/netcdf_intel/bin/nf-config"
MPIEXEC_PATH=$(command -v mpirun)
export MPIEXEC_PATH
export MPI_NPROCS=${MPI_NPROCS:-18}
export OMP_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores
export MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export I_MPI_PIN=1 I_MPI_PIN_DOMAIN=core

make clean
make -j6 MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
for case_dir in tests/Analytical/Production tests/ERA5_test tests/ROMS_test tests/MOM6_test tests/GLORYS_test; do
    "$case_dir/run_scripts/run_test.sh" --all
done
