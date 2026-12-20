# FlowSieve Fortran

FlowSieve reads geophysical fields from NetCDF, separates horizontal velocity
into curl-free and divergence-free components, and can spatially filter
scalars and velocity potentials on a sphere. The production solver uses MPI
and PETSc. You can run a complete analytical test without downloading data.

| I want to… | Start here |
| --- | --- |
| Install dependencies or use a different machine | [Build guide](source/Building-this-code.md) |
| Run the analytical test, ERA5, or my own files | [Run guide](source/Running.md) |
| Edit `flowsieve.in` | [Namelist reference](source/Configuration.md) |
| Understand the solver, grid locations and MPI work | [Program workflow](source/About-this-code.md) |

[Hosted documentation](https://newcoarsegraining.readthedocs.io/en/latest/)

## Quick start on Kumo (WHOI)

Use Bash with the local Intel oneAPI, Intel MPI, NetCDF-Fortran and PETSc
installations. The examples assume that `mpiNetCDF` already contains the
[Python test dependencies](tests/requirements.txt). On another machine, use
the [build guide](source/Building-this-code.md) to choose a template.

```bash
git clone --recurse-submodules https://github.com/raickhr/FlowSieve_Fortran.git
cd FlowSieve_Fortran
source ~/myLibraries/netcdf_intel/setEnvVars.sh
export PETSC_DIR="$HOME/myLibraries/petsc"
export NF_CONFIG="$HOME/myLibraries/netcdf_intel/bin/nf-config"
make -j6 MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
make interpolation-test MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
```

The Kumo template uses `mpiifx` for compilation and linking. The executable is
`build/FlowSieve_Fortran/FlowSieve_Fortran`. Build it before running either test
below. The number of parallel build jobs (`-j6`) does not set the MPI rank count.

### First run: generated C-grid winds

```bash
export OMP_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores MKL_NUM_THREADS=1
MPI_NPROCS=2 make analytical-full-sphere-test
```

This generates a 256 × 128 spherical-harmonic case, runs the executable with
the [analytical namelist](tests/analytical_vel_Helmholtz_decomp_test/production/flowsieve.in)
and checks the reconstruction. To use all 18 physical cores on Kumo:

```bash
MPI_NPROCS=18 NX=1024 NY=512 make analytical-full-sphere-test
```

The production launchers source `~/runConda.sh` if present, activate
`mpiNetCDF` for Python, deactivate twice before resolving `mpirun`, and
reactivate for diagnostics. Start with the Intel environment, not Conda MPI.

### ERA5: collocated 10 m winds

The input is **not in Git**. Place `ERA5_test.nc` in
`tests/ERA5_U10_helmholtz_decomp_test/INPUT/`. Compare its header with the
[example header](tests/ERA5_U10_helmholtz_decomp_test/ERA5_test.ncdump.txt).
The [ERA5 namelist](tests/ERA5_U10_helmholtz_decomp_test/flowsieve.in) selects
unregularized LSQR, `rel_tol = 1d-8` and fourth-order interpolation of both
potentials and velocities.

```bash
MPI_NPROCS=18 PETSC_OPTIONS="-ksp_converged_reason" \
  ./tests/ERA5_U10_helmholtz_decomp_test/run_test.sh
```

Look in the case directory for `OUTPUT/ERA5_test_phi_psi_time001.nc` and
`plots/`. Repeating a run replaces files with the same names. See the
[run guide](source/Running.md) for separate case directories, a manual MPI
launch, metrics and troubleshooting.

### ROMS: regional A-grid currents

Place the single-record ROMS fixture in `tests/ROMS_Agrid_test/INPUT/ROMS_test.nc`.
The [ROMS namelist](tests/ROMS_Agrid_test/flowsieve.in) selects regional
LSQR for the depth-averaged and single-level RHO-point current pairs.
See the [run guide](source/Running.md) for mask and grid requirements.

```bash
MPI_NPROCS=18 ./tests/ROMS_Agrid_test/run_test.sh
```

## Scientific background

- Aluie, Hussein. _["Convolutions on the Sphere: Commutation with Differential Operators"](https://doi.org/10.1007/s13137-019-0133-6)_, GEM - International Journal on Geomathematics, **10**(1), 2019.

Related software and implementation details can also be found in:

- Storer, Benjamin A., and Hussein Aluie. _["FlowSieve: A coarse-graining utility for geophysical flows on the sphere"](https://doi.org/10.21105/joss.04277)_, Journal of Open Source Software, **8**(84), 2023.
