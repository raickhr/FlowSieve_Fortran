# FlowSieve Fortran

FlowSieve Fortran is a parallel tool for analyzing ocean currents and
atmospheric winds on global or regional latitude–longitude grids. It reads
horizontal velocities from NetCDF files and uses a Helmholtz decomposition
to separate the flow into **divergence-free** and **curl-free** components.
It can also spatially filter the flow at user-selected length scales.

The solver uses MPI and PETSc and supports four grid configurations:

| Input → output | Method |
| --- | --- |
| A → A | Keep both velocity components at cell centers and use conservative centered finite differences. |
| A → C | Interpolate velocities to cell faces, save the interpolated values, and use conservative finite volumes. |
| C → C | Use conservative finite volumes directly on the supplied face velocities, without interpolation. |
| C → A | Solve on the supplied faces, then average the reconstructed velocities to cell centers. |

C-grid output uses MOM6-style face axes: `nx+1` U locations and `ny+1` V
locations. The reader also accepts older files containing only the computational faces.

## Build and run

Clone with `--recurse-submodules` to include the build tools. Follow the
[build guide](source/Building-this-code.md) for the compiler, MPI, NetCDF-Fortran
and PETSc setup, then [prepare the test environment](source/Running.md#prepare-the-runtime).
For example, on macOS with Homebrew under `/opt/homebrew`, from the repository root:

```bash
git submodule update --init --recursive
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
make interpolation-test MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
MPIEXEC_PATH=/opt/homebrew/bin/mpirun MPI_NPROCS=4 make analytical-full-sphere-test
```

The analytical test generates its own inputs. To run **all 13 production
configurations** without the standalone reference, see the
[four-rank instructions](source/Running.md#run-all-production-cases-with-four-mpi-ranks).
ERA5, ROMS and MOM6 require local NetCDF files. The [test guide](tests/README.md)
lists the modes and output paths. See the
[FlowSieve documentation](https://newcoarsegraining.readthedocs.io/en/latest/)
for solver equations and configuration options.
