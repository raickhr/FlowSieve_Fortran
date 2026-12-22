# Run FlowSieve

Start at the repository root after [building the executable](Building-this-code.md).
The analytical case generates its own input. ERA5 and ROMS need local
NetCDF files. The launchers do not compile the solver.

## Prepare the runtime

Use the Intel environment on Kumo. In a new Bash shell, run
`source ~/myLibraries/netcdf_intel/setEnvVars.sh`. The test launchers use
a separate Conda environment for Python. To install and check the test
dependencies once without changing the parent shell's MPI paths:

```bash
(
  source ~/runConda.sh
  conda activate mpiNetCDF
  python -m pip install -r tests/requirements.txt
  python -c 'import numpy, netCDF4, matplotlib, cmocean'
  command -v ncdump
)
```

If needed, create the environment after initializing Conda, for example
`conda create -n mpiNetCDF -c conda-forge python numpy netcdf4 matplotlib cmocean libnetcdf`.
ERA5 and ROMS need the `ncdump` executable as well as the Python NetCDF package.

The production launchers activate Conda for preparation, deactivate
**twice** by default (the test environment and its base layer), run MPI,
and reactivate Conda for diagnostics. To pin the launcher before Conda
modifies the path and use one thread per rank on Kumo:

```bash
export MPIEXEC_PATH="$(command -v mpirun)"
export OMP_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores
export MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE
export I_MPI_PIN=1 I_MPI_PIN_DOMAIN=core
export PETSC_OPTIONS="-ksp_converged_reason"
```

Check that `MPIEXEC_PATH` points to Intel MPI, not Conda. Kumo has 18
physical cores and 36 hardware threads. On a cluster, choose the rank count
to fit the allocation.

## Analytical test: generated C-grid winds

```bash
MPI_NPROCS=2 make analytical-full-sphere-test
```

The launcher in `tests/analytical_vel_Helmholtz_decomp_test/production/`:

1. Generates `input/input.nc` using a spherical harmonic (defaults:
   `NX=256`, `NY=128`, order `M=3`, degree `N=5`, `GRID_TYPE=C`).
2. Runs the existing executable with the **existing** `flowsieve.in` in
   that directory. It uses native C-grid CG + GMG with `rel_tol=1d-12`.
3. Saves MPI output to `flowsieve_mpi.out` and the decomposition to
   `output/input_phi_psi_time001.nc`.
4. Saves metrics to `output/diagnostics.txt` and writes
   `plots/production_velocity_reconstruction.png` and
   `plots/production_decomposed_diagnostics.png`. The Python relative error
   limit (`1e-6`) is separate from the PETSc tolerance.

For the larger case on Kumo:

```bash
MPI_NPROCS=18 NX=1024 NY=512 make analytical-full-sphere-test
```

Changing `GRID_TYPE` changes the generator, not the namelist. The supplied
analytical production case is configured for C-grid input. Use ERA5 below
for the tested A-grid path.

### Native A-grid regression without ERA5 data

The small manufactured fixture includes an alternating longitude mode.
It checks the four velocity components separately against a known discrete
split, rather than testing only their sum. It is not a continuum accuracy
test. From the project root with the Intel environment loaded:

```bash
case_dir=$(mktemp -d)
era="$PWD/tests/ERA5_U10_helmholtz_decomp_test"
cp "$era/flowsieve.in" "$case_dir/"
(
  source ~/runConda.sh
  conda activate mpiNetCDF
  python tests/test_native_a.py generate "$case_dir/INPUT/ERA5_test.nc"
)
TEST_DIR="$case_dir" MPI_NPROCS=2 "$era/run_test.sh"
(
  source ~/runConda.sh
  conda activate mpiNetCDF
  python tests/test_native_a.py verify "$case_dir/OUTPUT/ERA5_test_phi_psi_time001.nc"
)
```

### Other test targets

| Command | What runs |
| --- | --- |
| `make interpolation-test MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk` | Compiles and runs the interpolation checks without a NetCDF fixture or MPI launch. |
| `make cgrid-test` | Generates a fixture and compiles a separate single-process PETSc CG/GAMG reference program. It uses `PETSC_COMM_SELF`, not the distributed solver. |
| `make test` | Runs interpolation, standalone and analytical production tests. It does not build the production executable or run ERA5. |

The standalone script does not switch Conda environments. Supply a compatible
Python interpreter and compiler/library stack in the launching shell. Set
`FC=mpiifx`, `NF_CONFIG`, `PETSC_PREFIX` and `NETCDF_PREFIX` to override its
`mpifort` and Homebrew defaults. Running multiple copies of this test does
not distribute its matrix.

## ERA5 test: global 10 m winds

The NetCDF input is not shipped with the repository. In
`tests/ERA5_U10_helmholtz_decomp_test/` the launcher expects:

- `INPUT/ERA5_test.nc` with `u10` and `v10` on the same grid, in
  `(valid_time, latitude, longitude)` order. The reference grid is
  1440 × 721 at 0.25°, longitude 0 to 359.75° without a repeated seam,
  latitude 90° to −90°. No temperature field is needed.
- `flowsieve.in` selecting these winds, `grid_type='A'`,
  `domain_type='global'` and `coordinate_units='degrees'`.
- A time coordinate with `units` and `calendar`, and wind variables with
  `units` and `long_name`. See `ERA5_test.ncdump.txt` for an example.

```bash
era=tests/ERA5_U10_helmholtz_decomp_test
mkdir -p "$era/INPUT"
# Place ERA5_test.nc in that directory before launching.
set -o pipefail
MPI_NPROCS=18 "$era/run_test.sh"
```

The script refreshes `ERA5_test.ncdump.txt` with `ncdump -h`, runs FlowSieve
from the case directory and plots the first record. The [namelist](Configuration.md)
selects unregularized CG with geometric multigrid (`solver_type='mg'`),
`rel_tol=1d-12` and `discretization='native_a'`. To repeat the earlier
four-point transfer, set `discretization='interpolated_c'` and `velocity_interpolation_order=4`.

| File in the case directory | Contents |
| --- | --- |
| `flowsieve_mpi.out`, `OUTPUT/diagnostics.txt` | MPI log and first-record numerical checks. |
| `OUTPUT/ERA5_test_phi_psi_time001.nc` | Potentials `phi_u10_v10`, `psi_u10_v10` and components `curlFree_u10`, `curlFree_v10`, `divFree_u10`, `divFree_v10`. |
| `plots/velocity_reconstruction.png` | Original, reconstructed and difference maps for each wind component. |
| `plots/decomposed_field_diagnostics.png` | Input divergence and curl, divergence of the divergence-free part and curl of the curl-free part. |

Native A files carry the global NetCDF attribute `discretization=native_a`.
The plotting scripts also report `native_*` RMS and maxima for the matched
operators, excluding stencils that touch dry points or outer bands
(three rows at each pole, two cells on regional edges). ERA5 saves these
maps as `plots/native_diagnostics.png`. The original finite-volume
diagnostics are unchanged and remain the comparison across methods.

Recompute metrics without rerunning MPI or replacing the plots:

```bash
era=tests/ERA5_U10_helmholtz_decomp_test
(
  source ~/runConda.sh
  conda activate mpiNetCDF
  python "$era/plot_era5_helmholtz.py" \
    --input "$era/INPUT/ERA5_test.nc" \
    --output "$era/OUTPUT/ERA5_test_phi_psi_time001.nc"
)
```

Add `--plot-dir "$era/plots"` to redraw the plots.

### Compare settings without replacing a run

The scripts reuse output names. For a separate ERA5 case, copy the
namelist and share the original input. For example, set `discretization='interpolated_c'`
in the copy and vary `velocity_interpolation_order` between 2, 4, 6 and 8.
Neither interpolation setting affects the native A-grid MG solve.

```bash
era="$PWD/tests/ERA5_U10_helmholtz_decomp_test"
case_dir=$(mktemp -d "$era/run.XXXXXX")
cp "$era/flowsieve.in" "$case_dir/"
ln -s "$era/INPUT" "$case_dir/INPUT"
# Edit "$case_dir/flowsieve.in" here.
set -o pipefail
TEST_DIR="$case_dir" MPI_NPROCS=18 "$era/run_test.sh"
```

## ROMS test: regional ocean currents

Place the single-record file in `tests/ROMS_Agrid_test/INPUT/ROMS_test.nc`.
From the repository root, after the Intel build and environment setup:

```bash
MPI_NPROCS=18 ./tests/ROMS_Agrid_test/run_test.sh
```

This fixture has rectilinear 2-D `lon_rho` and `lat_rho` coordinates. The
test decomposes `ubar_eastward/vbar_northward` and `u_eastward/v_northward`
at the single `s_rho` level. It uses `solver_type='mg'`, factors
`8, 4, 2, 1`, and `rel_tol=1d-12`. Use `PETSC_OPTIONS="-ksp_view"` to
inspect the hierarchy. The native A-grid solve fits velocities directly at
RHO points. All four velocity components are filled with zero on land
**before** solving. To use harmonic extension instead, keep
`do_land_fill=.true.` and set all four horizontal methods to `'harmonic'`.
The example sets ten relaxation sweeps with a zero initial value.
Change one setting at a time: compare zero versus harmonic fill with the
same discretization, then compare the two discretizations with the same
fill. The native option changes the exterior boundary conditions too.
The [regional boundary convention](About-this-code.md)
differs from ERA5. This is not a test of rotated or general curvilinear grids.

The launcher saves `ROMS_test.ncdump.txt`, `flowsieve_mpi.out`,
`OUTPUT/ROMS_test_phi_psi_time001.nc`, its header, `OUTPUT/diagnostics.txt`
and three figures per pair in `plots/` (reconstruction, independent
finite-volume derivatives, and native A-grid identities). The checks compare time, depth, coordinates
and masks to the input. RMS errors are area-weighted over wet cells.
Divergence and curl use only fully wet stencils without wrapping longitude.
Land is missing in the output potentials and velocities. To filter the
original extended potentials, run decomposition and filtering together:
a separate reload has only the saved wet potentials and zeros on land.

### Regional finite-volume comparison

Run `./tests/ROMS_Agrid_test/run_test.sh --finite-volume` to use the same
fixture and solver settings in a separate `tests/ROMS_Agrid_test/finite_volume/`
directory. This selects `discretization='finite_volume'` and leaves the
native run untouched. It uses the regional C-face boundary convention.

For each face, let d be the normal center spacing and L the face length.
The gradient uses potential differences divided by d; the rotated gradient
uses corner differences divided by L. Multiplying both sides of each velocity
row by √(d L) makes the normal equations sum outward fluxes (L times
velocity) at centers and circulations (d times velocity) around dual cells.
North-face lengths use the cosine of the midpoint latitude.

The comparison requests both output grids. For a production run, set these
entries in the `&solver` namelist:

```fortran
discretization = 'finite_volume'
output_grid = 'both'  ! 'A' for centers only (default for A input), 'C' for faces only
```

The usual `*_phi_psi_time001.nc` holds RHO velocities. The additional
`*_phi_psi_c_time001.nc` holds φ at RHO points, ψ at corners, and
`input_`, `curlFree_` and `divFree_` velocities on the U and V faces.
The rectilinear axes `lon_u` and `lat_v` are midpoints of the original
longitude and latitude axes. A face needs two wet neighbors; a corner
needs four. In-run filtering still uses the in-memory potentials and
produces centered fields. Use A or both to retain a file for later reload.

The `face_` diagnostics read the C file directly. They compare reconstruction
with the stored face inputs and, for order 2, check those inputs against
two-point averages of the original currents. Other diagnostics use the saved
RHO velocities. Averaging to faces and back smooths the original currents;
neither exact reconstruction nor the face identities are guaranteed at RHO points.

## Run the executable directly

For other data, copy the closest example, edit the paths and variable names
and create the specified `OutputPath`. Relative paths resolve against the
**working directory**, not the location of the redirected file. For example,
to run ERA5 without plotting:

```bash
exe="$PWD/build/FlowSieve_Fortran/FlowSieve_Fortran"
(
  cd tests/ERA5_U10_helmholtz_decomp_test
  mkdir -p OUTPUT
  mpirun -n 18 "$exe" < flowsieve.in
)
```

The executable does not need Conda. If you activated `mpiNetCDF` and its base
layer manually, run `conda deactivate` twice first and check `command -v mpirun`.
A direct launch uses `-n`, not `MPI_NPROCS`.

Each input `name.nc` produces `name_phi_psi_time001.nc` when
`do_helmholtz=.true.` and `name_filt_time001.nc` when `do_filtering=.true.`.
Later records use `002`, `003` and so on. With `do_helmholtz=.false.` the
driver **reads** matching decomposition files from `OutputPath`.

## Launcher variables

| Variable | Meaning and default |
| --- | --- |
| `MPI_NPROCS` | MPI ranks; default `1` in the production scripts. |
| `MPIEXEC`, `MPIEXEC_PATH` | Launcher name (default `mpirun`) or an explicit executable path, which takes precedence. |
| `FLOWSEIVE_EXE` | Absolute path to an alternative executable. The spelling matches the scripts. |
| `TEST_DIR` | Alternate case directory containing `flowsieve.in` and the appropriate `INPUT/ERA5_test.nc` or `INPUT/ROMS_test.nc` for external data. Use an absolute path. |
| `CONDA_INIT_SCRIPT`, `CONDA_ENV` | Initialization script (default `$HOME/runConda.sh` if present) and environment (default `mpiNetCDF`). |
| `CONDA_DEACTIVATE_COUNT` | Layers to exit before MPI. Default `2`; use `1` for a single active layer. |
| `PYTHON` | Python command, default `python` in the activated environment. |
| `MPI_OUTPUT` | Analytical production log path only. All production launchers save `flowsieve_mpi.out` by default. |
| `PETSC_OPTIONS` | Additional PETSc options. Production launchers request a convergence reason and fail on nonconvergence. |

## Interpret the diagnostics

- Use `verbose=.true.` to compare assembly, level, decomposition and total
  time with the same input and rank count. The Fortran total excludes
  Python generation and plotting.
- Check the PETSc convergence reason for each solve. MG reports one outer
  solve per velocity pair and depth; nested solvers report one per level. LSQR can stop on
  `CONVERGED_RTOL_NORMAL`. This is not a bound on wind reconstruction error.
  Reaching `max_iterations` alone does not prove convergence.
- For either CG solver, verbose output includes the relative normal residual
  recomputed from the final potentials when the right-hand side is nonzero.
  For normal equations `Hx = g`, this is `‖Hx − g‖₂ / ‖g‖₂`. It can differ
  from the iterative estimate used by PETSc. Compare the reconstruction
  and derivative errors below when evaluating different solver types.
- For ERA5, sum the two reconstructed parts and subtract the input. Wind
  RMS is area-weighted and excludes pole rows. The combined RMS is the
  quadratic mean of the two component RMS values (m/s). Check absolute
  maxima for localized errors.

### Reading the figures

All tests use the same plotting conventions. The original divergence and
curl maps have fixed limits of **±1 × 10⁻⁵ s⁻¹**. Saturated colors do not
clip the values used in RMS or absolute maxima. Gray indicates missing or
excluded samples. Original and reconstructed velocities share a scale;
velocity errors use ±10 times their own RMS.

- The independent A-grid finite-volume maps use **±1 × 10⁻⁶ s⁻¹** for
  divergence of the rotational part and curl of the potential part. Keep
  these diagnostics for comparisons across discretizations.
- The native A-grid check uses the derivatives from the discrete equations
  on complete interior stencils. These residuals and the analytical C-grid
  residuals use ±10 RMS so roundoff is visible. Small native residuals
  confirm discrete consistency, not the uniqueness of the physical split.
- ERA5 and ROMS use area-weighted RMS. For compatibility, the ERA5
  derivative keys ending in `_l2` also denote area RMS. Analytical tests
  report ordinary sample RMS, maxima and unnormalized derivative L2 norms
  separately. Compare the same grid, operator, mask and norm.
- A tight solver tolerance improves the velocity fit, not necessarily the
  independent divergence and curl. PETSc's iterative stopping estimate can
  fall below the tolerance even if the explicitly recomputed residual does not.
