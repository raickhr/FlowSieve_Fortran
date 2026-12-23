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
All three production cases need the `ncdump` executable as well as the Python NetCDF package.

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

## Analytical test: generated full-sphere winds

```bash
MPI_NPROCS=2 make analytical-full-sphere-test
# Equivalent direct launch, or select one mode with --a-to-a, --a-to-c or --c-to-c.
case_dir=tests/analytical_vel_Helmholtz_decomp_test/production
MPI_NPROCS=2 "$case_dir/run_test.sh" --all
```

The Make target runs all three modes by default. The script without flags
defaults to A → A, like ERA5 and ROMS. For compatibility, setting
`GRID_TYPE=A` or `GRID_TYPE=C` selects just the corresponding native run
when no explicit flag is given. Each mode has its own `INPUT/`, `OUTPUT/`,
`plots/`, namelist and MPI log, as in the [external cases](#era5-and-roms-run-and-compare-the-three-grids).
The generator writes `INPUT/analytical_test.nc` in each mode directory.
No external data or prior run is needed.

The defaults are `NX=256`, `NY=128`, spherical harmonic order `M=3`, degree
`N=5` and peak component speed 2 m/s. The potentials have cosine and sine
longitude phases. These tests use discrete derivatives of known potentials,
not a pointwise continuum solution.

- **A → A:** collocated centered differences, with the solver's reflected
  end conditions on the first and last fitted latitude rows.
- **A → C:** the same A-grid fixture, interpolated by the solver. For order
  two, the checker independently verifies the face averages, including the
  periodic seam. It measures reconstruction against the saved face targets.
- **C → C:** generate the harmonic directly on staggered faces, independently
  of A → C. Check that the solver did not change the input velocities.

Both native runs also compare each component with the manufactured
`exact_*` fields. Interpolating the A-grid components individually need not
preserve their C-grid divergence or curl, so that comparison is not made for
A → C. The solver uses CG + GMG with `rel_tol=1d-12`; the separate Python
regression limit is `1e-6` for relative reconstruction and for the maximum
native component error divided by peak input speed.

Use the **unprefixed** area-weighted metrics in `OUTPUT/diagnostics.txt`
to compare with ERA5 and ROMS. The additional `production_*` keys retain the
original unweighted regression. Each mode writes `plots/velocity_reconstruction.png`
and `plots/decomposed_field_diagnostics.png` using the common map layouts.

For the larger case on Kumo:

```bash
MPI_NPROCS=18 NX=1024 NY=512 make analytical-full-sphere-test
```

### Native A-grid regression without ERA5 data

The small manufactured fixture uses centered derivatives of smooth potentials.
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
  python tests/test_native_a.py verify "$case_dir/a_to_a/OUTPUT/ERA5_test_phi_psi_time001.nc"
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

## ERA5 and ROMS: run and compare the three grids

The two datasets stay in separate case directories. After placing each
NetCDF file in its own `INPUT/` (see below), use the same command-line
options for either case:

```bash
era=tests/ERA5_U10_helmholtz_decomp_test
roms=tests/ROMS_Agrid_test
"$era/run_test.sh" --all
"$roms/run_test.sh" --all
```

| Option | Run directory | Velocity reference and diagnostic operator |
| --- | --- | --- |
| `--a-to-a` (default) | `a_to_a/` | Original centers; conservative symmetric FD. |
| `--a-to-c` | `a_to_c/` | Saved interpolated faces; conservative flux and circulation. |
| `--c-to-c` | `c_to_c/` | Saved faces read directly as C input; same C operators, no interpolation. |
| `--all` | All three, in order | Run each solve and its checks independently. |

Each launcher uses its case's `flowsieve.in` as a template. It sets the
grid pair from the option, leaving the solver and fill settings unchanged.
The run directories are generated locally and can be regenerated:

```text
<case>/
  INPUT/<dataset>_test.nc
  flowsieve.in
  run_test.sh
  a_to_a/                    # same layout in a_to_c/ and c_to_c/
    INPUT/<dataset>_test.nc
    flowsieve.in
    <dataset>_test.ncdump.txt
    flowsieve_mpi.out
    OUTPUT/
      <dataset>_test_phi_psi_time001.nc
      <dataset>_output.ncdump.txt
      diagnostics.txt
    plots/
      [pair_]velocity_reconstruction.png
      [pair_]decomposed_field_diagnostics.png
```

The A-input runs link to their own case's original file. A → C adds
`_c` before `_time001.nc` and saves the interpolated `input_*` fields
alongside the decomposition. Run it before `--c-to-c`: both supplied
fixtures start on A grids, so the launcher extracts those first-record
face fields, coordinates and mask into a C-grid input under `c_to_c/INPUT/`.
It does **not** use the sum of the decomposed components. This tests C-grid
readback, not a second independent observation. The diagnostic verifies
that the C → C solver preserves the input face values.

For ROMS, this equality applies to **wet faces**, not the filled land
extension. A → C fills land at centers before averaging onto faces, then
masks coastal faces on disk. C → C fills the missing faces directly. The
two components can therefore differ even when their sums agree on wet
faces. Compare each reconstruction to its input, not to the other split.

Both cases report the same area-weighted metrics in `OUTPUT/diagnostics.txt`.
Compare `velocity_difference_rms_m_s` (m/s), `reconstruction_relative_l2`
(dimensionless), `divFree_divergence_rms` and `curlFree_curl_rms` (s⁻¹).
ERA5 has one wind pair. ROMS prefixes metric keys and figure names with
`barotropic` or `sigma`. Each pair gets a 2 × 3 velocity figure (input,
reconstruction, error) and a 2 × 2 derivative figure (input divergence and
curl alongside the corresponding residuals). See [Reading the figures](#reading-the-figures).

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

The [namelist](Configuration.md) selects unregularized CG with geometric
multigrid (`solver_type='mg'`) and `rel_tol=1d-12`. The default run writes
`a_to_a/OUTPUT/ERA5_test_phi_psi_time001.nc`. A → C writes
`a_to_c/OUTPUT/ERA5_test_phi_psi_c_time001.nc` with `input_u10` and
`input_v10` and both components on the same faces.

The diagnostic reads the output grid from the file. For A → A it uses
conservative centered differences and omits stencils touching either pole.
For both C outputs it measures velocity errors relative to the saved face targets
and uses flux divergence and circulation curl directly on those faces.

Recompute metrics without rerunning MPI or replacing the plots:

```bash
era=tests/ERA5_U10_helmholtz_decomp_test
(
  source ~/runConda.sh
  conda activate mpiNetCDF
  python "$era/plot_era5_helmholtz.py" \
    --input "$era/a_to_a/INPUT/ERA5_test.nc" \
    --output "$era/a_to_a/OUTPUT/ERA5_test_phi_psi_time001.nc"
)
```

Add `--plot-dir "$era/a_to_a/plots"` to redraw the plots.

### Compare settings without replacing a run

The scripts reuse output names. For a separate ERA5 case, copy the
namelist and share the original input. For example, use `--a-to-c`
and vary `velocity_interpolation_order` between 2, 4, 6 and 8.
Velocity interpolation is bypassed in A → A and C → C.

```bash
era="$PWD/tests/ERA5_U10_helmholtz_decomp_test"
case_dir=$(mktemp -d "$era/run.XXXXXX")
cp "$era/flowsieve.in" "$case_dir/"
ln -s "$era/INPUT" "$case_dir/INPUT"
# Edit "$case_dir/flowsieve.in" here.
set -o pipefail
TEST_DIR="$case_dir" MPI_NPROCS=18 "$era/run_test.sh" --a-to-c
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

The default output is `a_to_a/OUTPUT/ROMS_test_phi_psi_time001.nc`.
The checks compare time, depth, coordinates and masks to the input. RMS errors are area-weighted over wet cells.
Divergence and curl use only fully wet stencils without wrapping longitude.
Land is missing in the output potentials and velocities. To filter the
original extended potentials, run decomposition and filtering together:
a separate reload has only the saved wet potentials and zeros on land.

### ROMS A → C with interpolated velocities

```bash
./tests/ROMS_Agrid_test/run_test.sh --a-to-c
```

This runs the same fixture in `tests/ROMS_Agrid_test/a_to_c/`. The launcher
sets `output_grid='C'` in a copy of the namelist and keeps the A → A run.
In `a_to_c/OUTPUT/ROMS_test_phi_psi_c_time001.nc`, the fields
`input_ubar_eastward`, `input_vbar_northward`, `input_u_eastward` and
`input_v_northward` are the interpolated inputs **before decomposition**.
Each `curlFree_` and `divFree_` pair sums to its corresponding face target
up to the fit error. The script checks second-order interpolation against
neighbor averages, then evaluates the conservative operators on saved faces.

For either C output, U uses `lon_u` and center latitudes; V uses center
longitudes and `lat_v`. The potential φ stays at centers and ψ lives at
corners (`lon_u`, `lat_v`). C → C copies the original input faces without
interpolating. See [Helmholtz operators](About-this-code.md#helmholtz-solvers-and-differentiation-operators)
for boundary conditions, masks and the equations.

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

Each input `name.nc` produces `name_phi_psi_time001.nc` (A → A or C → C)
or `name_phi_psi_c_time001.nc` (A → C) when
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
| `MPI_OUTPUT` | Optional additional analytical log file. Each run saves its own `flowsieve_mpi.out`. |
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
- For both cases, sum the two reconstructed parts and subtract the input on
  the solve grid. Area-weighted RMS excludes pole rows and masked values. The combined RMS is the
  quadratic mean of the two component RMS values (m/s). Check absolute
  maxima for localized errors.

### Reading the figures

All maps use the zero-centered `cmocean.balance` palette. Blue is negative,
red is positive and gray marks missing samples. Input and reconstructed
velocities share a scale. Only colors saturate: RMS and maxima use the
unclipped data.

For ERA5 and ROMS, the same physical field uses the same limits in all three
modes. The table lists positive endpoints; the negative endpoints are their
opposites. The two ROMS layers have different current and derivative ranges.

| Field | u / v (m/s) | Input divergence / curl (s⁻¹) |
| --- | --- | --- |
| ERA5 10 m wind | 15 / 15 | 7.5e−5 / 7.5e−5 |
| ROMS depth average | 0.16 / 0.14 | 1e−6 / 8e−6 |
| ROMS sigma layer | 0.90 / 0.65 | 9e−6 / 1.5e−5 |

Reconstruction errors and derivative residuals use separate scales by
output grid. A → C and C → C share these limits. To adjust them for another
record, see `ERA5_LIMITS` and `ROMS_LIMITS` in `tests/diagnostic_plots.py`.
The analytical production and standalone cases instead adapt to the chosen
harmonic and resolution. They round up the 99.5th percentile of absolute
input values and the 95th percentile of absolute errors and residuals.

- Compare numerical magnitudes using the labels, not just the colors. Small residuals confirm
  consistency of the matched operators, not uniqueness of the physical split.
  A → A uses centered metric products; both C outputs use face integrals.
- All production cases use area-weighted RMS. For compatibility, the
  shared derivative keys ending in `_l2` also denote area RMS. Standalone
  and analytical `production_*` metrics use ordinary sample RMS, maxima
  and unnormalized derivative L2 norms. Compare the same grid, operator, mask and norm.
- A tight solver tolerance improves the velocity fit, not necessarily the
  independent divergence and curl. PETSc's iterative stopping estimate can
  fall below the tolerance even if the explicitly recomputed residual does not.
