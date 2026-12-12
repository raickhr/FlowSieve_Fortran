# Build instructions

FlowSieve Fortran uses the MOM6/GFDL build pattern. The repository includes
the GFDL `mkmf` tool as a pinned Git submodule. `list_paths` scans the Fortran
source tree into a `path_names` manifest, and `mkmf` generates a dependency-aware
Makefile from that manifest.

## 1. Clone the repository

Clone with submodules enabled:

```bash
git clone --recurse-submodules https://github.com/raickhr/FlowSieve_Fortran.git
cd FlowSieve_Fortran
```

If you already cloned without `--recurse-submodules`, initialize the bundled
tool with:

```bash
git submodule update --init --recursive
```

The bundled tool is located at `tools/mkmf/`. The repository records the exact
mkmf revision, so different checkouts use the same build-generation tool.

## 2. Install prerequisites

The default template targets an Intel MPI/Fortran environment. Install or make
available:

- GNU Make
- Perl 5, required by mkmf
- Intel Fortran (`ifx`) and Intel MPI, including `mpiifx` or `mpiifort`
- NetCDF-Fortran, including `nf-config`
- PETSc

On macOS with Homebrew GNU Fortran and Open MPI, use the included macOS
template instead:

```bash
make MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
```

The macOS template defaults to Homebrew's `/opt/homebrew` prefix. Override
`PETSC_DIR`, `NF_CONFIG`, or `NC_CONFIG` if your installation uses different
paths.

Check the commands before building:

```bash
make --version
perl --version
command -v ifx
command -v mpiifx || command -v mpiifort
command -v nf-config
```

The compiler wrapper must exist before running `make`. If all Intel MPI
wrappers are missing, load the compiler module that provides Intel Fortran; the
MPI module alone is not sufficient. On Princeton Stellar, a typical module
setup is:

```bash
module load intel-oneapi/2024.2
module load intel-mkl/2024.2
module load intel-mpi/oneapi/2021.13
module load fftw/oneapi-2024.2/intel-mpi/3.3.10
module load hdf5/oneapi-2024.2/intel-mpi/1.14.4
module load netcdf/oneapi-2024.2/hdf5-1.14.4/intel-mpi/4.9.2

which ifx
which mpiifx
which mpiifort
```

If these commands return nothing, use `module spider` to find the Stellar
Intel compiler module that supplies Fortran. Do not proceed until `ifx` and an
Intel MPI Fortran wrapper are visible.

## 3. Configure and build

From the repository root, run:

```bash
make
```

The top-level Makefile runs `scripts/generate_makefile.sh`, which:

1. Uses `tools/mkmf/bin/list_paths` to scan `src/`.
2. Writes `build/FlowSieve_Fortran/path_names`.
3. Uses `tools/mkmf/bin/mkmf` and `config/mkmf/flowsieve-intel.mk`.
4. Writes the generated Makefile to `build/FlowSieve_Fortran/Makefile`.
5. Compiles and links `build/FlowSieve_Fortran/FlowSieve_Fortran`.

To configure and build the production executable once:

```bash
make configure
make -C build/FlowSieve_Fortran -j4 FlowSieve_Fortran
```

The production test launcher does not rebuild this executable. After this
one-time build, it runs only the Python input/diagnostic scripts and the
existing executable:

```bash
make analytical-full-sphere-test
```

The test namelist enables runtime verbose reporting, which prints major steps
and timings. Set `FLOWSEIVE_EXE` if the executable is stored outside
`build/FlowSieve_Fortran/FlowSieve_Fortran`.

On Stellar, set the PETSc and NetCDF-Fortran locations explicitly. If the
active Python environment supplies `nf-config`, use that path:

```bash
export PETSC_DIR=/home/$USER/software/petsc_intel_oneapi
export NF_CONFIG="$CONDA_PREFIX/bin/nf-config"
command -v "$NF_CONFIG"

make clean
make MKMF_TEMPLATE=config/mkmf/flowsieve-intel.mk \
     FC=mpiifx LD=mpiifx \
     PETSC_DIR="$PETSC_DIR" NF_CONFIG="$NF_CONFIG"
```

Use `FC=mpiifort LD=mpiifort` if that is the Intel MPI wrapper provided by
Stellar. If `nf-config` is not found, install NetCDF-Fortran in the active
environment or locate the site copy with:

```bash
find /usr/local /opt -name nf-config -type f -perm -111 2>/dev/null
```

## 4. Configure site-specific dependencies

The default PETSc location is defined in
`config/mkmf/flowsieve-intel.mk`. Override it without editing the template:

```bash
make PETSC_DIR=/path/to/petsc NF_CONFIG=/path/to/nf-config
```

You can also use an alternative mkmf checkout:

```bash
make MKMF=/path/to/mkmf LIST_PATHS=/path/to/list_paths
```

The numerical workflow is controlled by the runtime namelist rather than
compile-time feature flags. The settings are split into separate Fortran
namelist groups so related values can be edited independently:

- `&paths`: input and output directories;
- `&grid`: grid type, domain, units, and coordinate names;
- `&fieldCounts`: numbers of scalar and vector fields;
- `&coordinates`: time and vertical-coordinate metadata;
- `&operations`: land filling, Helmholtz decomposition, filtering, and verbosity;
- `&solver`: multigrid levels, tolerances, and iteration limits;
- `&runtime`: filter count and land-fill smoothing iterations.

The field-specific groups (`&fileList`, `&scalar2DList`, `&scalar3DList`,
`&vector2DList`, `&vector3DList`, `&coarseFactorList`, `&filterLenList`, and
`&fillList`) follow these runtime groups. The canonical example is
`tests/flowsieve.in`:

```bash
do_land_fill = .true.
do_helmholtz = .true.
do_filtering = .true.
```

## 5. Clean generated files

Remove generated mkmf files, objects, modules, and the executable with:

```bash
make clean
```

The source tree and the `tools/mkmf` submodule are not removed.

## Vertical coordinates and field allocation

There is one vertical coordinate per input field; the program does not use a
second staggered vertical `w` axis. Set `vertdim_name` to the coordinate name
used by the file and set `vertical_axis_type` to `pressure`, `depth`, `sigma`,
`density`, or `auto`. The coordinate units and orientation are taken from the
NetCDF coordinate metadata. A vector's three components must share the same
vertical coordinate and level count. The current filtering/Helmholtz storage
still requires a common level count; support for independently allocated
heterogeneous fields is the next production refactor and is intentionally not
hidden behind a legacy compatibility mode.

The namelist does not contain `nx`, `ny`, `nz`, `nt`, time bounds, or a vertical
index list. These are inferred from the input file, and all available times and
levels are processed.

## Troubleshooting

### `mkmf was not found`

Make sure submodules are initialized:

```bash
git submodule update --init --recursive
```

Or provide an external mkmf installation using `MKMF` and `LIST_PATHS`.

### `nf-config: command not found`

Install NetCDF-Fortran or set `NF_CONFIG` to the full path of its
`nf-config` executable.

### `ifx`, `mpiifx`, or `mpiifort: command not found`

This is a compiler/module setup problem, not a source-code problem. Load the
Stellar module that provides Intel Fortran and Intel MPI, then verify with
`which ifx` and `which mpiifx` or `which mpiifort`. Override `FC` and `LD` on
the `make` command line if the available wrapper has a different name.

## Analytical Full Sphere Helmholtz Decomposition test

The Python test environment should contain NumPy, NetCDF4, Matplotlib, and
cmocean. In
the `mpiNetCDF` conda environment, the complete test workflow is:

```bash
conda activate mpiNetCDF
python -m pip install -r tests/requirements.txt
make MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
make test
```

On Stellar, keep the Intel/MPI modules loaded and use the Intel mkmf profile.
Activate `mpiNetCDF` temporarily to install the Python test dependencies:

```bash
conda activate mpiNetCDF
python -m pip install -r tests/requirements.txt
export PETSC_DIR=/home/$USER/software/petsc_intel_oneapi
export NF_CONFIG="$CONDA_PREFIX/bin/nf-config"

FC=mpiifx PETSC_PREFIX="$PETSC_DIR" \
  NETCDF_PREFIX="$(dirname "$(dirname "$(command -v nf-config)")")" \
  NF_CONFIG="$NF_CONFIG" make cgrid-test
MPI_NPROCS=8 NX=1024 NY=512 make analytical-full-sphere-test \
     MKMF_TEMPLATE=config/mkmf/flowsieve-intel.mk \
     FC=mpiifx LD=mpiifx PETSC_DIR="$PETSC_DIR" NF_CONFIG="$NF_CONFIG"
```

Use `mpiifort` in both places if that is the wrapper provided by Stellar. The
production launcher manages `mpiNetCDF` itself: it activates the environment
for Python input generation, deactivates it for the Fortran/MPI executable,
then reactivates it for Python verification and plotting. Set `CONDA_ENV` to
override the environment name. The launcher deactivates the Conda layers before
resolving `mpirun`; set `CONDA_DEACTIVATE_COUNT` if your site requires a
different number of deactivations. Set `MPIEXEC_PATH` explicitly when a
specific MPI installation must be used. If Conda initialization is stored in
a custom script such as `~/runConda.sh`, the launcher sources it automatically;
override the path with `CONDA_INIT_SCRIPT` if necessary.

The production launcher defaults to one MPI rank for a predictable fresh-clone
test. Set `MPI_NPROCS=8` for an eight-rank run; set `NX` and `NY` to change the
generated analytical fixture. For example:

```bash
MPI_NPROCS=8 NX=1024 NY=512 make analytical-full-sphere-test
```

The script performs three steps: it generates production C-grid input
and grid-metrics NetCDF files from the real spherical-harmonic mode with degree
`n=5` and order `m=3`, writes a dedicated namelist, runs the full executable
with the requested MPI processes, and runs the Python verification. It does not
compile or rebuild the executable.
The generated velocity is scaled to a peak component speed of approximately
2 m s-1.

All analytical test artifacts are kept under
`tests/analytical_vel_Helmholtz_decomp_test/`:

- `production/input/input.nc`: Python-generated production velocity field;
- `production/flowsieve.in`: runtime namelist;
- `production/output/input_phi_psi_time001.nc`: full-code multigrid decomposition output;
- `production/plots/production_velocity_reconstruction.png`: a 2x3 figure with original `u`,
  reconstructed `u`, and `u` difference in the top row, and the corresponding
  `v` fields in the bottom row, with difference norms in the titles;
- `production/plots/production_decomposed_diagnostics.png`: divergence of the divergence-free
  component and curl of the curl-free component, with their L2 norms.

The production launcher defaults to one MPI process. Override it with
`MPI_NPROCS`, `PYTHON`, `MPIEXEC`, `NX`, `NY`, `M`,
or `N` if needed. The default spherical-harmonic mode is `m=3`, `n=5`; for
example, to run `m=2`, `n=6`:

```bash
M=2 N=6 tests/analytical_vel_Helmholtz_decomp_test/production/run_test.sh
```

To run the same complete workflow through Make:

```bash
make analytical-full-sphere-test
```

The full-code test uses `make` and the selected mkmf profile; it does not use
the standalone PETSc test program.

The standalone C-grid PETSc test is kept alongside the production test under
`tests/analytical_vel_Helmholtz_decomp_test/standalone/`. Run it with:

```bash
tests/analytical_vel_Helmholtz_decomp_test/standalone/run_test.sh
```

The standalone test writes its input, output, and plots under
`tests/analytical_vel_Helmholtz_decomp_test/standalone/`; its figures are
`plots/velocity_reconstruction.png` and
`plots/decomposed_field_diagnostics.png`.

The standalone solver uses the same discrete solver formulation as the
production code: it forms (A^T A) and (A^T b), then solves the resulting
system with PETSc conjugate gradients and GAMG preconditioning. Its matrix is
kept on `PETSC_COMM_SELF` so the compact test executable remains independent
of the production MPI decomposition; the production path uses the same
operator and solver with distributed PETSc matrices.

The standalone and production runtimes should not be interpreted as a direct
parallel speed comparison. Standalone assembles one local matrix and performs
one solve. Production also assembles every configured multigrid level,
performs residual-correction solves, and synchronizes distributed PETSc data.
Those setup and communication costs can make production slower on a single
node or moderate grid, even with eight MPI ranks. For a fair solver comparison,
set `ncoarse_levels = 1` and use identical grid and tolerance settings. Use
the `4, 2, 1` hierarchy when measuring the production configuration intended
for large distributed domains. Multiple MPI ranks do not parallelize the
standalone matrix because it uses `PETSC_COMM_SELF`; each rank would instead
construct an independent copy.
