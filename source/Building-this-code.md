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
- Intel Fortran and Intel MPI, including `mpiifx`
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
command -v mpiifx
command -v nf-config
```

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

To build in parallel after configuration:

```bash
make configure
make -C build/FlowSieve_Fortran -j4 FlowSieve_Fortran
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
compile-time feature flags. The canonical example is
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

### `mpiifx: command not found`

Load the Intel oneAPI/MPI environment or adapt
`config/mkmf/flowsieve-intel.mk` for the compiler available on your system.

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

The production launcher defaults to one MPI rank for a predictable fresh-clone
test. Set `MPI_NPROCS=8` for an eight-rank run; set `NX` and `NY` to change the
generated analytical fixture. For example:

```bash
MPI_NPROCS=8 NX=1024 NY=512 make analytical-full-sphere-test
```

The script performs all four steps: it builds the full FlowSieve Fortran
executable with the multigrid Helmholtz path, generates production A-grid input
and grid-metrics NetCDF files from the real spherical-harmonic mode with degree
`n=5` and order `m=3`, writes a dedicated namelist, runs the full executable
with eight MPI processes, and runs the Python verification.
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

The default eight-process MPI run matches the eight cores on the Apple M3
machine. Override it with `MPI_NPROCS`, `PYTHON`, `MPIEXEC`, `NX`, `NY`, `M`,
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
