# Build FlowSieve

The build creates one MPI executable. The grid, variables, solver and
interpolation orders are runtime choices: changing the
[namelist](Configuration.md) does not require recompilation.

## 1. Get the source and build tools

```bash
git clone --recurse-submodules https://github.com/raickhr/FlowSieve_Fortran.git
cd FlowSieve_Fortran
```

For an existing checkout missing `tools/mkmf/bin/mkmf`, run
`git submodule update --init --recursive` from the repository root. All
commands below start there and use Bash.

| Dependency | What to check |
| --- | --- |
| Git, GNU Make, Perl and a POSIX shell | The pinned GFDL `mkmf` submodule generates the Fortran dependency rules. |
| Fortran compiler and MPI | Use an MPI Fortran wrapper for both compilation and linking. The launcher must use the same MPI installation. |
| NetCDF-Fortran | `nf-config --fflags` must locate `netcdf.mod`; `nf-config --flibs` must supply the link libraries. NetCDF-C alone is insufficient. |
| PETSc | Use a real, double-precision, Fortran-enabled build compatible with the compiler and MPI. The templates expect `include/` and `lib/` under `PETSC_DIR`. |
| Production tests only | Bash, Conda, `ncdump` and the packages in `tests/requirements.txt` (including Jupyter notebook execution). The MPI executable itself does not require Python. |

## 2. Choose one compiler environment

### Kumo at WHOI

Use a shell without Conda MPI on its search paths. The local setup script
loads Intel oneAPI and the matching NetCDF/HDF5 installation. These paths
use the current user's home directory; substitute your installation prefix
if different.

```bash
source ~/myLibraries/netcdf_intel/setEnvVars.sh
export PETSC_DIR="$HOME/myLibraries/petsc"
export NF_CONFIG="$HOME/myLibraries/netcdf_intel/bin/nf-config"
command -v ifx mpiifx mpirun
"$NF_CONFIG" --version
"$NF_CONFIG" --fflags
"$NF_CONFIG" --flibs
ls "$PETSC_DIR/include/petsc" "$PETSC_DIR"/lib/libpetsc.*
make -j6 MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
```

The template sets `FC=mpiifx` and `LD=mpiifx`. This is the Intel MPI
wrapper for `ifx`. It uses `-O3 -xCORE-AVX512 -fp-model=precise` on
Kumo's Intel Core i9-10980XE. Do not assume that binary will run on other
processors. For a different Intel CPU, use an appropriate architecture flag
or pass `INTEL_ARCH_FLAGS=` to omit the Kumo-specific flag.

If oneAPI says `setvars.sh has already been run`, check the wrapper paths and
`nf-config` output above. The message means initialization was skipped, not
that the build failed. A fresh shell is preferable to repeatedly forcing
initialization.

### Other Intel MPI systems, including Stellar

The default template is `config/mkmf/flowsieve-intel.mk`. Load the site's
Fortran, MPI, HDF5, NetCDF and PETSc environment first. For example, an
existing Princeton Stellar setup used the following modules; check the
available versions with `module spider` on your system.

```bash
module load intel-oneapi/2024.2 intel-mkl/2024.2 intel-mpi/oneapi/2021.13
module load fftw/oneapi-2024.2/intel-mpi/3.3.10
module load hdf5/oneapi-2024.2/intel-mpi/1.14.4
module load netcdf/oneapi-2024.2/hdf5-1.14.4/intel-mpi/4.9.2
```

Set the PETSc prefix and the path to the compatible **Fortran** configuration
tool. For example:

```bash
export PETSC_DIR="$HOME/software/petsc_intel_oneapi"
export NF_CONFIG="$(command -v nf-config)"
command -v mpiifx mpirun
"$NF_CONFIG" --flibs
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-intel.mk FC=mpiifx LD=mpiifx
```

If a site provides the classic Intel compiler and matching libraries instead,
override both commands with `FC=mpiifort LD=mpiifort`. Avoid selecting
`nf-config` from a Python environment built with a different Fortran compiler.

### macOS with Homebrew

Use the GNU Fortran/Open MPI template. With the dependencies installed
under the default Apple Silicon prefix, build and check the same toolchain:

```bash
export PATH="/opt/homebrew/bin:$PATH"
export MPIEXEC_PATH=/opt/homebrew/bin/mpirun
command -v mpifort nf-config nc-config
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
make interpolation-test MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
```

For other prefixes, put the matching MPI wrappers on `PATH`, set
`MPIEXEC_PATH` to that installation's `mpirun`, and pass the installed
locations explicitly:

```bash
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk \
  PETSC_DIR="$(brew --prefix petsc)" \
  NF_CONFIG="$(brew --prefix netcdf-fortran)/bin/nf-config" \
  NC_CONFIG="$(brew --prefix netcdf)/bin/nc-config"
```

## 3. Check the build

Verify the executable exists, then run the interpolation check if you
have not already done so. The template below is the **Kumo** example:

```bash
test -x build/FlowSieve_Fortran/FlowSieve_Fortran
make interpolation-test MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
```

Use the same template and dependency overrides as the preceding build.
The interpolation check is a small, single-process test. It checks midpoint
weights, the periodic seam, boundaries, masked stencils, staggered potentials
and gauge constraints. Expect `Helmholtz interpolation tests passed`.
To enable Intel array bounds checks for this test only:

```bash
make interpolation-test MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk \
  FFLAGS="-O0 -g -check bounds -fpe0 -traceback"
```

For an MPI end-to-end check, [prepare the runtime](Running.md#prepare-the-runtime)
and run `MPI_NPROCS=4 make analytical-full-sphere-test`. This uses the
production executable with generated data, not the standalone program.
To include ERA5, ROMS and MOM6, follow the
[four-rank production workflow](Running.md#run-all-production-cases-with-four-mpi-ranks).
The Make option `-j4` controls build jobs, not MPI ranks.

## Build directories and rebuilding

`make` calls `scripts/generate_makefile.sh` to scan `src/` with `list_paths`
and generate `path_names` and a dependency-aware `Makefile`, then invokes
Make in `build/FlowSieve_Fortran/`. Edit the template or pass Make variables,
not the generated rules.

- `make configure` generates the build files without compiling. Pass the
  same `MKMF_TEMPLATE` used for the build.
- `make clean` removes the generated rules, objects, modules and production
  executable from the selected `MKMF_BUILD_DIR`. Rebuild after changing
  compilers, MPI stacks or flags; an existing object may otherwise be reused.
- `MKMF` and `LIST_PATHS` override the bundled tools. `CPPDEFS` supplies
  preprocessor definitions, not runtime settings.

For an isolated build, set **both** directory variables to the same absolute
path. The generator uses `BUILD_DIR` and the top-level Makefile uses
`MKMF_BUILD_DIR`.

```bash
out="$PWD/build/tests/kumo-check"
make -j6 MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk \
  BUILD_DIR="$out" MKMF_BUILD_DIR="$out"
export FLOWSEIVE_EXE="$out/FlowSieve_Fortran"
```

The launcher variable really is spelled `FLOWSEIVE_EXE`. Unset it to switch
back to the default executable.

## Troubleshooting

| Symptom | Check |
| --- | --- |
| `mkmf was not found` or missing `list_paths` | Initialize the submodule and check that the two scripts under `tools/mkmf/bin/` are executable. |
| `mpiifx: command not found` | Load both Intel Fortran and Intel MPI, then check `command -v mpiifx`. |
| Missing `netcdf.mod` or a module-version error | Inspect `"$NF_CONFIG" --fflags` and the compiler used to build NetCDF-Fortran. |
| Missing PETSc modules or `-lpetsc` | Check `PETSC_DIR`, Fortran bindings and library search paths. |
| Launch failures or conflicting MPI libraries | Outside Conda, check `command -v mpirun`. On Linux inspect `ldd build/FlowSieve_Fortran/FlowSieve_Fortran` for the MPI, PETSc and NetCDF libraries and unresolved dependencies. |

## Build the documentation

Use a separate Python environment for the documentation packages in the
repository-root `requirements.txt`. The following builds the Sphinx site
without writing into the production build or the checked-in HTML snapshot.

```bash
python -m pip install -r requirements.txt
make -C source html BUILDDIR=../build/tests/docs SPHINXOPTS="-W --keep-going"
```

Open `build/tests/docs/html/index.html`. Read the Docs builds from
`source/conf.py` using the same requirements file.
