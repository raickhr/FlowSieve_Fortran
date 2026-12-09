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

Preprocessor definitions are controlled by `CPPDEFS`. The default enables
Gaussian land smoothing:

```bash
make CPPDEFS='-DGAUSSLANDSMOOTH'
```

## 5. Clean generated files

Remove generated mkmf files, objects, modules, and the executable with:

```bash
make clean
```

The source tree and the `tools/mkmf` submodule are not removed.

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
