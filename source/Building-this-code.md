# Building this code

The build follows the MOM6/GFDL pattern: `list_paths` creates a `path_names`
manifest, and `mkmf` uses that manifest plus a compiler template to generate a
dependency-aware Makefile.

## Prerequisites

Install or obtain the external GFDL `mkmf` tools. The repository does not copy
them into the MIT-licensed source tree. Both `mkmf` and `list_paths` must be
available in the same directory, or supplied explicitly with `MKMF` and
`LIST_PATHS`.

You also need Intel MPI/Fortran, NetCDF-Fortran (`nf-config`), and PETSc.

## Generate and build

From the repository root:

```bash
make MKMF=/path/to/mkmf
```

This performs the following steps:

1. Scans `src/` into `build/mkmf/path_names`.
2. Runs `mkmf` with `config/mkmf/flowsieve-intel.mk`.
3. Generates `build/mkmf/Makefile`.
4. Builds `build/mkmf/FlowSieve_Fortran`.

Override site-specific paths when needed:

```bash
make MKMF=/path/to/mkmf \
     PETSC_DIR=/path/to/petsc \
     NF_CONFIG=/path/to/nf-config
```

To use a different compiler or platform, copy the template in
`config/mkmf/`, adjust it, and update `scripts/generate_makefile.sh` to select
the new template.

Clean generated mkmf output with:

```bash
make clean
```
