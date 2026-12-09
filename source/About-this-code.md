# About this code

FlowSieve Fortran performs spatial coarse-graining and filtering of fields on a
spherical ocean grid. It reads ROMS-style NetCDF files, distributes work over
MPI processes, optionally performs Helmholtz decomposition, applies an
isotropic spherical filter, and writes the filtered fields back to NetCDF.

## High-level workflow

The executable follows this sequence:

```text
MPI initialization
        |
        v
Read runtime namelists and allocate configuration
        |
        v
Read and broadcast grid geometry
        |
        v
Allocate field storage and distribute grid columns across MPI ranks
        |
        v
For each input file and time index:
  read selected scalar/vector fields from NetCDF
  broadcast fields to all MPI ranks
  optionally smooth scalar land points
  optionally compute/read Helmholtz potentials
  compute coarse-grained values at each owned grid point
  gather results on the master rank
  reconstruct filtered vector fields when Helmholtz mode is enabled
  write filtered fields and metadata to NetCDF
        |
        v
Deallocate arrays, finalize PETSc/MPI, and exit
```

The exact execution path is controlled by the preprocessor definitions in
`src/config.h`. For example, `GAUSSLANDSMOOTH` enables land-point smoothing and
`HELMHOLTZ` selects the in-process Helmholtz decomposition path. When
`HELMHOLTZ` is disabled, the program reads previously generated potential files
from the configured output directory.

## Module responsibilities

### Program and configuration

- `main.F90` is the application driver. It initializes MPI, reads the
  configuration, loops over files and times, invokes filtering, writes output,
  and performs cleanup.
- `configurationMod.F90` defines the configuration type and reads the Fortran
  namelists containing paths, dimensions, field names, filter lengths, and
  solver tolerances.
- `input_data_info.F90` converts configuration values into broadcast-ready
  input metadata, including vertical level indices and time ranges.
- `kinds.F90` centralizes integer, real, and logical kind definitions.
- `constants.F90` contains physical/numerical constants and conversion factors.
- `mpiwrapper.F90` provides the small MPI lifecycle wrapper used by the rest of
  the application.

### Grid and field state

- `gridModule.F90` owns grid dimensions and geometry such as latitude,
  longitude, cell area, grid spacing, and Coriolis values.
- `fields.F90` owns unfiltered input arrays, Helmholtz potential arrays,
  filtered arrays, and MPI gather/scatter storage.
- `preprocess.F90` performs optional Laplace smoothing of scalar values over
  land points before filtering.

### NetCDF I/O

- `ncdf_wrapper.F90` converts NetCDF status codes into readable fatal errors.
- `netcdf_io.F90` contains low-level NetCDF variable, dimension, coordinate,
  and attribute helpers.
- `read_write.F90` implements application-level grid reads, input field reads,
  Helmholtz potential reads/writes, and filtered output writes.

### Filtering and numerical operators

- `filterparallel.F90` partitions grid columns across MPI ranks, constructs
  filter neighborhoods and kernels, gathers the required fields, applies the
  weighted filter, and stores the results.
- `coarsening.F90` reduces fine-grid fields and grid metrics to coarse
  multigrid levels while retaining padded boundary information.
- `interpolation.F90` interpolates coarse-grid fields back onto fine-grid
  latitude/longitude locations.
- `operators.F90` computes finite-volume/finite-difference gradients,
  divergence, curl, and poloidal/toroidal velocity components.

### Helmholtz decomposition

- `helmHoltzDecomp.F90` builds and solves the PETSc linear systems for the
  Helmholtz potentials, including matrix assembly, right-hand-side assembly,
  solution gathering, and solver cleanup.
- `multiGridHelmHoltz.F90` manages the hierarchy of coarsened grids and uses
  the Helmholtz solver at each configured level. It also reconstructs vector
  fields from filtered potentials.

## Data movement and parallelism

The master MPI rank reads the grid and input NetCDF fields. Grid geometry and
input arrays are broadcast to all ranks. The horizontal grid is divided by
columns in `filterparallel.F90`; each rank filters the columns assigned to it.
Filtered arrays are gathered on the master rank before NetCDF output is
written. This design keeps file I/O centralized while parallelizing the
expensive neighborhood and kernel calculations.

## Configuration flow

The runtime input is read from standard input, normally by redirecting a file
such as `tests/input.in`:

```bash
mpirun -n 4 build/FlowSieve_Fortran/FlowSieve_Fortran < tests/input.in
```

The `/input/` namelist establishes dimensions, paths, time indices, solver
settings, and field counts. The subsequent namelists provide the file names,
field names, vertical indices, coarse factors, and filter lengths. Counts must
match the corresponding lists.

## Output flow

For each input time step, the program writes a filtered NetCDF file under
`OutputPath`. The output includes filtered scalar fields, reconstructed vector
components, coordinate variables, filter-length coordinates, and copied field
metadata. If Helmholtz processing is enabled, intermediate potential files are
also written or read from the configured output directory.
