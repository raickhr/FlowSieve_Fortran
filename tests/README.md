# Helmholtz tests

Each production case has a shared `INPUT/` directory, a launcher in
`run_scripts/`, and Python tools in
`python_scripts_for_diagnostics_input_preparation_and_plotting/`.
Each grid pair has its own namelist and results.

The case launchers call the [shared runner](common/run_scripts/run_helmholtz_case.sh).
[Shared Python tools](common/python_scripts/) handle plots, numerical checks,
and ERA5/GLORYS/ROMS C-grid input preparation. Run the separate
[interpolation unit test](unit_tests/helmholtz_interpolation.F90) from the
repository root with `make interpolation-test` using the same `MKMF_TEMPLATE`
as the production build.

| Case | Grid pairs | Input |
| --- | --- | --- |
| [Analytical production](Analytical/Production/) | AtoA, AtoC, CtoA, CtoC | Generated for each mode |
| [ERA5](ERA5_test/) | AtoA, AtoC, CtoC | `INPUT/ERA5_test.nc` |
| [GLORYS](GLORYS_test/) | AtoA, AtoC, CtoC | `INPUT/GLORYS_test.nc` |
| [ROMS](ROMS_test/) | AtoA, AtoC, CtoC | `INPUT/ROMS_test.nc` |
| [MOM6](MOM6_test/) | CtoC, CtoA, AtoA | `INPUT/MOM6_ocean_out_test.nc` |

For example, [analytical CtoA](Analytical/Production/CtoA/) contains:

```text
CtoA/
├── flowsieve.in
└── OUTPUT/
    ├── run.out
    ├── diangnostic.txt
    ├── plots/
    └── NetCDF results
```

The [standalone reference](Analytical/Standalone/) keeps its Fortran in
`source_code/` and has one `flowsieve.in` and `OUTPUT/` directly in the case
directory, with no grid-pair subdirectory. It runs separately.

## Running the production suite

After [building FlowSieve](../source/Building-this-code.md) and
[preparing Conda and MPI](../source/Running.md#prepare-the-runtime), place
the four local NetCDF inputs in the paths above, relative to each case.
Run the following from the repository root to use four MPI ranks per mode
and skip standalone:

```bash
(
  set -e
  export MPI_NPROCS=4 OMP_NUM_THREADS=1
  export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
  for case_dir in tests/Analytical/Production tests/ERA5_test tests/ROMS_test tests/MOM6_test tests/GLORYS_test; do
    "$case_dir/run_scripts/run_test.sh" --all
  done
)
```

This runs 16 configurations. `make test` is different: it includes standalone
and does not run ERA5, GLORYS, ROMS or MOM6. For one mode without external data:

```bash
MPI_NPROCS=4 tests/Analytical/Production/run_scripts/run_test.sh --c-to-a
```

Select one supported mode with `--a-to-a`, `--a-to-c`, `--c-to-a`, or
`--c-to-c`. Use `--all` to run every mode in that case. ERA5, GLORYS and ROMS
CtoC use the interpolated faces saved by AtoC, so run AtoC first if its
output is missing. MOM6 AtoA prepares a centered input from the native faces.
The launchers preserve edits to each mode's `flowsieve.in`.

GLORYS uses one surface record of packed `uo` and `vo`. The launcher
decodes the velocities to m/s in `INPUT/AtoA/GLORYS_test.nc` without changing
the source. The global solver expects both poles, so the test adds 120 rows
south of 80°S at the original 1/12° spacing. It solves with zero velocity on
land and added rows, not a coastal boundary condition. Diagnostics use the
prepared `ocean_mask` (both neighbors wet on faces), not the solver's global
mask. Keep the prepared A input alongside the C input for diagnostics.

See [Running](../source/Running.md) for environment settings, diagnostics,
and comparison notebooks. The production launchers put generated notebook
copies and text reports in `build/tests/<case>/` and NetCDF header dumps
in `build/tests/<case>/<mode>/`. Source notebooks stay with the Python tools.
NetCDF data, run logs, diagnostic tables, plots and the contents of
`build/tests/` are ignored by Git. Rerunning a mode replaces its output.
