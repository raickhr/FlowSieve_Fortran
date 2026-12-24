# Namelist reference: flowsieve.in

The executable reads Fortran namelists from **standard input**. The file
name is conventional; launch with `mpirun -n 2 "$exe" < flowsieve.in`
from the case directory. See [Run FlowSieve](Running.md) for the full setup.

Start with the closest working file:

| Case | Namelist relative to the repository root |
| --- | --- |
| Global collocated 10 m winds, native A-grid CG + GMG | `tests/ERA5_test/AtoA/flowsieve.in` |
| Global analytical winds, four grid pairs with CG + GMG | `tests/Analytical/Production/AtoA/flowsieve.in` |
| Regional ROMS RHO-point currents, native A-grid, zero extension and masked output | `tests/ROMS_test/AtoA/flowsieve.in` |
| Native MOM6 face currents | `tests/MOM6_test/CtoC/flowsieve.in` |
| Mixed scalar and vector list syntax, not a bundled regional case | `source/examples/mixed_fields/flowsieve.in` |

## How the file is read

- Use the group order below. Start each group with `&name` and end it with
  `/`. Use quoted strings, `.true.` or `.false.`, integer counts and real
  values such as `1d-8`. A `!` outside a string starts a comment.
- Fortran names are case-insensitive. **String values** such as `'C'`,
  `'global'`, `'lsqr'` and NetCDF variable names are case-sensitive.
- The first seven groups are read on every run. Counts determine the sizes of
  the next seven lists. Keep the empty groups in the supplied examples for
  unused lists; the reader skips lists whose count is zero. It always reads
  the final `&fillList`, even when filling is disabled.
- Supply every key marked **set**. These have no explicit namelist default.
  Table defaults describe the reader, not overrides in the examples.
  Supply list items in field order, separated by commas.

## 1. `&paths`

| String | Default | Meaning |
| --- | --- | --- |
| `InputPath` | set | Directory prefixed to every file in `list_filenames`. |
| `OutputPath` | set | Directory for new files and, when reusing potentials, existing decomposition files. Create it before a direct run. |

Relative paths use the process working directory. The launchers change
into the selected mode directory. All four production cases use a shared
`../INPUT/` directory, sometimes with a mode subdirectory for generated
files, and a separate `./OUTPUT/` per mode. Directory names are case-sensitive.

## 2. `&grid`

| String | Default | Meaning |
| --- | --- | --- |
| `grid_type` | `'auto'` | Input layout: `'A'` for collocated components or `'C'` for staggered faces. `'auto'` defaults to A, not dimension-based detection. |
| `domain_type` | `'regional'` | `'global'` selects periodic longitude and full-sphere pole handling. See limitations below. |
| `coordinate_units` | `'degrees'` | `'degrees'` or `'radians'` for both horizontal axes. Set this to match the numbers in the file; internal angles are radians. |
| `longitude_name`, `latitude_name` | `'longitude'`, `'latitude'` | NetCDF coordinate **variable** names for the computational grid. The first vector can override these. |
| `longitude_u_name`, `latitude_u_name` | `'longitude_u'`, `'latitude_u'` | Stored U-coordinate labels. These keys do not override the computational axes. |
| `longitude_v_name`, `latitude_v_name` | `'longitude_v'`, `'latitude_v'` | Stored V-coordinate labels, with the same limitation. |

The reader accepts 1-D axes or 2-D coordinate arrays. This does not make
the solver a general curvilinear solver. The global Helmholtz matrix assumes
a regular latitude–longitude globe, with periodic longitude and two pole
rows. Do not duplicate the seam in the center longitudes. The reader normalizes descending
latitude for the solve and restores input order for decomposition output.

**Regional and coastal limits:** use `domain_type='regional'`
and `solver_type='cg_gamg'`, `'mg'` or `'lsqr'` on a regular, nonpolar
longitude–latitude patch. Regional C input can supply a center `wet_mask`;
otherwise the reader infers wet centers from valid adjacent faces. For A input, all horizontal
velocity components, records and depths must share one wet mask. The
first X component defines it from `_FillValue`, nonfinite values and
magnitudes above `1d20`; zero speed alone is not land. See
[regional boundaries](About-this-code.md).

## 3. `&fieldCounts`

Set all five integers. Use zero for an unused field type. The same field
lists apply to every file.

| Integer | What it counts |
| --- | --- |
| `num_of_files_to_read` | Number of input files. At least one is needed to infer the grid. |
| `num_of_scalar2D_fields_to_read` | Horizontal scalar fields such as sea surface height. |
| `num_of_scalar3D_fields_to_read` | Scalar fields with vertical levels, such as temperature. |
| `num_of_vector2D_fields_to_read` | Horizontal **pairs**. One u field and one v field count as one vector. |
| `num_of_vector3D_fields_to_read` | Horizontal pairs at multiple depths, optionally accompanied by Z for decomposition. Each level is solved independently. |

## 4. `&coordinates`

| String | Default | Meaning |
| --- | --- | --- |
| `timevar_name` | set | One-dimensional time coordinate variable, e.g. `'valid_time'` or `'ocean_time'`, with `units` and `calendar` attributes. |
| `vertdim_name` | set | Name of the common vertical coordinate variable for 3-D data. For 2-D-only data use an output placeholder such as `'level'`. |
| `vertical_axis_type` | `'auto'` | Accepted labels: `'none'`, `'auto'`, `'pressure'`, `'depth'`, `'sigma'`, `'density'`. A label does not convert coordinates or regrid levels. |

The first file supplies the horizontal dimensions, time count and, for
3-D data, the common level count. The driver processes all of these records
and levels for each file. Use files with compatible dimensions. No `nx`,
`ny`, `nz`, `nt`, time bounds or level list belongs in the namelist.

For time-varying A-grid 2-D data the reader identifies the time dimension
by `timevar_name`; place it first or last in the variable. The production
C-grid reader accepts `(time, y, x)`, `(time, level, y, x)` and the analytical fixture’s `(y, x, time)` layout.
The 3-D reader uses a common vertical index for all components, not a
separate staggered vertical axis. Data variables need `units` and `long_name`.

## 5. `&operations`

| Logical | Default | Effect |
| --- | --- | --- |
| `do_land_fill` | `.true.` | Sanitize nonfinite fields and apply per-component filling before solving or filtering. |
| `do_helmholtz` | `.true.` | Solve and write potentials. False **loads** the matching decomposition from `OutputPath` instead. |
| `do_filtering` | `.true.` | Filter scalars and potentials, reconstruct filtered horizontal velocities and write filtered output. False stops after the decomposition or reload. |
| `verbose` | `.false.` | Print trace messages, stage timings and initial residual ratios for nonzero right-hand sides. |

For a first decomposition, set `do_helmholtz=.true.` and
`do_filtering=.false.`. For a later filter-only pass, use `.false.` and
`.true.` respectively, keeping the same grid, variable names, files,
time and level metadata. Turning both off still invokes the reload path.

## 6. `&solver`

Choose **one** Helmholtz path. Remove the former `discretization` namelist
entry: it is now derived output metadata, not a separate switch.

| `&grid` grid_type | `&solver` output_grid | Operation | NetCDF discretization |
| --- | --- | --- | --- |
| A | A | Centered conservative FD, no interpolation | `centered_a` |
| A | C | Interpolate once to faces, then conservative C-grid solve | `a_to_c` |
| C | C | Conservative solve on the input faces | `native_c` |
| C | A | Solve on native faces, then convert the result to centers | `c_to_a` |

Each run writes one output grid. See the
[operator equations](About-this-code.md#helmholtz-solvers-and-differentiation-operators).

| Variable | Type / default | Meaning |
| --- | --- | --- |
| `ncoarse_levels` | integer, set | Number of levels **including** the original grid. Use at least one for a solve. |
| `max_iterations` | integer, set | Maximum outer CG iterations for MG, or PETSc iterations per level for nested solves. |
| `abs_tol` | real, set | Absolute convergence tolerance passed to PETSc. |
| `rel_tol` | real, set | Relative solver tolerance. It is not the relative reconstruction error of the wind. |
| `div_tol` | real, set | Read for compatibility. The current solve sets PETSc's residual-growth threshold to `1d8` instead. This is unrelated to physical divergence. |
| `output_grid` | string, `'auto'` | Defaults to input. Only A → A uses the centered operator; all other pairs solve on C faces. |
| `solver_type` | string, `'mg'` | `'lsqr'` solves a row-scaled rectangular problem. `'cg_gamg'` solves normal equations using CG with GAMG preconditioning. `'mg'` uses CG with geometric V-cycles on the normal equations of the LSQR operator. |
| `regularization` | real, `0d0` | Zero disables the penalty. Positive λ adds a diagonal shift λ to the CG normal matrix, or rows scaled by √λ with zero targets for LSQR. |
| `pole_constraint_weight` | real, `1d0` | Positive weight for the two global C-grid gauge rows; polar potential equality is exact. |
| `coarse_interpolation_order` | integer, `2` | Nested initial guesses only (MG uses bilinear corrections): `2` for linear or `4` for four-point Lagrange interpolation along each axis. |
| `velocity_interpolation_order` | integer, `2` | Only for A → C: centered Lagrange midpoints of order `2`, `4`, `6` or `8`. Drops by two orders at a time near open edges or missing samples. Both native methods bypass it. |

Omitting `solver_type` selects CG with geometric multigrid (`'mg'`), which
requires at least two levels. For a single level, explicitly select
`'lsqr'` or `'cg_gamg'`. The production examples use `rel_tol=1d-12` and
`regularization=0d0`. The analytical launcher supports all four grid pairs. ERA5 and ROMS omit C → A; MOM6 omits A → C. To compare solvers,
change only `solver_type`, keep the same hierarchy and inspect the physical
diagnostics as well as PETSc convergence. All linear solvers use the same physical row weights. For the numerical details see [Program workflow](About-this-code.md).

## 7. `&runtime`

| Integer | Default | Meaning |
| --- | --- | --- |
| `nfilter` | set | Number of spatial filter lengths, not a number of solver levels. The decomposition-only examples use one placeholder length. |
| `num_iti_laplace_smooth` | set | Number of relaxation sweeps for harmonic filling. Not the PETSc iteration limit. |

## 8–10. `&fileList`, `&scalar2DList` and `&scalar3DList`

| Group | String array | Entries |
| --- | --- | --- |
| `&fileList` | `list_filenames` | One input filename per file in processing order, relative to `InputPath`. Use `.nc` names; output naming replaces the last three characters. |
| `&scalar2DList` | `list_scalar2D_fieldsNames` | One NetCDF name per 2-D scalar. |
| `&scalar3DList` | `list_scalar3D_fieldsNames` | One NetCDF name per 3-D scalar. |

For two files use, for example, `num_of_files_to_read=2` in `&fieldCounts`
and `list_filenames='day01.nc', 'day02.nc'` in `&fileList`.

## 11–12. `&vector2DList` and `&vector3DList`

Each entry below is a **string array**. Supply one field name per vector
in the corresponding count. Match components by position, not by sorting
the arrays independently. Coordinate arrays default to empty strings.

| Group / component | Field names | Longitude, latitude and vertical coordinate names |
| --- | --- | --- |
| `&vector2DList` X (u) | `list_vector2DX_fieldsNames` | `vector2DX_xcoord_names`, `vector2DX_ycoord_names`, `vector2DX_zcoord_names` |
| `&vector2DList` Y (v) | `list_vector2DY_fieldsNames` | `vector2DY_xcoord_names`, `vector2DY_ycoord_names`, `vector2DY_zcoord_names` |
| `&vector3DList` X (u) | `list_vector3DX_fieldsNames` | `vector3DX_xcoord_names`, `vector3DX_ycoord_names`, `vector3DX_zcoord_names` |
| `&vector3DList` Y (v) | `list_vector3DY_fieldsNames` | `vector3DY_xcoord_names`, `vector3DY_ycoord_names`, `vector3DY_zcoord_names` |
| `&vector3DList` Z (vertical) | `list_vector3DZ_fieldsNames` | `vector3DZ_xcoord_names`, `vector3DZ_ycoord_names`, `vector3DZ_zcoord_names` |

**Coordinate precedence:** the first 2-D vector, or the first 3-D vector
if there is no 2-D vector, can override `&grid`. For A grids the reader
uses the X component's x and y names. For C grids it uses the Y component's
x name and the X component's y name. A blank entry retains the original
grid name. Other component metadata does not create independent grids.
Leave z names blank for 2-D data. For a horizontal decomposition with
`do_filtering=.false.`, set `list_vector3DZ_fieldsNames=''` if the file
does not contain vertical velocity. Keep the X and Y vertical coordinate.

## 13. `&coarseFactorList`

`list_coarse_factor_levels` is an array of `ncoarse_levels` positive
integers in solve order. Each factor is relative to the **original**
resolution, not the preceding level. End with `1`. For ERA5, `4, 2, 1`
gives 360 × 181, 720 × 361 and 1440 × 721. For `mg`, select at least two strictly
decreasing factors ending in 1. Each successive coarsening must shrink
both dimensions and leave at least two points per axis. The ROMS case
uses `8, 4, 2, 1`. For a single-level LSQR or CG/GAMG solve set
`ncoarse_levels=1` and `list_coarse_factor_levels=1`.

## 14. `&filterLenList`

`list_filterLength` holds `nfilter` positive real lengths in **kilometres**.
Each is a full filter length, not a radius. For example, set `nfilter=3`
and `list_filterLength=50, 100, 250` for three scales. This list does not
change the Helmholtz grid hierarchy.

## 15. `&fillList`

Use one string method and one real value per corresponding field or
component. Defaults are `'harmonic'` and `0d0`. Use an empty group if all
defaults are suitable.

| Array applies to | Method | Value in field units |
| --- | --- | --- |
| Scalar 2-D | `scalar2D_fill_method` | `scalar2D_fill_value` |
| Scalar 3-D | `scalar3D_fill_method` | `scalar3D_fill_value` |
| Vector 2-D X | `vector2DX_fill_method` | `vector2DX_fill_value` |
| Vector 2-D Y | `vector2DY_fill_method` | `vector2DY_fill_value` |
| Vector 3-D X | `vector3DX_fill_method` | `vector3DX_fill_value` |
| Vector 3-D Y | `vector3DY_fill_method` | `vector3DY_fill_value` |
| Vector 3-D Z | `vector3DZ_fill_method` | `vector3DZ_fill_value` |

- `'harmonic'` or `'laplacian'`: initialize land to the component's fill value.
  Perform `num_iti_laplace_smooth` simultaneous averaging sweeps with wet
  values fixed. Only in-domain neighbors count at regional edges.
- `'nearest'`: propagate known neighbor values into masked points.
- `'constant'` or `'value'`: assign the configured value, e.g. `0d0`.
- `'zero'`: force zero regardless of the configured value.

The reader replaces magnitudes above `1d20` with zero. When filling is
enabled, nonfinite values are also zeroed before applying the mask rules.
The regional A-grid decomposition derives its mask before this replacement.
Enabling filling includes land in the velocity equations and, for
A → C, in the interpolation stencils. It does not establish a no-flow boundary condition. Output
land points use the NetCDF missing value, not the interpolation value.

## Complete ERA5 example

The example below is included directly from the production test so the
documented settings follow the executable input.

```{literalinclude} ../tests/ERA5_test/AtoA/flowsieve.in
:language: fortran
```
