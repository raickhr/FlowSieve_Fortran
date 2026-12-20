# Program workflow

FlowSieve uses one MPI job for the full calculation. Rank zero handles
NetCDF I/O. PETSc distributes a single Helmholtz problem across ranks;
the spatial filter uses a separate subdivision into latitude bands.

## From input to output

```text
Initialize PETSc and MPI
  Read namelists on rank zero → broadcast settings
  Infer dimensions from the first file → share grid and allocate fields
  Prepare solver levels and/or filter bands once
  For each file and time record:
    Read selected fields → broadcast → optional land fill
    ├─ do_helmholtz = true: solve → reconstruct → write decomposition
    └─ otherwise: read the saved decomposition from OutputPath
    If do_filtering:
      Broadcast potentials → filter assigned bands → gather on rank zero
      Reconstruct horizontal winds → write filtered output
  Release arrays and solver objects → finalize PETSc and MPI
```

The two stages called “coarse” serve different purposes. A **solver level**
provides a correction or a starting guess. A **filter length**
specifies a physical averaging scale in kilometres. The decomposition-only
global examples use three solver levels, while ROMS uses four levels.

## One Helmholtz solve

### Geometric multigrid (`solver_type='mg'`)

Only the native grid gets velocity data. CG solves the normal equations
with one PETSc multiplicative V-cycle per preconditioner application.
For each cycle, Chebyshev smoothing with a Jacobi preconditioner reduces
short-scale error. The solver restricts the remaining residual with
`Pᵀ`, computes a correction on the next coarser operator `Pᵀ H P`,
adds the interpolated correction and smooths again. Here `H` is the
current normal operator and `P` uses separate bilinear stencils for
the two potential grids. Native A uses collocated coordinates for both. The coarsest solve applies one GAMG cycle;
its 0.02 graph threshold excludes weak links from aggregation only.
The hierarchy is reused across velocity pairs and depths.

On a regional interpolated C grid without regularization, both CG solvers fix one reference φ
per connected active patch and pin unused unknowns to zero. Compare
velocities or remove the constant offset per patch before comparing φ.
With positive regularization the diagonal shift already fixes those modes.
Verbose output reports the explicitly recomputed relative normal residual,
not the reconstruction error. The first solve includes PETSc hierarchy setup.

### Nested iteration (`lsqr` or `cg_gamg`)

For each horizontal vector and each depth, `solveByMultiGrid` follows
the configured factors, normally `4, 2, 1`:

1. **Restrict winds.** Rank zero forms area-weighted blocks directly from
   the original field at each factor. For pole-inclusive A grids with an
   integral number of coarse latitude intervals, the poles stay on the poles.
2. **Build the right-hand side.** Use native A or C values directly, or transfer
   A-grid winds to faces. Only global longitude wraps. Order 2 averages
   neighbors. Orders 4, 6 and 8 use centered Lagrange polynomials. At
   an edge or missing sample, reduce the order by two until the stencil fits.
3. **Initialize.** Start from zero at the coarsest level. At finer levels,
   interpolate the preceding solution, using the actual center and corner
   coordinates. Order 2 is linear along each axis; order 4 uses four-point
   Lagrange interpolation. The global seed restores the pole and reference
   constraints. This is an initial guess, not an additive correction.
4. **Solve collectively.** Each rank stores a share of the PETSc matrix and
   vectors. Matrix rows and solution entries need not correspond to the
   same geographic patch. Ranks exchange information at each iteration.
   Matrices and solver objects are reused for subsequent winds and depths.
5. **Gather and reconstruct.** Gather the potentials to rank zero. Only
   factor 1 is copied to the output grid. For native A evaluate the same
   collocated derivatives. Otherwise compute face velocities using
   the same spherical metrics as the matrix, then transfer them back to
   centers for A-grid output.

More ranks can change the cost of an iteration, but do not guarantee fewer
iterations. The reported starting ratio `||A x_initial - b||₂ / ||b||₂`
measures the fit before solving. Compare the [physical diagnostics](Running.md)
separately.

## Native A-grid equations

Set `discretization='native_a'` to fit both components where they are sampled.
No velocity interpolation or post-solve residual reassignment is used on
interior points. On a regular longitude–latitude mesh with physical
spacings Δx = R cos(latitude) Δlongitude and Δy = R Δlatitude, the components are:

- Potential: (−D⁺x φ / Δx, −D⁺y φ / Δy).
- Rotational: (D⁻y ψ / Δy, −D⁻x ψ / Δx).

D⁺ uses weights (−2, −3, 6, −1)/6 at offsets −1 through 2. D⁻ is its
negative reflection. This third-order pair responds to alternating samples
that a centered first derivative misses. At open stencil ends it reduces
to a first difference. The compatible divergence uses D⁻ on (Δy u, Δx v);
the compatible curl uses D⁺ on (Δy v, −Δx u). Sum the respective differences
and divide by Δx Δy. Mixed differences commute on complete interior stencils.
This cancellation is a consistency check, not a claim that either recovered
component is the unique physical wind.

Global longitude wraps. The existing φ pole constraints and two reference
equations remain. The southernmost v equation uses a half-cell cap width;
ψ has no northern pole row. Output retains the input convention for u at
both poles and v at the north pole; neither pole enters reconstruction norms.

For the experimental regional variant the rectangular domain must be fully
active. Fill land before the solve; the output mask is still applied. Both
potentials use the entire grid, with zero exterior φ on east/north and
zero exterior ψ on west/south. These mixed boundary conditions select a
particular split and are **not** a no-normal-flow condition at the coast.
Use the interpolated C option for the previous regional boundary convention.

## Global C-grid equations

The following describes the active `set_mat_cgrid` operator, not the
older cell-centered routines in the same module. The sign convention for
metric-aware differences `Dx` and `Dy` is:

```text
u = -Dx(phi) + Dy(psi)
v = -Dy(phi) - Dx(psi)
```

The curl-free component is the negative gradient of φ. The divergence-free
component comes from ψ. Longitude spacing in metres is proportional to the
cosine of the evaluation latitude; the v-face metric uses the midpoint
between latitude rows.

| Quantity | Location | Number in a periodic global solve |
| --- | --- | --- |
| φ | Centers | `nx × ny` |
| ψ | Corners, offset by half a cell along both axes | `nx × (ny − 1)` |
| u equations | East faces, excluding the pole rows | `nx × (ny − 2)` |
| v equations | Faces between latitude rows | `nx × (ny − 1)` |
| Pole equations | Differences of adjacent φ values at each pole | `2 × nx` |
| Gauge equations | Fix the first value of each potential | `2` |

The final longitude face connects to the first column. The last ψ row in
the internal rectangular field buffer is padding, not a physical sample.
The pole constraints make φ independent of longitude at each pole. At the
singular A-grid pole rows the output keeps the input wind in the curl-free
component and sets the divergence-free component to zero. Adjacent rows
are reconstructed normally.

### Solver choices

All three solvers use the same potential locations. Set `solver_type` in
the [namelist](Configuration.md) to select the method.

- **CG with geometric multigrid** (`mg`, default) uses the same global row
  weights as LSQR and forms the normal equations. The configured factors
  define the V-cycle, with one GAMG application at the coarsest level.
- **LSQR** (`lsqr`) works directly on the rectangular system with normalized
  velocity rows and corresponding right-hand sides. It does not form
  the normal matrix. A positive regularization λ appends √λ times the
  identity with zero targets.
- **CG/GAMG** (`cg_gamg`) forms the normal system
  `(AᵀA + λI)x = Aᵀb` and applies conjugate gradients with PETSc's
  algebraic multigrid preconditioner. It does not apply LSQR's row
  normalization. GAMG's internal levels are distinct from the configured
  grid factors.

Both CG paths use an unpreconditioned residual norm and a GAMG aggregation
threshold of 0.02. For geometric MG that threshold applies only to the
coarsest solve.

## Regional A-grid equations with interpolated C faces

This is the alternative `interpolated_c` layout, not the native ROMS
example. There are no pole or seam equations. With `do_land_fill=.true.`, every RHO point participates: first
extend the input, then restrict and interpolate, solve on the full rectangle
and interpolate back to centers. Land values count throughout the selected stencil. Only the rectangle's exterior has
zero streamfunction. Zero input velocity on land does **not** constrain
the two decomposed components individually to be zero there.

With `do_land_fill=.false.`, only faces joining two wet centers participate.
Corners touching land have zero streamfunction, and interpolation falls
back to available wet neighbors. This alternative does not fit independent
circulations around islands. The two conventions define different regional
decompositions, even when their reconstructed velocities are similar.

Both modes retain the original `wet_mask` (1 for water). The writers mask
copies of the data, not the arrays used for subsequent filtering.

## Source map

All files below are in `src/`. Start with the driver and follow the names
in the right column when tracing a case.

| Responsibility | Files | Entry points or data |
| --- | --- | --- |
| Program and parallel lifetime | `main.F90`, `mpiwrapper.F90` | `startMPI`, file/time loops, `stopMPI` |
| Input settings and limits | `configurationMod.F90`, `input_data_info.F90` | `new_configuration`, `broadcast_config`, `init_inputDataInfo` |
| Grid and field storage | `gridModule.F90`, `fields.F90` | Grid metrics, field allocation, broadcasts and gathering |
| File I/O | `read_write.F90`, `netcdf_io.F90`, `ncdf_wrapper.F90` | `infer_input_dimensions`, `get_grid_nc`, `read_fields`, NetCDF readers, writers and errors |
| Preprocessing | `preprocess.F90` | `laplaceSmoothLand` dispatches to `fill2d` for each slice |
| Solver hierarchy | `multiGridHelmHoltz.F90` | `init_helmholtz`, `solveByMultiGrid`, `helmholtzDecompAllVecFields` |
| Geometric V-cycle | `helmHoltzDecomp.F90` | `configure_mg`, `build_transfer`, `configure_gamg`, `anchor_regional` |
| Nested and velocity transfers | `coarsening.F90`, `interpolation.F90` | `coarsenField`, `prolong_potentials`, `midpoints` |
| PETSc systems | `helmHoltzDecomp.F90` | `set_mat_cgrid`, `set_rhs_cgrid`, `set_lhs_cgrid`, `solve_system`, `get_lhsOnZero_cgrid` |
| Reconstruction | `operators.F90` | `getPolTorVelFD` differentiates the potentials at faces |
| Spatial filtering | `filterparallel.F90` | `dividework`, `filter_allvars`, `get_kernel` |
| Precision and units | `kinds.F90`, `constants.F90` | Numeric kinds, radius and physical constants |
