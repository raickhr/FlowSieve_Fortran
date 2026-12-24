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
global examples use three solver levels, while ROMS and MOM6 use four.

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

On a regional C-grid solve without regularization, both CG solvers fix one reference φ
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
   factor 1 is used for output. Evaluate the same velocity rows as the
   solver, at centers for A → A or at faces otherwise. For C → A, average
   the reconstructed components to centers before writing.

More ranks can change the cost of an iteration, but do not guarantee fewer
iterations. The reported starting ratio `||A x_initial - b||₂ / ||b||₂`
measures the fit before solving. Compare the [physical diagnostics](Running.md)
separately.

## Helmholtz solvers and differentiation operators

Select the input layout with **grid_type** in **&grid** and the output layout
with **output_grid** in **&solver**. There are four paths:

| Input → output | Velocity data fitted | Saved velocity and diagnostic locations |
| --- | --- | --- |
| A → A | Original eastward and northward samples | Both components, divergence and curl at centers |
| A → C | Interpolated eastward U and northward V face samples | Velocities on faces, divergence at centers, curl at corners |
| C → C | Original staggered U and V samples | Same as A → C, without interpolation |
| C → A | Original staggered U and V samples | Reconstructed velocities averaged to centers |

Only A → A uses centered differences. The other three paths fit face
velocities with the staggered operator. The linear solver only
changes how the weighted fit is computed. For each horizontal slice, let
{math}`x=(\phi,\psi)^T` denote the velocity potential and streamfunction, {math}`b`
the target velocities and {math}`B` the velocity reconstruction below. The signs
are **minus** the gradient of {math}`\phi` and the clockwise rotated gradient of
{math}`\psi`. Let {math}`M=W^{1/2}B` and {math}`r=W^{1/2}b` with any zero-target reference
rows appended. The least-squares objective and normal equations are

```{math}
\min_x \|Mx-r\|_2^2+\alpha\|x\|_2^2,\qquad
(M^TM+\alpha I)x=M^Tr.
```

LSQR works on the rectangular matrix (adding {math}`\sqrt{\alpha}I` penalty rows
when requested). CG with GAMG or geometric multigrid works on the normal
equations. These are **velocity fits**, not separate Poisson solves with
precomputed divergence and curl as input. The metric is built into the
discrete operators. The normal residual measures convergence, not the
velocity error or the two diagnostic identities.

### A → A: conservative centered differences

Use longitude {math}`\lambda`, latitude {math}`\theta` in radians, {math}`c_j=\cos\theta_j`
and {math}`R=6\,370\,000` m. On a regular grid define

```{math}
D_\lambda f_{ij}=\frac{f_{i+1,j}-f_{i-1,j}}{2\Delta\lambda},\qquad
D_\theta f_{ij}=\frac{f_{i,j+1}-f_{i,j-1}}{2\Delta\theta}.
```

With {math}`X=D_\lambda/(R c_j)` and {math}`Y=D_\theta/R`, the two velocity rows and
their weights are

```{math}
B_A x =
\begin{bmatrix}-X&Y\\-Y&-X\end{bmatrix}
\begin{bmatrix}\phi\\\psi\end{bmatrix},
\qquad W_u=W_v=R^2 c_j\,\Delta\lambda\,\Delta\theta .
```

The diagnostic uses the same symmetric interior stencil. Keep the metric
**inside** the latitude difference; do not expand the product:

```{math}
\operatorname{div}_A(u,v)=
\frac{D_\lambda u+D_\theta(cv)}{R c_j},\qquad
\operatorname{curl}_A(u,v)=
\frac{D_\lambda v-D_\theta(cu)}{R c_j}.
```

For the rotational velocity {math}`(Y\psi,-X\psi)` the divergence numerator
reduces to {math}`(D_\lambda D_\theta-D_\theta D_\lambda)\psi/R`. For the
potential velocity {math}`(-X\phi,-Y\phi)` the curl has the opposite commutator
on {math}`\phi`. Both vanish on complete interior stencils because the mixed
differences commute. This tests discrete consistency, not uniqueness:
the interior stencil cannot detect a strictly alternating pattern.

At open west/south boundaries the ghost values are the nearest {math}`\phi`
and its counterpart {math}`-\psi`; east/north use {math}`-\phi` and {math}`\psi`.
Geometric multigrid coarsens even and odd indices separately because the
normal operator connects points two indices apart. Masked A → A data need
land filling. Diagnostics exclude land, its incomplete stencils and the
outermost regional row/column on each side. Global longitude wraps. At
the two singular poles the solver pins unused potential slots to zero,
copies the wind into the potential component for output only, and closes
the latitude stencil at the first and last nonpolar rows. Global A-grid
derivatives omit the poles and their immediate neighbors.

### A → C, C → C and C → A: flux and circulation

For A → C the default interpolation first forms

```{math}
U_{i+1/2,j}=\tfrac12(u_{i,j}+u_{i+1,j}),\qquad
V_{i,j+1/2}=\tfrac12(v_{i,j}+v_{i,j+1}).
```

Higher-order midpoint interpolation is optional. The same transfer routine
supplies the matrix RHS and the saved **input_** velocities. For C input
this routine copies the supplied face values. Only C → A averages the
reconstructed face velocities back to centers.

Place {math}`\phi` at centers and {math}`\psi` at corners. Let {math}`d` be the distance
between neighboring centers and {math}`L` the tangential length of their shared
face. Subscripts on potential differences below refer to the points
immediately adjacent to that face. The reconstruction is

```{math}
U=-\frac{\phi_E-\phi_W}{d_U}+\frac{\psi_N-\psi_S}{L_U},
\qquad
V=-\frac{\phi_N-\phi_S}{d_V}-\frac{\psi_E-\psi_W}{L_V}.
```

For a regular patch {math}`d_U=R c_j\Delta\lambda`, {math}`L_U=R\Delta\theta`,
{math}`d_V=R\Delta\theta` and {math}`L_V=R\cos(\theta_{j+1/2})\Delta\lambda`.
Latitude spans use actual neighboring coordinates. Each face row and its
target are scaled by {math}`\sqrt{dL}`, so the transpose sums normal fluxes
with weight {math}`L` and oriented circulations with weight {math}`d`.

For a center cell of area {math}`A` and a corner dual cell of area {math}`A^*`, use
the **stored faces directly**. With E, W, N and S now denoting the edges
of the corresponding integration cell,

```{math}
\operatorname{div}_C =
\frac{U_E L_E-U_W L_W+V_N L_N-V_S L_S}{A},
\qquad
\operatorname{curl}_C =
\frac{V_E d_E-V_W d_W-U_N d_N+U_S d_S}{A^*}.
```

Each area is {math}`R^2\Delta\lambda(\sin\theta_N-\sin\theta_S)` using that
cell's latitude bounds. Oriented potential differences telescope around
a complete loop. The two cross-component diagnostics therefore cancel
to roundoff even if the reconstruction is imperfect. This cancellation
applies to the native face operators, not necessarily to centered derivatives
after C → A averaging. Use C → C to check the original face fluxes.

C-grid **files** use the MOM6 layout in Fortran order: U has
{math}`(n_x+1,n_y)`, V has {math}`(n_x,n_y+1)`, and ψ has
{math}`(n_x+1,n_y+1)`. Exterior faces without a solved value are masked.
On the globe the first and last U and ψ columns represent the same seam;
the exterior V rows lie at the poles. The solver and diagnostics use each
physical face once. Regional **computational** U and V dimensions are
{math}`(n_x-1,n_y)` and {math}`(n_x,n_y-1)`; global U retains {math}`n_x`
distinct columns. A wet face needs two wet neighbors, a wet corner four.
Outside the active rectangle or at inactive corners the streamfunction
is zero. When land is filled, the solve includes the extension but the
output restores the original mask. Global U and corner grids retain the
periodic seam face; U at the poles is excluded from the fit. All longitudes
share one {math}`\phi` at each pole. Reference rows fix the potential offsets.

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
| PETSc systems | `helmHoltzDecomp.F90` | `set_mat`, `set_rhs`, `set_lhs`, `solve_system`, `get_lhsOnZero` |
| Reconstruction | `operators.F90` | `getPolTorVelFD` differentiates the potentials at centers or faces |
| Spatial filtering | `filterparallel.F90` | `dividework`, `filter_allvars`, `get_kernel` |
| Precision and units | `kinds.F90`, `constants.F90` | Numeric kinds, radius and physical constants |
