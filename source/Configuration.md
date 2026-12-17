# Configuration

## Helmholtz interpolation

The two interpolation settings in `&solver` are independent. Both accept
`2` (default) or `4`. The [ERA5 example](../tests/ERA5_U10_helmholtz_decomp_test/flowsieve.in)
uses:

```fortran
&solver
    ncoarse_levels = 3
    max_iterations = 20000
    abs_tol = 1d-15
    rel_tol = 1d-8
    div_tol = 1d5
    solver_type = 'lsqr'
    regularization = 0d0
    pole_constraint_weight = 1d0
    coarse_interpolation_order = 4
    velocity_interpolation_order = 4
/
```

- **Coarse interpolation** transfers the previous level's potentials to the
  next level as the initial guess. Order 2 uses linear interpolation in each
  direction; order 4 uses four-point Lagrange interpolation. The velocity
  potential uses grid centers and the streamfunction uses corners. The padded
  streamfunction row is not physical data. The factor list must end at 1.
- **Velocity interpolation** converts collocated A-grid winds to C-grid faces
  before assembly and returns the reconstructed components to A-grid centers.
  Order 2 averages adjacent points. Order 4 uses weights
  `(-1, 9, 9, -1)/16` at equally spaced midpoints. Native C-grid winds bypass
  these conversions.

Only global grids wrap longitude. At open edges or near invalid samples the
transfers use one-sided or lower-order stencils. These fallbacks do not
impose coastline boundary conditions. The full-sphere solver and ERA5 test
do not validate a regional or land-masked solve.

With `verbose = .true.`, each level reports the initial ratio
`||A x_initial - b||₂ / ||b||₂` for nonzero right-hand sides. A smaller ratio
indicates a better fit to the assembled equations before the solve, not
necessarily fewer iterations or lower wind error. For an isolated comparison,
change only one interpolation setting at a time.
