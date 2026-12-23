# FlowSieve Fortran

FlowSieve Fortran is a parallel tool for analyzing ocean currents and
atmospheric winds on global or regional latitude–longitude grids. It reads
horizontal velocities from NetCDF files and uses a Helmholtz decomposition
to separate the flow into **divergence-free** and **curl-free** components.
It can also spatially filter the flow at user-selected length scales.

The solver uses MPI and PETSc and supports three grid configurations:

| Input → output | Method |
| --- | --- |
| A → A | Keep both velocity components at cell centers and use conservative centered finite differences. |
| A → C | Interpolate velocities to cell faces, save the interpolated values, and use conservative finite volumes. |
| C → C | Use conservative finite volumes directly on the supplied face velocities, without interpolation. |

See the [FlowSieve documentation](https://newcoarsegraining.readthedocs.io/en/latest/)
for build instructions, solver equations, configuration options, and examples
using analytical fields, ERA5 winds, and ROMS currents.
