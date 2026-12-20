# Spatial coarse-graining

Spatial coarse-graining produces a field on the original grid for each
requested length scale. It does not change the output resolution. Enable
it with `do_filtering=.true.` in the [namelist](Configuration.md).

## What a filter length means

For a length of 100 km, the filter has a nominal radius of 50 km. At each
output point, `get_kernel` calculates the great-circle distance to neighboring
cells. The weight is the cell area times a smooth transition centered at
half the length. The transition uses a 10 km scale, and distances beyond
1.1 times the nominal radius receive zero weight. The remaining weights
are normalized to sum to one.

A process owns complete rows of longitude for a band of latitudes. It has
access to the input fields beyond its assigned band, so neighboring ranks
do not create artificial edges in the filter window. The window is clipped
at the array boundaries; do not assume the Helmholtz solver's periodic
longitude treatment also applies to the filter.

## Which fields are filtered?

- [Scalars](Filtering-Scalar.md) and vertical velocity are averaged directly.
- For [horizontal vectors](Filtering-Vector.md), the filter acts on both
  potentials before velocity reconstruction.
- With [vertical coordinates](Terrain-Following-Coordinates.md), filtering
  is horizontal at each level index. There is no vertical convolution.

## Scientific background

- Aluie, Hussein. _["Convolutions on the Sphere: Commutation with Differential Operators"](https://doi.org/10.1007/s13137-019-0133-6)_, GEM - International Journal on Geomathematics, **10**(1), 2019.
- Storer, Benjamin A., and Hussein Aluie. _["FlowSieve: A coarse-graining utility for geophysical flows on the sphere"](https://doi.org/10.21105/joss.04277)_, Journal of Open Source Software, **8**(84), 2023.
