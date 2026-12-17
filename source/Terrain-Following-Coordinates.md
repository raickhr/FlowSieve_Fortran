# Vertical and terrain-following coordinates

A 3-D case uses one vertical index range for all fields. For example,
with a sigma coordinate called `s_rho`, set `vertdim_name = 's_rho'`
and `vertical_axis_type = 'sigma'` in `&coordinates`. Provide the
corresponding scalar or vector names in the 3-D lists.

The first configured 3-D scalar, or otherwise the first 3-D X velocity,
determines the level count. The horizontal solve is repeated at each index.
On a terrain-following grid this need not correspond to a constant physical
depth. The code does not interpolate onto depth surfaces.

Check that all components share that level count before running. A separate
`vector3DZ_zcoord_names` label does not change the allocated size of the
vertical velocity array. Remap incompatible vertical grids before using
them together. For a purely horizontal case, use `vertical_axis_type = 'none'`
with zero 3-D counts; no vertical data variable is required.
