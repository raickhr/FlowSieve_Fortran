# Filter horizontal velocity

The horizontal velocity components are reconstructed from the filtered
potentials. Keep X and Y components paired by position in the vector
lists. Changing a filter length does not require changing the solver grid
or the interpolation orders.

## Reuse a saved decomposition

For collocated winds, first run the decomposition with filtering off. Keep
the output file in `OutputPath`. To repeat only the filtering stage, edit
the existing groups of the [namelist](Configuration.md):

- In `&operations` set `do_helmholtz = .false.` and `do_filtering = .true.`.
- In `&runtime` set `nfilter = 2`.
- In `&filterLenList` set `list_filterLength = 100, 200`.

Run from the same case directory with matching input and potential files.
The program checks the time values, units, calendar and vertical levels
when reading the saved decomposition. It writes the new filtered result to
the file ending in `_filt_time001.nc`. Save a copy before repeating a run
with different scales.
