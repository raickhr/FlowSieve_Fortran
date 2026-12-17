# Filter a scalar field

To add a surface scalar to a case, first inspect the NetCDF header with
`ncdump -h`. For example, if a file contains a 2-D variable named `t2m`
on the same horizontal grid as the winds:

1. Set `num_of_scalar2D_fields_to_read = 1` in `&fieldCounts` and
   `do_filtering = .true.` in `&operations`.
2. In `&scalar2DList` set `list_scalar2D_fieldsNames = 't2m'`.
3. Set `nfilter = 2` in `&runtime` and `list_filterLength = 50, 100` in
   `&filterLenList`. These lengths are in kilometres.
4. For a first run, leave `do_helmholtz = .true.`. Launch the
   [executable directly](Running.md) and inspect the `Lengthscale`
   coordinate in the file ending in `_filt_time001.nc`.

If you already have scalar fields, increment the count and append the new
name and any per-field fill settings in the same order. Only use `t2m` if
it is present in your file.
