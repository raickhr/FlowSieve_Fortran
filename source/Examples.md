# ERA5 winds and GLORYS currents

These two tests ask the same question on different grids: does adding the
curl-free and divergence-free velocities recover the velocity supplied to
the solver? ERA5 compares velocities at cell centers. GLORYS compares
velocities on cell faces, before any interpolation back to centers.

In the velocity maps, read each row from left to right: input, reconstruction,
then error. The error panels have their own color bars. A strong color there
can represent a difference of less than a trillionth of a meter per second.
Select a figure to enlarge it.

## ERA5: 10 m winds at cell centers

The A → A test uses the original eastward and northward winds on a
1,440 × 721 grid. The area-weighted RMS reconstruction errors were
4.59 × 10⁻¹² m/s eastward and 4.50 × 10⁻¹² m/s northward.

```{image} figures/ERA5_AtoA_velocity_reconstruction.jpg
:alt: ERA5 eastward and northward winds, reconstructed winds and errors
:width: 100%
```

The left column shows the original divergence and curl. The right column
tests the split with the same conservative centered differences used by
the solver. The RMS divergence of the divergence-free wind was
4.37 × 10⁻¹⁹ s⁻¹. The RMS curl of the curl-free wind was 5.14 × 10⁻¹⁹ s⁻¹.

```{image} figures/ERA5_AtoA_decomposed_field_diagnostics.jpg
:alt: ERA5 centered divergence and curl alongside their residuals
:width: 100%
```

## GLORYS: ocean currents on staggered faces

The A → C test interpolates the zero-extended surface currents onto faces.
Gray marks locations excluded from the diagnostics, including faces with
a dry neighbor. The RMS errors against the interpolated velocities were
4.30 × 10⁻¹³ m/s eastward and 5.75 × 10⁻¹³ m/s northward. These errors
measure reconstruction, not the accuracy of the interpolation.

```{image} figures/GLORYS_AtoC_velocity_reconstruction.jpg
:alt: GLORYS surface currents on wet faces, reconstructed currents and errors
:width: 100%
```

Here the matched check uses finite-volume fluxes and circulation.
The RMS divergence of the divergence-free current was 1.04 × 10⁻¹⁹ s⁻¹
and the RMS curl of the curl-free current was 7.88 × 10⁻²² s⁻¹.
These values test discrete consistency, not whether zero extension
models a particular coastline.

```{image} figures/GLORYS_AtoC_decomposed_field_diagnostics.jpg
:alt: GLORYS finite-volume divergence and curl alongside their residuals
:width: 100%
```

## Reproduce the figures

After [preparing the runtime and inputs](Running.md), run the two modes
from the repository root:

```bash
MPI_NPROCS=18 tests/ERA5_test/run_scripts/run_test.sh --a-to-a
MPI_NPROCS=18 tests/GLORYS_test/run_scripts/run_test.sh --a-to-c
```

The original PNGs are in `tests/ERA5_test/AtoA/OUTPUT/plots/` and
`tests/GLORYS_test/AtoC/OUTPUT/plots/`. This page uses smaller copies for
the web. The numbers above are from the illustrated records, not pass/fail
thresholds. See [Reading the figures](Running.md#reading-the-figures) for
plot scales and [the run guide](Running.md#interpret-the-diagnostics) for
the other derivative checks.
