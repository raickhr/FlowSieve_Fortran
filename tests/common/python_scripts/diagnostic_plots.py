"""Shared Helmholtz maps. All callers pass degrees and (latitude, longitude) arrays."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class MapLimits:
    """Positive half-ranges for signed maps; pairs are ordered as in the figures."""
    velocity: tuple       # u, v (m/s)
    error: tuple          # u, v reconstruction error (m/s)
    derivatives: tuple    # input divergence, curl (s^-1)
    residuals: tuple      # div of divFree, curl of curlFree (s^-1)


# Retained as reference values for notebook prose and external callers. The
# generated maps below now derive their ranges from the 2nd/98th percentiles.
ERA5_LIMITS = {
    grid: MapLimits(velocity=(15., 15.), error=(4e-11, 4e-11),
                    derivatives=(7.5e-5, 7.5e-5), residuals=(1.2e-18, curl))
    for grid, curl in (("A", 1.6e-18), ("C", 7e-20))
}
ROMS_LIMITS = {
    "barotropic": {
        grid: MapLimits(velocity=(0.16, 0.14), derivatives=(1e-6, 8e-6),
                        error=error, residuals=residuals)
        for grid, error, residuals in (
            ("A", (1.6e-13, 1.6e-13), (1.2e-20, 7e-21)),
            ("C", (6e-13, 3e-13), (5e-20, 4e-22)),
        )
    },
    "sigma": {
        grid: MapLimits(velocity=(0.9, 0.65), derivatives=(9e-6, 1.5e-5),
                        error=error, residuals=residuals)
        for grid, error, residuals in (
            ("A", (4.5e-13, 4.5e-13), (5e-19, 2e-19)),
            ("C", (1e-11, 5e-12), (1e-19, 6e-21)),
        )
    },
}

# Legacy MOM6 reference values; generated maps use _percentile_limit instead.
MOM6_LIMITS = MapLimits(
    velocity=(2.25, 2.85),
    error=(1.0e-12, 1.0e-12),
    derivatives=(1.5e-3, 1.0e-3),
    residuals=(3.0e-16, 8.0e-19),
)


def _auto_limit(field, percentile):
    """Round a finite magnitude up to a readable tick range for generated cases."""
    magnitude = np.abs(field[np.isfinite(field)])
    if not magnitude.size:
        raise ValueError("No finite samples to plot")
    value = np.percentile(magnitude, percentile) or magnitude.max() or 1e-30
    decade = 10.0 ** np.floor(np.log10(value))
    return next(m * decade for m in (1, 2, 3, 5, 8, 10) if m * decade >= value)


def _percentile_limit(*fields):
    """Return a symmetric half-range from the 2nd and 98th percentiles.

    Percentiles are taken from signed values, not absolute values, so the zero
    crossing remains meaningful. The larger absolute endpoint makes the color
    scale symmetric around zero.
    """
    values = np.concatenate([
        np.asarray(field)[np.isfinite(field)].ravel() for field in fields
        if np.isfinite(field).any()
    ])
    if not values.size:
        raise ValueError("No finite samples to plot")
    p2, p98 = np.percentile(values, (2.0, 98.0))
    return max(abs(float(p2)), abs(float(p98)), 1.0e-30)


def case_heading(title, dataset):
    """Identify both the reference velocity and the differentiation grid."""
    mode = f"{dataset.input_grid} → {dataset.output_grid}"
    method = {"centered_a": "centered FD", "a_to_c": "interpolated faces · finite volume",
              "c_to_a": "interpolated centers · centered FD",
              "native_c": "input faces · finite volume"}[dataset.discretization]
    return f"{title} · {mode} · {method}"


def _maps(path, heading, panels, columns, units):
    """Use identical axes and signed scales for each comparable pair of maps."""
    import cmocean
    import matplotlib.pyplot as plt
    from matplotlib.ticker import ScalarFormatter

    rows = len(panels) // columns
    # Scale the export with the largest grid, capped to bound raster memory.
    grid_size = max(field.size for _, _, _, field, _ in panels)
    dpi = 600 if grid_size > 4_000_000 else 450 if grid_size > 1_000_000 else 300
    width = 6.6 if columns > 1 else 11
    fig, axes = plt.subplots(rows, columns, figsize=(columns * width, rows * 4.1),
                             layout="constrained", squeeze=False)
    fig.suptitle(heading, fontsize=15)
    cmap = cmocean.cm.balance.copy()
    cmap.set_bad("#dedede")
    for ax, (label, x, y, field, limit) in zip(axes.flat, panels):
        limit = limit or 1e-30
        # Avoid allocating millions of quadrilaterals per panel on large
        # regular grids. Keep the same half-cell boundaries as pcolormesh.
        if field.size > 4_000_000 and all(
            len(axis) > 1 and np.allclose(np.diff(axis), axis[1] - axis[0]) for axis in (x, y)
        ):
            dx, dy = x[1] - x[0], y[1] - y[0]
            extent = (x[0] - dx/2, x[-1] + dx/2, y[0] - dy/2, y[-1] + dy/2)
            image = ax.imshow(field, extent=extent, origin="lower", aspect="auto",
                              interpolation="hanning", interpolation_stage="rgba",
                              cmap=cmap, vmin=-limit, vmax=limit)
        else:
            image = ax.pcolormesh(x, y, field, shading="auto", cmap=cmap,
                                  vmin=-limit, vmax=limit)
        ax.set(title=label, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
        fmt = ScalarFormatter(useMathText=True)
        fmt.set_powerlimits((-2, 3))
        fig.colorbar(image, ax=ax, label=units, format=fmt, extend="both",
                     ticks=np.linspace(-limit, limit, 5))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi)
    plt.close(fig)


def _summary(name, field, rms):
    return f"{name}\nRMS {rms:.3e}  ·  max |value| {np.nanmax(np.abs(field)):.3e}"


def velocity_maps(path, heading, components, *, limits=None):
    """Pair input and reconstruction using symmetric 2nd--98th percentile ranges.

    ``limits`` remains accepted for compatibility with existing callers, but
    the plotting range is intentionally data-derived.
    """
    panels = []
    for i, (x, y, original, reconstructed, rms) in enumerate(components):
        component = ("u", "v")[i]
        error = reconstructed - original
        limit = _percentile_limit(original, reconstructed)
        error_limit = _percentile_limit(error)
        panels.extend([
            ("Input " + component, x, y, original, limit),
            ("Reconstructed " + component, x, y, reconstructed, limit),
            (_summary(component + " error", error, rms), x, y, error, error_limit),
        ])
    _maps(path, heading, panels, 3, "m/s")


def component_maps(path, heading, components):
    """Plot each velocity contribution on its own grid and signed color scale."""
    panels = []
    for name, (x, y, rotational, potential) in zip(("u", "v"), components):
        for label, field in (("Divergence-free", rotational), ("Curl-free", potential)):
            panels.append((f"{label} {name}", x, y, field, _percentile_limit(field)))
    _maps(path, heading, panels, 2, "m/s")


def derivative_maps(path, heading, components, *, limits=None):
    """Use independent symmetric 2nd--98th percentile ranges for physics/residuals."""
    panels = []
    for i, (x, y, original, leakage, rms) in enumerate(components):
        name, part = (("divergence", "divergence-free"), ("curl", "curl-free"))[i]
        physical = _percentile_limit(original)
        limit = _percentile_limit(leakage)
        panels.extend([
            ("Input " + name, x, y, original, physical),
            (_summary(f"{name.capitalize()} of {part} velocity", leakage, rms),
             x, y, leakage, limit),
        ])
    _maps(path, heading, panels, 2, "s⁻¹")
