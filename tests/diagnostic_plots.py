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


# Calibrated on the supplied records. Hold the physical scales fixed across
# all modes and compare both C-grid runs on identical residual scales.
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


def _auto_limit(field, percentile):
    """Round a finite magnitude up to a readable tick range for generated cases."""
    magnitude = np.abs(field[np.isfinite(field)])
    if not magnitude.size:
        raise ValueError("No finite samples to plot")
    value = np.percentile(magnitude, percentile) or magnitude.max() or 1e-30
    decade = 10.0 ** np.floor(np.log10(value))
    return next(m * decade for m in (1, 2, 3, 5, 8, 10) if m * decade >= value)


def case_heading(title, dataset):
    """Identify both the reference velocity and the differentiation grid."""
    mode = f"{dataset.input_grid} → {dataset.output_grid}"
    method = {"centered_a": "centered FD", "a_to_c": "interpolated faces · finite volume",
              "native_c": "input faces · finite volume"}[dataset.discretization]
    return f"{title} · {mode} · {method}"


def _maps(path, heading, panels, columns, units):
    """Use identical axes and signed scales for each comparable pair of maps."""
    import cmocean
    import matplotlib.pyplot as plt
    from matplotlib.ticker import ScalarFormatter

    rows = len(panels) // columns
    width = 6.6 if columns > 1 else 11
    fig, axes = plt.subplots(rows, columns, figsize=(columns * width, rows * 4.1),
                             layout="constrained", squeeze=False)
    fig.suptitle(heading, fontsize=15)
    cmap = cmocean.cm.balance.copy()
    cmap.set_bad("#dedede")
    for ax, (label, x, y, field, limit) in zip(axes.flat, panels):
        limit = limit or 1e-30
        image = ax.pcolormesh(x, y, field, shading="auto", cmap=cmap,
                              vmin=-limit, vmax=limit)
        ax.set(title=label, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
        fmt = ScalarFormatter(useMathText=True)
        fmt.set_powerlimits((-2, 3))
        fig.colorbar(image, ax=ax, label=units, format=fmt, extend="both",
                     ticks=np.linspace(-limit, limit, 5))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def _summary(name, field, rms):
    return f"{name}\nRMS {rms:.3e}  ·  max |value| {np.nanmax(np.abs(field)):.3e}"


def velocity_maps(path, heading, components, *, limits=None):
    """Pair input and reconstruction; scale errors independently of wind speed."""
    panels = []
    for i, (x, y, original, reconstructed, rms) in enumerate(components):
        component = ("u", "v")[i]
        limit = limits.velocity[i] if limits else _auto_limit(original, 99.5)
        error = reconstructed - original
        error_limit = limits.error[i] if limits else _auto_limit(error, 95)
        panels.extend([
            ("Input " + component, x, y, original, limit),
            ("Reconstructed " + component, x, y, reconstructed, limit),
            (_summary(component + " error", error, rms), x, y, error, error_limit),
        ])
    _maps(path, heading, panels, 3, "m/s")


def derivative_maps(path, heading, components, *, limits=None):
    """Distinguish physical derivatives from numerical cancellation residuals."""
    panels = []
    for i, (x, y, original, leakage, rms) in enumerate(components):
        name, part = (("divergence", "divergence-free"), ("curl", "curl-free"))[i]
        physical = limits.derivatives[i] if limits else _auto_limit(original, 99.5)
        limit = limits.residuals[i] if limits else _auto_limit(leakage, 95)
        panels.extend([
            ("Input " + name, x, y, original, physical),
            (_summary(f"{name.capitalize()} of {part} velocity", leakage, rms),
             x, y, leakage, limit),
        ])
    _maps(path, heading, panels, 2, "s⁻¹")
