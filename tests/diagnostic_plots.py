"""Shared Helmholtz maps. All callers pass degrees and (latitude, longitude) arrays."""

import numpy as np

# These limits are physical, not data dependent. Never scale the arrays used
# for quantitative diagnostics; only the plotted colors saturate.
INPUT_LIMIT = 1e-5  # s^-1
FV_ERROR_LIMIT = 1e-6  # s^-1, independent A-grid finite-volume check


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


def velocity_maps(path, heading, components):
    """Keep original and reconstructed colors identical; show errors at ±10 RMS."""
    panels = []
    for component, (x, y, original, reconstructed, rms) in zip(("u", "v"), components):
        limit = np.nanmax(np.abs(original))
        error = reconstructed - original
        panels.extend([
            ("Original " + component, x, y, original, limit),
            ("Reconstructed " + component, x, y, reconstructed, limit),
            (_summary(component + " error", error, rms), x, y, error, 10*rms),
        ])
    _maps(path, heading, panels, 3, "m/s")


def derivative_maps(path, heading, components, *, independent=False):
    """Compare input derivatives to leakage, preserving the input ±1e-5 range."""
    panels = []
    for name, part, (x, y, original, leakage, rms) in zip(
            ("divergence", "curl"), ("rotational", "potential"), components):
        limit = FV_ERROR_LIMIT if independent else 10*rms
        panels.extend([
            ("Original " + name, x, y, original, INPUT_LIMIT),
            (_summary(f"{name.capitalize()} of {part} velocity", leakage, rms),
             x, y, leakage, limit),
        ])
    _maps(path, heading, panels, 2, "s⁻¹")


def native_maps(path, heading, x, y, errors):
    """Operator-matched residuals have much smaller magnitudes than FV errors."""
    panels = []
    for name, (field, rms) in zip(("D− divergence of rotational velocity",
                                   "D+ curl of potential velocity"), errors):
        panels.append((_summary(name, field, rms), x, y, field, 10*rms))
    _maps(path, heading + " · native A-grid interior", panels, 1, "s⁻¹")
