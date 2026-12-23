"""Shared Helmholtz maps. All callers pass degrees and (latitude, longitude) arrays."""

import numpy as np

# These limits are physical, not data dependent. Never scale the arrays used
# for quantitative diagnostics; only the plotted colors saturate.
INPUT_LIMIT = 1e-5  # s^-1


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


def velocity_maps(path, heading, components):
    """Keep original and reconstructed colors identical; show errors at ±10 RMS."""
    panels = []
    for component, (x, y, original, reconstructed, rms) in zip(("u", "v"), components):
        limit = np.nanmax(np.abs(original))
        error = reconstructed - original
        panels.extend([
            ("Input " + component, x, y, original, limit),
            ("Reconstructed " + component, x, y, reconstructed, limit),
            (_summary(component + " error", error, rms), x, y, error, 10*rms),
        ])
    _maps(path, heading, panels, 3, "m/s")


def derivative_maps(path, heading, components):
    """Compare input derivatives to leakage, preserving the input ±1e-5 range."""
    panels = []
    for name, part, (x, y, original, leakage, rms) in zip(
            ("divergence", "curl"), ("divergence-free", "curl-free"), components):
        limit = 10*rms
        panels.extend([
            ("Input " + name, x, y, original, INPUT_LIMIT),
            (_summary(f"{name.capitalize()} of {part} velocity", leakage, rms),
             x, y, leakage, limit),
        ])
    _maps(path, heading, panels, 2, "s⁻¹")
