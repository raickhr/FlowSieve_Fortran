"""Check one ROMS record on its native RHO grid and plot wet-only errors."""

import argparse
from pathlib import Path

import cmocean
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

RADIUS = 6_370_000.0


def stats(field, weights):
    """Area-weighted RMS and absolute maximum over a finite wet stencil."""
    ok = np.isfinite(field)
    if not ok.any():
        raise ValueError("No valid wet stencil")
    w = np.broadcast_to(weights, field.shape)[ok]
    return np.sqrt(np.average(field[ok] ** 2, weights=w)), np.max(np.abs(field[ok]))


def derivatives(u, v, lat, dlon):
    """Flux divergence and circulation curl, without wrapping or crossing land.

    All arrays are in (eta, xi) order. NaNs propagate from dry RHO points
    through face averages. Divergence excludes the outermost RHO rows/columns;
    curl uses dual cells bounded by adjacent RHO points.
    """
    uf = (u[:, 1:] + u[:, :-1]) / 2
    vf = (v[1:] + v[:-1]) / 2
    mid = (lat[1:] + lat[:-1]) / 2
    area = RADIUS**2 * dlon * np.diff(np.sin(mid), axis=0)
    dual = RADIUS**2 * dlon * np.diff(np.sin(lat), axis=0)
    div = (np.diff(uf[1:-1], axis=1) * RADIUS * np.diff(mid, axis=0)
           + RADIUS * dlon * np.diff(vf[:, 1:-1] * np.cos(mid), axis=0)) / area
    curl = (np.diff(vf, axis=1) * RADIUS * np.diff(lat, axis=0)
            - RADIUS * dlon * np.diff(uf * np.cos(lat), axis=0)) / dual
    return div, curl, area, dual


def plot_maps(path, heading, panels, units):
    """Draw pairs of maps on their own physical axes. Gray indicates no data."""
    fig, axes = plt.subplots(len(panels) // 2, 2, figsize=(17, 3.1 * len(panels) / 2),
                             layout="constrained")
    fig.suptitle(heading, fontsize=15)
    cmap = cmocean.cm.balance.copy()
    cmap.set_bad("#cecece")
    for ax, (label, field, x, y, limit) in zip(axes.flat, panels):
        limit = max(limit, 1e-20)
        image = ax.pcolormesh(x, y, field, shading="auto", cmap=cmap,
                              vmin=-limit, vmax=limit)
        ax.set(title=label, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
        fig.colorbar(image, ax=ax, label=units, extend="both")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def diagnose(src, dst, names, tag, title, plot_dir):
    """Check one horizontal velocity pair and compare both components."""
    x = src["lon_rho"][0, :].data
    y = src["lat_rho"][:, 0].data
    lat = np.deg2rad(y[:, None])
    dlon = np.deg2rad((x[-1] - x[0]) / (len(x) - 1))
    weights = np.cos(lat)
    wet = dst["wet_mask"][:].data == 1

    def read(ds, name):
        a = ds[name][0].squeeze().astype(float)
        if a.shape != wet.shape:
            raise ValueError(f"Unexpected dimensions for {name}: {a.shape}")
        if not np.array_equal(~np.ma.getmaskarray(a), wet):
            raise ValueError(f"Wet mask mismatch: {name}")
        values = a.filled(np.nan)
        if not np.isfinite(values[wet]).all():
            raise ValueError(f"Nonfinite wet values: {name}")
        return np.where(wet, values, np.nan)

    for prefix in ("phi_", "psi_"):
        read(dst, prefix + "_".join(names))
    u, v = (read(src, k) for k in names)
    cu, cv = (read(dst, "curlFree_" + k) for k in names)
    du, dv = (read(dst, "divFree_" + k) for k in names)
    ru, rv = cu + du, cv + dv
    eu, ev = ru - u, rv - v
    div, curl, area, dual = derivatives(u, v, lat, dlon)
    div_err = derivatives(du, dv, lat, dlon)[0]
    curl_err = derivatives(cu, cv, lat, dlon)[1]
    print(f"{tag}: wet={wet.sum()} dry={(~wet).sum()} "
          f"div_stencils={np.isfinite(div).sum()} curl_stencils={np.isfinite(curl).sum()}")
    for label, field, w in [("u_error_m_s", eu, weights), ("v_error_m_s", ev, weights),
                            ("divFree_divergence_s-1", div_err, area),
                            ("curlFree_curl_s-1", curl_err, dual)]:
        rms, peak = stats(field, w)
        print(f"{tag}.{label} rms={rms:.8e} max={peak:.8e}")
    urms, vrms = stats(eu, weights)[0], stats(ev, weights)[0]
    relative = np.hypot(urms / stats(u, weights)[0], vrms / stats(v, weights)[0]) / np.sqrt(2)
    print(f"{tag}.combined_rms_m_s={np.hypot(urms, vrms)/np.sqrt(2):.8e}")
    print(f"{tag}.relative_l2={relative:.8e}")
    umax, vmax = np.nanmax(np.abs(u)), np.nanmax(np.abs(v))
    plot_maps(plot_dir / f"{tag}_velocity_reconstruction.png", title, [
        ("Original U", u, x, y, umax), ("Original V", v, x, y, vmax),
        ("Reconstructed U", ru, x, y, umax), ("Reconstructed V", rv, x, y, vmax),
        (f"U error · RMS {urms:.3e}", eu, x, y, 10 * urms),
        (f"V error · RMS {vrms:.3e}", ev, x, y, 10 * vrms)], "m/s")
    xc, yc = (x[1:] + x[:-1]) / 2, (y[1:] + y[:-1]) / 2
    plot_maps(plot_dir / f"{tag}_decomposed_field_diagnostics.png", title, [
        ("Input divergence", div, x[1:-1], y[1:-1], 10 * stats(div, area)[0]),
        ("Divergence of divergence-free part", div_err, x[1:-1], y[1:-1], 10 * stats(div_err, area)[0]),
        ("Input curl", curl, xc, yc, 10 * stats(curl, dual)[0]),
        ("Curl of curl-free part", curl_err, xc, yc, 10 * stats(curl_err, dual)[0])], "s⁻¹")
    if not relative < 1:
        raise ValueError(f"{tag}: reconstruction no better than zero velocity")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("--input", "--output", "--plot-dir"):
        parser.add_argument(option, type=Path, required=True)
    args = parser.parse_args()
    args.plot_dir.mkdir(exist_ok=True, parents=True)
    with Dataset(args.input) as src, Dataset(args.output) as dst:
        for coord in ("lon_rho", "lat_rho", "s_rho", "ocean_time"):
            np.testing.assert_allclose(dst[coord][:], src[coord][:], rtol=0, atol=1e-10)
        diagnose(src, dst, ("ubar_eastward", "vbar_northward"), "barotropic",
                 "ROMS · depth-averaged currents", args.plot_dir)
        diagnose(src, dst, ("u_eastward", "v_northward"), "sigma",
                 f"ROMS · currents at s_rho = {src['s_rho'][0]:.6f}", args.plot_dir)


if __name__ == "__main__":
    main()
