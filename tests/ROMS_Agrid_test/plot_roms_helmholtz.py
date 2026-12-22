"""Check one ROMS record on its native RHO grid and plot wet-only errors."""

import argparse
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

# These entry points also run by absolute path from isolated case directories.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from diagnostic_plots import derivative_maps, velocity_maps, native_maps
from native_a_diagnostics import report_native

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
    return face_derivatives(uf, vf, lat, dlon)


def face_derivatives(uf, vf, lat, dlon):
    """Apply the integral balances directly to the two staggered face arrays."""
    mid = (lat[1:] + lat[:-1]) / 2
    area = RADIUS**2 * dlon * np.diff(np.sin(mid), axis=0)
    dual = RADIUS**2 * dlon * np.diff(np.sin(lat), axis=0)
    div = (np.diff(uf[1:-1], axis=1) * RADIUS * np.diff(mid, axis=0)
           + RADIUS * dlon * np.diff(vf[:, 1:-1] * np.cos(mid), axis=0)) / area
    curl = (np.diff(vf, axis=1) * RADIUS * np.diff(lat, axis=0)
            - RADIUS * dlon * np.diff(uf * np.cos(lat), axis=0)) / dual
    return div, curl, area, dual


def check_fv_faces(src, dst, names, tag):
    """Compare saved C faces with the transferred input, without a round trip to RHO."""
    x, y = src["lon_rho"][0, :].data, src["lat_rho"][:, 0].data
    lat = np.deg2rad(y[:, None])
    dlon = np.deg2rad((x[-1] - x[0]) / (len(x) - 1))
    mid = (lat[:-1] + lat[1:]) / 2
    wet = dst["wet_mask"][:].data == 1
    wu = wet[:, :-1] & wet[:, 1:]
    wv = wet[:-1] & wet[1:]
    for name, axis in [("lon_rho", x), ("lat_rho", y), ("lon_u", (x[:-1]+x[1:])/2),
                       ("lat_v", (y[:-1]+y[1:])/2)]:
        np.testing.assert_allclose(dst[name][:], axis, rtol=0, atol=1e-10)

    def read(name, mask):
        a = dst[name][0].squeeze()
        np.testing.assert_array_equal(~np.ma.getmaskarray(a), mask)
        if not np.isfinite(a.data[mask]).all():
            raise ValueError(f"Nonfinite wet values: {name}")
        return a.filled(np.nan)

    read("phi_" + "_".join(names), wet)
    read("psi_" + "_".join(names), wu[:-1] & wu[1:])
    u, v = (read("input_" + k, mask) for k, mask in zip(names, (wu, wv)))
    cu, cv = (read("curlFree_" + k, mask) for k, mask in zip(names, (wu, wv)))
    du, dv = (read("divFree_" + k, mask) for k, mask in zip(names, (wu, wv)))
    if dst.velocity_interpolation_order == 2:
        a, b = (src[k][0].squeeze().astype(float).filled(np.nan) for k in names)
        np.testing.assert_allclose(u, (a[:, :-1] + a[:, 1:]) / 2)
        np.testing.assert_allclose(v, (b[:-1] + b[1:]) / 2)
    div, _, area, _ = face_derivatives(du, dv, lat, dlon)
    _, curl, _, dual = face_derivatives(cu, cv, lat, dlon)
    height = np.gradient(lat, axis=0)
    for label, field, weight in [
        ("divFree_divergence_s-1", div, area), ("curlFree_curl_s-1", curl, dual),
        ("u_error_m_s", cu + du - u, np.cos(lat)*height),
        ("v_error_m_s", cv + dv - v, np.cos(mid)*np.diff(lat, axis=0)),
    ]:
        rms, peak = stats(field, weight)
        print(f"{tag}.face_{label} rms={rms:.8e} max={peak:.8e}")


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
    if getattr(dst, "discretization", "") == "native_a":
        matched = report_native(du, dv, cu, cv, lat[:, 0], dlon, RADIUS, False, tag + ".")
        if plot_dir:
            native_maps(plot_dir / f"{tag}_native_diagnostics.png", title, x, y, matched)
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
    if plot_dir:
        velocity_maps(plot_dir / f"{tag}_velocity_reconstruction.png", title, [
            (x, y, u, ru, urms), (x, y, v, rv, vrms),
        ])
        xc, yc = (x[1:] + x[:-1]) / 2, (y[1:] + y[:-1]) / 2
        derivative_maps(plot_dir / f"{tag}_decomposed_field_diagnostics.png",
                        title + " · independent finite-volume check", [
            (x[1:-1], y[1:-1], div, div_err, stats(div_err, area)[0]),
            (xc, yc, curl, curl_err, stats(curl_err, dual)[0]),
        ], independent=True)
    if not relative < 1:
        raise ValueError(f"{tag}: reconstruction no better than zero velocity")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("--input", "--output"):
        parser.add_argument(option, type=Path, required=True)
    parser.add_argument("--plot-dir", type=Path, help="Omit to print metrics only.")
    args = parser.parse_args()
    with Dataset(args.input) as src, Dataset(args.output) as dst:
        if getattr(dst, "output_grid", "") == "C":
            for coord in ("s_rho", "ocean_time"):
                np.testing.assert_allclose(dst[coord][:], src[coord][:], rtol=0, atol=1e-10)
            check_fv_faces(src, dst, ("ubar_eastward", "vbar_northward"), "barotropic")
            check_fv_faces(src, dst, ("u_eastward", "v_northward"), "sigma")
            return
        for coord in ("lon_rho", "lat_rho", "s_rho", "ocean_time"):
            np.testing.assert_allclose(dst[coord][:], src[coord][:], rtol=0, atol=1e-10)
        diagnose(src, dst, ("ubar_eastward", "vbar_northward"), "barotropic",
                 "ROMS · depth-averaged currents", args.plot_dir)
        diagnose(src, dst, ("u_eastward", "v_northward"), "sigma",
                 f"ROMS · currents at s_rho = {src['s_rho'][0]:.6f}", args.plot_dir)


if __name__ == "__main__":
    main()
