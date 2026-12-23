"""Check one ROMS record on the saved A or C grid and plot wet-only errors."""

import argparse
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

# These entry points also run by absolute path from isolated case directories.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from diagnostic_plots import ROMS_LIMITS, case_heading
from helmholtz_diagnostics import RADIUS, diagnose_velocity


def check_fv_faces(src, dst, names, tag, title, plot_dir):
    """Compare saved C faces with the transferred input, without a round trip to RHO."""
    x, y = (src[k][:].data for k in ("lon_rho", "lat_rho"))
    if x.ndim == 2:
        x = x[0, :]
    if y.ndim == 2:
        y = y[:, 0]
    if dst.input_grid == "C" and "input_" + names[0] in src.variables:
        # Reuse the saved A → C targets as a native C input.
        names = tuple("input_" + name for name in names)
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
    if dst.input_grid == "C":
        for name, target, valid in zip(names, (u, v), (wu, wv)):
            src_face = src[name][0].squeeze().astype(float).filled(np.nan)
            np.testing.assert_array_equal(target[valid], src_face[valid])
    elif dst.velocity_interpolation_order == 2:
        a, b = (src[k][0].squeeze().astype(float).filled(np.nan) for k in names)
        np.testing.assert_allclose(u, (a[:, :-1] + a[:, 1:]) / 2)
        np.testing.assert_allclose(v, (b[:-1] + b[1:]) / 2)
    diagnose_velocity(x, y, (u, v), (du, dv), (cu, cv), staggered=True, periodic=False,
                      heading=title, plot_dir=plot_dir, tag=tag, limits=ROMS_LIMITS[tag]["C"])


def diagnose(src, dst, names, tag, title, plot_dir):
    """Use only derivatives matched to the saved velocity layout."""
    title = case_heading(title, dst)
    if dst.output_grid == "C":
        return check_fv_faces(src, dst, names, tag, title, plot_dir)
    if dst.discretization != "centered_a":
        raise ValueError("Expected conservative centered A-grid output")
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

    phi, psi = (read(dst, prefix + "_".join(names)) for prefix in ("phi_", "psi_"))
    u, v = (read(src, k) for k in names)
    cu, cv = (read(dst, "curlFree_" + k) for k in names)
    du, dv = (read(dst, "divFree_" + k) for k in names)
    # Independently verify that the saved split is the collocated D0
    # of the saved potentials, not a face-to-center reconstruction.
    dx = RADIUS * dlon * weights[1:-1]
    dy = RADIUS * (lat[-1] - lat[0]) / (len(lat) - 1)
    for field, potential, sign, axis in [(cu, phi, -1, 1), (cv, phi, -1, 0),
                                         (du, psi, 1, 0), (dv, psi, -1, 1)]:
        if axis == 1:
            ref = (potential[1:-1, 2:] - potential[1:-1, :-2]) / (2 * dx)
        else:
            ref = (potential[2:, 1:-1] - potential[:-2, 1:-1]) / (2 * dy)
        ok = np.isfinite(ref) & wet[1:-1, 1:-1]
        np.testing.assert_allclose(field[1:-1, 1:-1][ok], sign * ref[ok], rtol=1e-10, atol=1e-12)
    metrics = diagnose_velocity(x, y, (u, v), (du, dv), (cu, cv), staggered=False,
                                periodic=False, heading=title, plot_dir=plot_dir, tag=tag,
                                limits=ROMS_LIMITS[tag]["A"])
    if not metrics["reconstruction_relative_l2"] < 1:
        raise ValueError(f"{tag}: reconstruction no better than zero velocity")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("--input", "--output"):
        parser.add_argument(option, type=Path, required=True)
    parser.add_argument("--plot-dir", type=Path, help="Omit to print metrics only.")
    args = parser.parse_args()
    with Dataset(args.input) as src, Dataset(args.output) as dst:
        for coord in ("s_rho", "ocean_time"):
            np.testing.assert_allclose(dst[coord][:], src[coord][:], rtol=0, atol=1e-10)
        if dst.output_grid == "A":
            for coord in ("lon_rho", "lat_rho"):
                np.testing.assert_allclose(dst[coord][:], src[coord][:], rtol=0, atol=1e-10)
        diagnose(src, dst, ("ubar_eastward", "vbar_northward"), "barotropic",
                 "ROMS · depth-averaged currents", args.plot_dir)
        diagnose(src, dst, ("u_eastward", "v_northward"), "sigma",
                 f"ROMS · currents at s_rho = {src['s_rho'][0]:.6f}", args.plot_dir)


if __name__ == "__main__":
    main()
