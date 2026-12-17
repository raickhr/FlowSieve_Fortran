"""Diagnostics and plots for the production ERA5 u10/v10 test."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

EARTH_RADIUS = 6_370_000.0


def _read_a_grid(variable, time_index: int = 0) -> np.ndarray:
    """Return one collocated field in (longitude, latitude) order."""
    values = np.asarray(variable[:])
    if values.ndim == 3:
        values = values[time_index, :, :]
    if values.ndim != 2:
        raise ValueError(f"expected a 2-D or time-varying 2-D field, got {values.shape}")
    # ERA5 stores (latitude, longitude); diagnostics use (longitude, latitude).
    return values.T.astype(float)


def _a_to_c(u: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Interpolate A-grid winds to C-grid faces, wrapping longitude.

    Keep this two-point diagnostic stencil fixed across solver orders.
    The exact-pole eastward component is undefined in longitude and is not
    used by the interior conservative divergence/curl stencil.
    """
    u_c = 0.5 * (u + np.roll(u, -1, axis=0))
    v_c = 0.5 * (v[:, :-1] + v[:, 1:])
    u_c[:, 0] = 0.0
    u_c[:, -1] = 0.0
    return u_c, v_c


def _latitude_band_areas(lat: np.ndarray, dlon: float,
                         lower_bound: float | None = None,
                         upper_bound: float | None = None) -> np.ndarray:
    """Return spherical latitude-band areas for the supplied latitude rows."""
    bounds = np.empty(lat.size + 1, dtype=float)
    bounds[1:-1] = 0.5 * (lat[:-1] + lat[1:])
    first_pole = 0.5 * np.pi if lat[0] > lat[-1] else -0.5 * np.pi
    bounds[0] = first_pole if lower_bound is None else lower_bound
    bounds[-1] = -first_pole if upper_bound is None else upper_bound
    # ERA5 may store latitude north-to-south or south-to-north.  Cell areas
    # are positive in either ordering.
    return EARTH_RADIUS**2 * dlon * np.abs(np.sin(bounds[1:]) - np.sin(bounds[:-1]))


def _weighted_rms(field: np.ndarray, latitude_weights: np.ndarray) -> float:
    """Area-weighted RMS, with zero weights allowed for pole rows."""
    weights = np.broadcast_to(latitude_weights[None, :], field.shape)
    valid = np.isfinite(field) & (weights > 0.0)
    if not np.any(valid):
        return 0.0
    return float(np.sqrt(np.sum(weights[valid] * field[valid] ** 2) /
                         np.sum(weights[valid])))


def _weighted_relative(actual: np.ndarray, expected: np.ndarray,
                       latitude_weights: np.ndarray) -> float:
    """Area-weighted relative L2 error, excluding zero-weight pole rows."""
    return _weighted_rms(actual - expected, latitude_weights) / max(
        _weighted_rms(expected, latitude_weights), 1.0e-30)


def _diagnostics(u: np.ndarray, v: np.ndarray, lon: np.ndarray, lat: np.ndarray):
    """Compute conservative C-grid divergence and circulation curl."""
    u_c, v_c = _a_to_c(u, v)
    dlon = lon[1] - lon[0]
    lat_psi = 0.5 * (lat[:-1] + lat[1:])
    lat_south = lat_psi[:-1]
    lat_north = lat_psi[1:]
    dy_cell = EARTH_RADIUS * (lat_north - lat_south)
    dx_south = EARTH_RADIUS * np.cos(lat_south) * dlon
    dx_north = EARTH_RADIUS * np.cos(lat_north) * dlon
    cell_area = EARTH_RADIUS**2 * dlon * (np.sin(lat_north) - np.sin(lat_south))
    divergence = (
        (u_c - np.roll(u_c, 1, axis=0))[:, 1:-1] * dy_cell[None, :]
        + v_c[:, 1:] * dx_north[None, :]
        - v_c[:, :-1] * dx_south[None, :]
    ) / cell_area[None, :]

    dy_v = EARTH_RADIUS * (lat[1:] - lat[:-1])
    dx_south_curl = EARTH_RADIUS * np.cos(lat[:-1]) * dlon
    dx_north_curl = EARTH_RADIUS * np.cos(lat[1:]) * dlon
    dual_area = EARTH_RADIUS**2 * dlon * (np.sin(lat[1:]) - np.sin(lat[:-1]))
    curl = (
        (np.roll(v_c, -1, axis=0) - v_c) * dy_v[None, :]
        + u_c[:, :-1] * dx_south_curl[None, :]
        - u_c[:, 1:] * dx_north_curl[None, :]
    ) / dual_area[None, :]
    return divergence, curl


def _symmetric_norm(field: np.ndarray):
    """Center a color scale on zero using the largest finite magnitude."""
    from matplotlib.colors import TwoSlopeNorm

    finite = field[np.isfinite(field)]
    limit = max(float(np.max(np.abs(finite))) if finite.size else 0.0, np.finfo(float).eps)
    return TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)


def _rms_norm(rms: float):
    """Show reconstruction errors on a symmetric scale of ten RMS values."""
    from matplotlib.colors import TwoSlopeNorm

    limit = max(10.0 * rms, np.finfo(float).eps)
    return TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)


def main() -> None:
    """Compare the first ERA5 record to the saved decomposition and optionally plot it."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plot-dir", type=Path, help="Omit to print metrics only, without regenerating plots.")
    args = parser.parse_args()

    with Dataset(args.input) as ds:
        lon = np.deg2rad(np.asarray(ds.variables["longitude"][:], dtype=float))
        lat = np.deg2rad(np.asarray(ds.variables["latitude"][:], dtype=float))
        u = _read_a_grid(ds.variables["u10"])
        v = _read_a_grid(ds.variables["v10"])

    with Dataset(args.output) as ds:
        u_div = _read_a_grid(ds.variables["divFree_u10"])
        u_curl = _read_a_grid(ds.variables["curlFree_u10"])
        v_div = _read_a_grid(ds.variables["divFree_v10"])
        v_curl = _read_a_grid(ds.variables["curlFree_v10"])

    if not all(np.isfinite(a).all() for a in (u, v, u_div, u_curl, v_div, v_curl)):
        raise ValueError("Unexpected nonfinite wind in the global ERA5 test")

    u_reconstructed = u_div + u_curl
    v_reconstructed = v_div + v_curl
    u_difference = u_reconstructed - u
    v_difference = v_reconstructed - v
    dlon = abs(float(lon[1] - lon[0]))
    latitude_weights = _latitude_band_areas(lat, dlon)
    # Exact-pole eastward/northward components are coordinate-singular and
    # must not contribute to reconstruction norms.
    latitude_weights[[0, -1]] = 0.0
    u_difference[:, (0, -1)] = np.nan
    v_difference[:, (0, -1)] = np.nan
    u_difference_rms = _weighted_rms(u_difference, latitude_weights)
    v_difference_rms = _weighted_rms(v_difference, latitude_weights)
    velocity_rms = float(np.sqrt(0.5 * (u_difference_rms**2 + v_difference_rms**2)))
    velocity_max = float(np.nanmax(np.abs(np.concatenate((u_difference.ravel(), v_difference.ravel())))))

    def relative(actual, expected):
        return _weighted_relative(actual, expected, latitude_weights)

    div_original, curl_original = _diagnostics(u, v, lon, lat)
    div_div, curl_div = _diagnostics(u_div, v_div, lon, lat)
    div_curl, curl_curl = _diagnostics(u_curl, v_curl, lon, lat)
    metrics = {
        "peak_velocity_component_m_s": float(max(np.max(np.abs(u)), np.max(np.abs(v)))),
        "u_reconstruction_relative_l2": relative(u_reconstructed, u),
        "v_reconstruction_relative_l2": relative(v_reconstructed, v),
        "reconstruction_relative_l2": float(np.sqrt(0.5 * (
            relative(u_reconstructed, u)**2 + relative(v_reconstructed, v)**2))),
        "velocity_difference_rms_m_s": velocity_rms,
        "velocity_difference_max_m_s": velocity_max,
        "u_difference_rms_m_s": u_difference_rms,
        "u_difference_max_m_s": float(np.nanmax(np.abs(u_difference))),
        "v_difference_rms_m_s": v_difference_rms,
        "v_difference_max_m_s": float(np.nanmax(np.abs(v_difference))),
        "curlFree_divergence_l2": _weighted_rms(div_curl, _latitude_band_areas(
            lat[1:-1], dlon, 0.5 * (lat[0] + lat[1]), 0.5 * (lat[-2] + lat[-1]))),
        "divFree_curl_l2": _weighted_rms(curl_div, _latitude_band_areas(
            0.5 * (lat[:-1] + lat[1:]), dlon, lat[0], lat[-1])),
        "divFree_divergence_l2": _weighted_rms(div_div, _latitude_band_areas(
            lat[1:-1], dlon, 0.5 * (lat[0] + lat[1]), 0.5 * (lat[-2] + lat[-1]))),
        "divFree_divergence_max": float(np.max(np.abs(div_div))),
        "curlFree_curl_l2": _weighted_rms(curl_curl, _latitude_band_areas(
            0.5 * (lat[:-1] + lat[1:]), dlon, lat[0], lat[-1])),
        "curlFree_curl_max": float(np.max(np.abs(curl_curl))),
        "input_divergence_l2": _weighted_rms(div_original, _latitude_band_areas(
            lat[1:-1], dlon, 0.5 * (lat[0] + lat[1]), 0.5 * (lat[-2] + lat[-1]))),
        "input_curl_l2": _weighted_rms(curl_original, _latitude_band_areas(
            0.5 * (lat[:-1] + lat[1:]), dlon, lat[0], lat[-1])),
    }
    for name, value in metrics.items():
        print(f"{name}={value:.6e}")

    if args.plot_dir is None:
        return
    import cmocean
    import matplotlib.pyplot as plt

    args.plot_dir.mkdir(parents=True, exist_ok=True)
    figure, axes = plt.subplots(2, 3, figsize=(18, 10), constrained_layout=True)
    for row, fields, name, rms in (
        (axes[0], (u, u_reconstructed, u_difference), "u", u_difference_rms),
        (axes[1], (v, v_reconstructed, v_difference), "v", v_difference_rms),
    ):
        component_norm = _symmetric_norm(fields[0])
        titles = (f"Original {name}", f"Reconstructed {name}", f"Difference {name}\narea-RMS={rms:.3e}, max={np.nanmax(np.abs(fields[2])):.3e} m/s")
        for index, (axis, field, title) in enumerate(zip(row, fields, titles)):
            image = axis.pcolormesh(np.rad2deg(lon), np.rad2deg(lat), field.T, shading="auto", cmap=cmocean.cm.balance, norm=_rms_norm(rms) if index == 2 else component_norm)
            figure.colorbar(image, ax=axis, extend="both")
            axis.set_title(title)
            axis.set_xlabel("longitude (degrees)")
            axis.set_ylabel("latitude (degrees)")
    figure.savefig(args.plot_dir / "velocity_reconstruction.png", dpi=150)
    plt.close(figure)

    figure, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    div_lon, div_lat = lon, lat[1:-1]
    curl_lon = lon + 0.5 * dlon
    curl_lat = 0.5 * (lat[:-1] + lat[1:])
    for row, fields, titles, xcoord, ycoord in (
        (axes[0], (div_original, div_div), ("Original divergence", "divFree divergence"), div_lon, div_lat),
        (axes[1], (curl_original, curl_curl), ("Original curl", "curlFree curl"), curl_lon, curl_lat),
    ):
        for axis, field, title in zip(row, fields, titles):
            image = axis.pcolormesh(np.rad2deg(xcoord), np.rad2deg(ycoord), field.T, shading="auto", cmap=cmocean.cm.balance, norm=_symmetric_norm(field))
            figure.colorbar(image, ax=axis, extend="both")
            key = title.replace(" ", "_")
            if key + "_max" in metrics:
                title += (f"\narea-RMS={metrics[key + '_l2']:.3e}, "
                          f"max={metrics[key + '_max']:.3e} s⁻¹")
            axis.set_title(title)
            axis.set_xlabel("longitude (degrees)")
            axis.set_ylabel("latitude (degrees)")
    figure.savefig(args.plot_dir / "decomposed_field_diagnostics.png", dpi=150)
    plt.close(figure)


if __name__ == "__main__":
    main()
