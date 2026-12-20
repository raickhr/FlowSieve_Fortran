#!/usr/bin/env python3
"""Generate and verify a spherical ROMS C-grid Helmholtz fixture.

The fixture uses eastward/northward velocity components and keeps the ROMS
staggering explicit:

* rho/scalar values: (xi_rho, eta_rho)
* u values:          (xi_u, eta_u)
* v values:          (xi_v, eta_v)
* psi values:        (xi_psi, eta_psi)

The script can be used independently of the Fortran executable to validate
the discrete C-grid diagnostics.  When the Fortran output file is supplied,
it also checks reconstruction and the divergence/curl of each component.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

# These entry points also run by absolute path from isolated case directories.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from diagnostic_plots import derivative_maps, velocity_maps, native_maps
from native_a_diagnostics import report_native


EARTH_RADIUS = 6_370_000.0


def _coordinates(nx: int, ny: int) -> dict[str, np.ndarray]:
    """Return regular longitude/latitude coordinates in radians."""
    lon_rho = np.linspace(0.0, 2.0 * np.pi, nx, endpoint=False)
    lat_rho = np.linspace(-0.5 * np.pi, 0.5 * np.pi, ny)

    lon_u = (lon_rho + 0.5 * (lon_rho[1] - lon_rho[0])) % (2.0 * np.pi)
    lat_u = lat_rho
    lon_v = lon_rho
    lat_v = 0.5 * (lat_rho[:-1] + lat_rho[1:])
    lon_psi = lon_u
    lat_psi = lat_v

    return {
        "lon_rho": lon_rho,
        "lat_rho": lat_rho,
        "lon_u": lon_u,
        "lat_u": lat_u,
        "lon_v": lon_v,
        "lat_v": lat_v,
        "lon_psi": lon_psi,
        "lat_psi": lat_psi,
    }


def _associated_legendre(n: int, m: int, x: np.ndarray) -> np.ndarray:
    """Evaluate the real associated Legendre function P_n^m(x)."""
    if m < 0 or n < 0 or m > n:
        raise ValueError(f"require 0 <= m <= n, received m={m}, n={n}")

    diagonal = np.ones_like(x)
    for order in range(1, m + 1):
        diagonal *= -(2 * order - 1) * np.sqrt(1.0 - x**2)
    if n == m:
        return diagonal
    next_degree = x * (2 * m + 1) * diagonal
    if n == m + 1:
        return next_degree
    previous, current = diagonal, next_degree
    for degree in range(m + 2, n + 1):
        next_value = (
            (2 * degree - 1) * x * current - (degree + m - 1) * previous
        ) / (degree - m)
        previous, current = current, next_value
    return current


def _analytic_fields(
    coords: dict[str, np.ndarray], m: int, n: int
) -> dict[str, np.ndarray]:
    """Create smooth real spherical-harmonic C-grid fields.

    Both scalar potentials use the real associated Legendre mode
    ``P_n^m(sin(latitude))``.  The two potentials use cosine and sine phase,
    respectively, so the generated vector field exercises both longitude and
    latitude derivatives while remaining smooth at the poles.
    """
    lon_rho, lat_rho = np.meshgrid(
        coords["lon_rho"], coords["lat_rho"], indexing="ij"
    )
    lon_psi, lat_psi = np.meshgrid(
        coords["lon_psi"], coords["lat_psi"], indexing="ij"
    )

    sin_rho = np.sin(lat_rho)
    sin_psi = np.sin(lat_psi)
    legendre_rho = _associated_legendre(n, m, sin_rho)
    legendre_psi = _associated_legendre(n, m, sin_psi)
    phi_rho = legendre_rho * np.cos(m * lon_rho)
    psi_psi = legendre_psi * np.sin(m * lon_psi)

    dlon = coords["lon_rho"][1] - coords["lon_rho"][0]
    dlat = coords["lat_rho"][1] - coords["lat_rho"][0]

    # Construct velocity from the same discrete C-grid operators used by the
    # Fortran test: phi is rho-centered and psi is psi-cornered.
    u = np.zeros((len(coords["lon_u"]), len(coords["lat_u"])))
    v = np.zeros((len(coords["lon_v"]), len(coords["lat_v"])))
    cos_lat = np.cos(coords["lat_rho"])
    cos_lat_safe = np.where(np.abs(cos_lat) > 1.0e-12, cos_lat, 1.0)
    u += -(np.roll(phi_rho, -1, axis=0) - phi_rho) / (
        EARTH_RADIUS * cos_lat_safe[None, :] * dlon
    )
    u[:, [0, -1]] = 0.0
    u[:, 1:-1] += (psi_psi[:, 1:] - psi_psi[:, :-1]) / (EARTH_RADIUS * dlat)
    v += -(phi_rho[:, 1:] - phi_rho[:, :-1]) / (EARTH_RADIUS * dlat)
    v[:, :] += -(
        psi_psi - np.roll(psi_psi, 1, axis=0)
    ) / (
        EARTH_RADIUS
        * np.cos(coords["lat_psi"])[None, :]
        * dlon
    )

    # Normalize the discrete C-grid velocity to a target peak component speed
    # of approximately 2 m/s.  This keeps the field physically sized while
    # preserving the exact discrete divergence/curl construction.
    target_speed = 2.0
    peak_speed = max(float(np.max(np.abs(u))), float(np.max(np.abs(v))))
    velocity_scale = target_speed / peak_speed
    u *= velocity_scale
    v *= velocity_scale

    return {
        "phi_rho": phi_rho,
        "psi_psi": psi_psi,
        "u": u,
        "v": v,
        "velocity_scale": velocity_scale,
        "peak_speed": max(float(np.max(np.abs(u))), float(np.max(np.abs(v)))),
    }


def generate_fixture(
    path: Path, nx: int = 256, ny: int = 128, m: int = 4, n: int = 5
) -> None:
    """Write a ROMS-staggered NetCDF fixture."""
    coords = _coordinates(nx, ny)
    fields = _analytic_fields(coords, m, n)
    path.parent.mkdir(parents=True, exist_ok=True)

    with Dataset(path, "w", format="NETCDF4") as ds:
        ds.createDimension("time", 1)
        ds.createDimension("xi_rho", nx)
        ds.createDimension("eta_rho", ny)
        ds.createDimension("xi_u", nx - 1)
        ds.createDimension("eta_u", ny)
        ds.createDimension("xi_v", nx)
        ds.createDimension("eta_v", ny - 1)
        ds.createDimension("xi_psi", nx - 1)
        ds.createDimension("eta_psi", ny - 1)

        for name, values, dims in (
            ("lon_rho", coords["lon_rho"], ("xi_rho",)),
            ("lat_rho", coords["lat_rho"], ("eta_rho",)),
            ("lon_u", coords["lon_u"][:-1], ("xi_u",)),
            ("lat_u", coords["lat_u"], ("eta_u",)),
            ("lon_v", coords["lon_v"], ("xi_v",)),
            ("lat_v", coords["lat_v"], ("eta_v",)),
            ("lon_psi", coords["lon_psi"][:-1], ("xi_psi",)),
            ("lat_psi", coords["lat_psi"], ("eta_psi",)),
        ):
            variable = ds.createVariable(name, "f8", dims)
            variable[:] = values
            variable.units = "radians"

        for name, values, dims, units in (
            ("phi_exact", fields["phi_rho"].T[None, ...], ("time", "eta_rho", "xi_rho"), "1"),
            ("psi_exact", fields["psi_psi"][:-1, :].T[None, ...], ("time", "eta_psi", "xi_psi"), "1"),
            ("u_eastward", fields["u"][:-1, :].T[None, ...], ("time", "eta_u", "xi_u"), "m s-1"),
            ("v_northward", fields["v"].T[None, ...], ("time", "eta_v", "xi_v"), "m s-1"),
        ):
            variable = ds.createVariable(name, "f8", dims)
            variable[:] = values
            variable.units = units

        time_var = ds.createVariable("ocean_time", "f8", ("time",))
        time_var[:] = 0.0
        time_var.units = "seconds since 2000-01-01 00:00:00"
        time_var.calendar = "standard"
        ds.grid_type = "ROMS C-grid"
        ds.vector_components = "eastward,northward"
        ds.earth_radius_m = EARTH_RADIUS
        ds.spherical_harmonic_degree = n
        ds.spherical_harmonic_order = m
        ds.target_peak_velocity_m_s = 2.0
        ds.peak_velocity_component_m_s = fields["peak_speed"]
        ds.velocity_scale_factor = fields["velocity_scale"]


def generate_production_fixture(
    input_path: Path, nx: int = 256, ny: int = 128,
    m: int = 4, n: int = 5, grid_type: str = "A"
) -> None:
    """Write the A- or C-grid input used by the full production code."""
    if grid_type.upper() == "C":
        coords = _coordinates(nx, ny)
        fields = _analytic_fields(coords, m, n)
        lon_rho, lat_rho = np.meshgrid(coords["lon_rho"], coords["lat_rho"], indexing="ij")
        input_path.parent.mkdir(parents=True, exist_ok=True)
        with Dataset(input_path, "w", format="NETCDF4") as ds:
            ds.createDimension("eta", ny)
            ds.createDimension("xi", nx)
            ds.createDimension("eta_u", ny)
            ds.createDimension("xi_u", nx)
            ds.createDimension("eta_v", ny - 1)
            ds.createDimension("xi_v", nx)
            ds.createDimension("s_rho", 1)
            ds.createDimension("time", 1)
            for name, data in (("lon_rho", np.rad2deg(lon_rho).T), ("lat_rho", np.rad2deg(lat_rho).T)):
                var = ds.createVariable(name, "f8", ("eta", "xi"))
                var[:] = data
                var.units = "degrees"
            for name, values, dimension in (
                ("lon_u", coords["lon_u"], "xi_u"),
                ("lat_u", coords["lat_u"], "eta_u"),
                ("lon_v", coords["lon_v"], "xi_v"),
                ("lat_v", coords["lat_v"], "eta_v"),
            ):
                var = ds.createVariable(name, "f8", (dimension,))
                var[:] = np.rad2deg(values)
                var.units = "degrees"
            z_var = ds.createVariable("s_rho", "f8", ("s_rho",))
            z_var[:] = 0.0
            z_var.units = "1"
            time_var = ds.createVariable("ocean_time", "f8", ("time",))
            time_var[:] = 0.0
            time_var.units = "seconds since 2000-01-01 00:00:00"
            time_var.calendar = "standard"
            u_var = ds.createVariable("u_eastward", "f8", ("eta_u", "xi_u", "time"))
            v_var = ds.createVariable("v_northward", "f8", ("eta_v", "xi_v", "time"))
            u_var[:, :, 0] = fields["u"].T
            v_var[:, :, 0] = fields["v"].T
            u_var.units = v_var.units = "m s-1"
            u_var.long_name = "eastward velocity"
            v_var.long_name = "northward velocity"
            ds.grid_type = "C"
            ds.spherical_harmonic_degree = n
            ds.spherical_harmonic_order = m
        return

    lon = np.linspace(0.0, 2.0 * np.pi, nx, endpoint=False)
    lat = np.linspace(-0.5 * np.pi + 0.5 * np.pi / ny,
                      0.5 * np.pi - 0.5 * np.pi / ny, ny)
    lon2d, lat2d = np.meshgrid(lon, lat, indexing="ij")
    legendre = _associated_legendre(n, m, np.sin(lat2d))
    phi = legendre * np.cos(m * lon2d)
    psi = legendre * np.sin(m * lon2d)
    dlon = lon[1] - lon[0]
    dlat = lat[1] - lat[0]
    radius = EARTH_RADIUS
    u = -(np.roll(phi, -1, axis=0) - np.roll(phi, 1, axis=0)) / (2.0 * radius * np.cos(lat2d) * dlon)
    u += (np.roll(psi, -1, axis=1) - np.roll(psi, 1, axis=1)) / (2.0 * radius * dlat)
    v = -(np.roll(phi, -1, axis=1) - np.roll(phi, 1, axis=1)) / (2.0 * radius * dlat)
    v -= (np.roll(psi, -1, axis=0) - np.roll(psi, 1, axis=0)) / (2.0 * radius * np.cos(lat2d) * dlon)
    scale = 2.0 / max(float(np.max(np.abs(u))), float(np.max(np.abs(v))))
    u *= scale
    v *= scale
    input_path.parent.mkdir(parents=True, exist_ok=True)

    with Dataset(input_path, "w", format="NETCDF4") as ds:
        # The NetCDF-Fortran interface reports the coordinate dimensions in
        # reverse order.  Define eta first so FlowSieve infers nx, ny.
        ds.createDimension("eta", ny)
        ds.createDimension("xi", nx)
        ds.createDimension("s_rho", 1)
        ds.createDimension("time", 1)
        lon_var = ds.createVariable("lon_rho", "f8", ("eta", "xi"))
        lat_var = ds.createVariable("lat_rho", "f8", ("eta", "xi"))
        lon_var[:, :] = np.rad2deg(lon2d.T)
        lat_var[:, :] = np.rad2deg(lat2d.T)
        lon_var.units = "degrees_east"
        lat_var.units = "degrees_north"
        z_var = ds.createVariable("s_rho", "f8", ("s_rho",))
        z_var[:] = 0.0
        z_var.units = "1"
        time_var = ds.createVariable("ocean_time", "f8", ("time",))
        time_var[:] = 0.0
        time_var.units = "seconds since 2000-01-01 00:00:00"
        time_var.calendar = "standard"
        for name, data in (("u_eastward", u), ("v_northward", v)):
            var = ds.createVariable(name, "f8", ("eta", "xi", "time"))
            var[:, :, 0] = data.T
            var.units = "m s-1"
            var.long_name = name
        ds.spherical_harmonic_degree = n
        ds.spherical_harmonic_order = m
        ds.target_peak_velocity_m_s = 2.0

def _diagnostics(u: np.ndarray, v: np.ndarray, lon: np.ndarray,
                 lat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute conservative flux divergence and circulation curl on a C-grid."""
    dlon = lon[1] - lon[0]
    if u.shape[0] == len(lon) - 1:
        # Legacy standalone C-grid layout: u has nx-1 zonal faces and v has
        # nx meridional faces.  The standalone executable uses this layout.
        lat_psi = 0.5 * (lat[:-1] + lat[1:])
        lat_south = lat_psi[:-1]
        lat_north = lat_psi[1:]
        dy_cell = EARTH_RADIUS * (lat_north - lat_south)
        dx_south = EARTH_RADIUS * np.cos(lat_south) * dlon
        dx_north = EARTH_RADIUS * np.cos(lat_north) * dlon
        cell_area = EARTH_RADIUS**2 * dlon * (np.sin(lat_north) - np.sin(lat_south))
        divergence = ((u[1:, 1:-1] - u[:-1, 1:-1]) * dy_cell[None, :]
                      + v[1:-1, 1:] * dx_north[None, :]
                      - v[1:-1, :-1] * dx_south[None, :]) / cell_area[None, :]
        dy_v = EARTH_RADIUS * (lat[1:] - lat[:-1])
        dx_south_curl = EARTH_RADIUS * np.cos(lat[:-1]) * dlon
        dx_north_curl = EARTH_RADIUS * np.cos(lat[1:]) * dlon
        dual_area = EARTH_RADIUS**2 * dlon * (np.sin(lat[1:]) - np.sin(lat[:-1]))
        curl = ((v[1:, :] - v[:-1, :]) * dy_v[None, :]
                + u[:, :-1] * dx_south_curl[None, :]
                - u[:, 1:] * dx_north_curl[None, :]) / dual_area[None, :]
        return divergence, curl
    lat_psi = 0.5 * (lat[:-1] + lat[1:])
    # rho-cell divergence: sum physical face fluxes and divide by the exact
    # spherical cell area, matching calcCGridDivCurl in operators.F90.
    lat_south = lat_psi[:-1]
    lat_north = lat_psi[1:]
    dy_cell = EARTH_RADIUS * (lat_north - lat_south)
    dx_south = EARTH_RADIUS * np.cos(lat_south) * dlon
    dx_north = EARTH_RADIUS * np.cos(lat_north) * dlon
    cell_area = EARTH_RADIUS**2 * dlon * (np.sin(lat_north) - np.sin(lat_south))
    divergence = (
        (u - np.roll(u, 1, axis=0))[:, 1:-1] * dy_cell[None, :]
        + v[:, 1:] * dx_north[None, :]
        - v[:, :-1] * dx_south[None, :]
    ) / cell_area[None, :]

    # psi-corner curl: circulation around each dual cell divided by its area.
    dy_v = EARTH_RADIUS * (lat[1:] - lat[:-1])
    dx_south_curl = EARTH_RADIUS * np.cos(lat[:-1]) * dlon
    dx_north_curl = EARTH_RADIUS * np.cos(lat[1:]) * dlon
    dual_area = EARTH_RADIUS**2 * dlon * (np.sin(lat[1:]) - np.sin(lat[:-1]))
    curl = (
        (np.roll(v, -1, axis=0) - v) * dy_v[None, :]
        + u[:, :-1] * dx_south_curl[None, :]
        - u[:, 1:] * dx_north_curl[None, :]
    ) / dual_area[None, :]
    return divergence, curl


def _relative_l2(actual: np.ndarray, expected: np.ndarray) -> float:
    denominator = max(float(np.linalg.norm(expected.ravel())), 1.0e-30)
    return float(np.linalg.norm((actual - expected).ravel()) / denominator)


def _read_cgrid_field(variable) -> np.ndarray:
    """Read a 2-D C-grid field from either 2-D or single-time 3-D NetCDF."""
    values = np.ma.asarray(variable[:], dtype=float).filled(np.nan)
    dimensions = variable.dimensions
    if values.ndim == 3:
        if values.shape[-1] == 1:
            values = values[..., 0]
            dimensions = dimensions[:-1]
        else:
            values = values[0, ...]
            dimensions = dimensions[1:]
    if dimensions[0].startswith("xi") and dimensions[1].startswith("eta"):
        return values
    return values.T


def _stats(a):
    """Unweighted norms for the analytical fixtures, not the area-weighted A-grid tests."""
    if not np.isfinite(a).all():
        raise ValueError("Nonfinite analytical field")
    return float(np.sqrt(np.mean(a*a))), float(np.max(np.abs(a)))


def _check_split(lon, lat, u, v, parts, layout, plot_dir, tolerance):
    """Measure exactly the constrained velocity samples and plot their physical positions."""
    standalone = layout == "standalone"
    staggered = layout != "A"
    prefix = "" if standalone else "production_"
    x, y = np.rad2deg(lon), np.rad2deg(lat)
    if staggered:
        # Standalone lacks the periodic U seam. Only it omits outer V columns.
        xu = (x[:-1]+x[1:])/2 if standalone else x + (x[1]-x[0])/2
        yv = (y[:-1]+y[1:])/2
        xv = x[1:-1] if standalone else x
        u_index = np.s_[:, 1:-1]
        v_index = np.s_[1:-1, :] if standalone else np.s_[:, :]
        ux, uy, vx, vy = xu, y[1:-1], xv, yv
        dx, dy, cx, cy = xv, y[1:-1], xu, yv
    else:
        ux = vx = dx = cx = x
        uy = vy = dy = cy = y
        u_index = v_index = np.s_[:, :]

    def derivatives(a, b):
        if staggered:
            return _diagnostics(a, b, lon, lat)
        # Optional cell-centered fixture: use spherical flux and circulation
        # derivatives, including the cos(latitude) metric inside d/dlat.
        cosine = np.cos(lat)
        def zonal(f):
            return (np.roll(f, -1, axis=0) - np.roll(f, 1, axis=0)) / (2*(lon[1]-lon[0]))
        div = zonal(a) + np.gradient(b*cosine, lat, axis=1)
        curl = zonal(b) - np.gradient(a*cosine, lat, axis=1)
        return div/(EARTH_RADIUS*cosine), curl/(EARTH_RADIUS*cosine)

    original_div, original_curl = derivatives(u, v)
    metrics = {"peak_velocity_component_m_s": max(_stats(u)[1], _stats(v)[1])}
    def record(name, field):
        rms, peak = _stats(field)
        metrics[prefix + name + "_l2"] = float(np.linalg.norm(field.ravel()))
        metrics[prefix + name + "_rms"] = rms
        metrics[prefix + name + "_max"] = peak
        return rms

    record("input_divergence", original_div)
    record("input_curl", original_curl)
    if parts is None:
        if plot_dir:
            raise ValueError("Decomposed fields are required for plots")
        return metrics
    du, dv, cu, cv = parts
    div, rotational_curl = derivatives(du, dv)
    potential_div, curl = derivatives(cu, cv)
    div_rms = record("divFree_divergence", div)
    curl_rms = record("curlFree_curl", curl)
    record("divFree_curl", rotational_curl)
    record("curlFree_divergence", potential_div)

    u0, v0 = u[u_index], v[v_index]
    ru, rv = (du+cu)[u_index], (dv+cv)[v_index]
    original = np.concatenate((u0.ravel(), v0.ravel()))
    reconstructed = np.concatenate((ru.ravel(), rv.ravel()))
    relative = _relative_l2(reconstructed, original)
    metrics[prefix + "reconstruction_relative_l2"] = relative
    for name, actual, target in (("u", ru, u0), ("v", rv, v0), ("velocity", reconstructed, original)):
        rms, peak = _stats(actual-target)
        metrics[prefix + name + "_difference_rms_m_s"] = rms
        metrics[prefix + name + "_difference_max_m_s"] = peak
        metrics[prefix + name + "_reconstruction_relative_l2"] = _relative_l2(actual, target)
    if standalone:
        metrics["velocity_difference_l2"] = float(np.linalg.norm(reconstructed-original))
        metrics["velocity_difference_relative_l2"] = relative
        metrics["divFree_component_divergence_l2"] = metrics["divFree_divergence_l2"]
        metrics["curlFree_component_curl_l2"] = metrics["curlFree_curl_l2"]

    if plot_dir:
        heading = f"Analytical · {layout} grid · {x.size} × {y.size}"
        velocity_maps(plot_dir / f"{prefix}velocity_reconstruction.png", heading, [
            (ux, uy, u0.T, ru.T, metrics[prefix + "u_difference_rms_m_s"]),
            (vx, vy, v0.T, rv.T, metrics[prefix + "v_difference_rms_m_s"]),
        ])
        derivative_maps(plot_dir / f"{prefix}decomposed_field_diagnostics.png", heading, [
            (dx, dy, original_div.T, div.T, div_rms),
            (cx, cy, original_curl.T, curl.T, curl_rms),
        ], independent=not staggered)
    if not relative <= tolerance:
        raise AssertionError(f"Reconstruction error {relative} exceeds {tolerance}")
    return metrics


def verify_fixture(path, tolerance, plot_dir=None):
    """Read the standalone reference output or check an input-only fixture."""
    with Dataset(path) as ds:
        lon, lat = (np.asarray(ds[name][:]) for name in ("lon_rho", "lat_rho"))
        u, v = (_read_cgrid_field(ds[name]) for name in ("u_eastward", "v_northward"))
        names = ("u_divFree", "v_divFree", "u_curlFree", "v_curlFree")
        parts = None
        if any(name in ds.variables for name in names):
            parts = tuple(_read_cgrid_field(ds[name]) for name in names)
    return _check_split(lon, lat, u, v, parts, "standalone", plot_dir, tolerance)


def verify_production_fixture(input_path, output_path, plot_dir, tolerance):
    """Convert NetCDF records to (longitude, latitude) before computing derivatives."""
    with Dataset(input_path) as ds:
        lon, lat = (np.deg2rad(np.asarray(ds[k][:])) for k in ("lon_rho", "lat_rho"))
        if lon.ndim == 2:
            lon = lon[0, :]
        if lat.ndim == 2:
            lat = lat[:, 0]
        u, v = (_read_cgrid_field(ds[name]) for name in ("u_eastward", "v_northward"))
        layout = "C" if "eta_u" in ds["u_eastward"].dimensions else "A"
    with Dataset(output_path) as ds:
        parts = tuple(_read_cgrid_field(ds[part + "_" + component])
                      for part in ("divFree", "curlFree")
                      for component in ("u_eastward", "v_northward"))
        native = getattr(ds, "discretization", "") == "native_a"
    if native:
        matched = report_native(*(a.T for a in parts), lat, lon[1]-lon[0], EARTH_RADIUS, True)
        if plot_dir:
            native_maps(plot_dir / "production_native_diagnostics.png", "Analytical",
                        np.rad2deg(lon), np.rad2deg(lat), matched)
    return _check_split(lon, lat, u, v, parts, layout, plot_dir, tolerance)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, help="NetCDF file to generate")
    parser.add_argument("--production-input", type=Path, help="Full-code input NetCDF file")
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--production-output", type=Path)
    parser.add_argument("--plot-dir", type=Path)
    parser.add_argument("--nx", type=int, default=256)
    parser.add_argument("--ny", type=int, default=128)
    parser.add_argument("--m", type=int, default=4, help="spherical-harmonic order")
    parser.add_argument("--n", type=int, default=5, help="spherical-harmonic degree")
    parser.add_argument("--grid-type", choices=("A", "C"), default="A")
    parser.add_argument("--tolerance", type=float, default=1.0e-6)
    args = parser.parse_args()

    if args.output:
        generate_fixture(args.output, args.nx, args.ny, args.m, args.n)
        print(f"generated {args.output}")
    if args.production_input and not args.production_output:
        generate_production_fixture(args.production_input, args.nx, args.ny, args.m, args.n, args.grid_type)
        print(f"generated {args.production_input}")
    if args.verify:
        metrics = verify_fixture(args.verify, args.tolerance, args.plot_dir)
        for name, value in metrics.items():
            print(f"{name}={value:.6e}")
    if args.production_output:
        if not args.production_input:
            parser.error("--production-input is required with --production-output")
        metrics = verify_production_fixture(args.production_input, args.production_output, args.plot_dir, args.tolerance)
        for name, value in metrics.items():
            print(f"{name}={value:.6e}")
    if not args.output and not args.verify and not args.production_input:
        parser.error("provide --output, --production-input, and/or --verify")


if __name__ == "__main__":
    main()
