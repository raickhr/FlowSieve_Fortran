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
from pathlib import Path

import numpy as np
from netCDF4 import Dataset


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
    values = np.asarray(variable[:])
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


def verify_fixture(path: Path, tolerance: float) -> dict[str, float]:
    """Verify the analytic C-grid field and any supplied decomposition fields."""
    with Dataset(path) as ds:
        lon = np.asarray(ds.variables["lon_rho"][:])
        lat = np.asarray(ds.variables["lat_rho"][:])
        u = _read_cgrid_field(ds.variables["u_eastward"])
        v = _read_cgrid_field(ds.variables["v_northward"])
        divergence, curl = _diagnostics(u, v, lon, lat)

        result = {
            "input_divergence_l2": float(np.linalg.norm(divergence.ravel())),
            "input_curl_l2": float(np.linalg.norm(curl.ravel())),
            "peak_velocity_component_m_s": float(max(
                np.max(np.abs(u)), np.max(np.abs(v))
            )),
        }

        output_names = {
            "u_divFree": "u_divFree",
            "u_curlFree": "u_curlFree",
            "v_divFree": "v_divFree",
            "v_curlFree": "v_curlFree",
        }
        if all(name in ds.variables for name in output_names.values()):
            u_div_free = _read_cgrid_field(ds.variables[output_names["u_divFree"]])
            u_curl_free = _read_cgrid_field(ds.variables[output_names["u_curlFree"]])
            v_div_free = _read_cgrid_field(ds.variables[output_names["v_divFree"]])
            v_curl_free = _read_cgrid_field(ds.variables[output_names["v_curlFree"]])

            result["u_reconstruction_relative_l2"] = _relative_l2(
                u_div_free[:, 1:-1] + u_curl_free[:, 1:-1], u[:, 1:-1]
            )
            result["v_reconstruction_relative_l2"] = _relative_l2(
                v_div_free[1:-1, :] + v_curl_free[1:-1, :], v[1:-1, :]
            )
            result["reconstruction_relative_l2"] = (
                result["u_reconstruction_relative_l2"]
                + result["v_reconstruction_relative_l2"]
            )

            div_curl_free, curl_curl_free = _diagnostics(u_curl_free, v_curl_free, lon, lat)
            div_div_free, curl_div_free = _diagnostics(u_div_free, v_div_free, lon, lat)
            result["curlFree_divergence_l2"] = float(np.linalg.norm(div_curl_free.ravel()))
            result["divFree_curl_l2"] = float(np.linalg.norm(curl_div_free.ravel()))
            result["divFree_divergence_l2"] = float(np.linalg.norm(div_div_free.ravel()))
            result["curlFree_curl_l2"] = float(np.linalg.norm(curl_curl_free.ravel()))

            if result["reconstruction_relative_l2"] > tolerance:
                raise AssertionError("C-grid reconstruction exceeds tolerance")

        return result


def verify_production_fixture(input_path: Path, output_path: Path, plot_dir: Path | None,
                              tolerance: float) -> dict[str, float]:
    """Verify the unfiltered Helmholtz output written by FlowSieve Fortran."""
    with Dataset(input_path) as ds:
        lon = np.deg2rad(np.asarray(ds.variables["lon_rho"][:]))
        lat = np.deg2rad(np.asarray(ds.variables["lat_rho"][:]))
        if lon.ndim == 2:
            lon = lon[0, :]
        if lat.ndim == 2:
            lat = lat[:, 0]
        is_cgrid = len(ds.variables["u_eastward"].dimensions) == 3 and "eta_u" in ds.variables["u_eastward"].dimensions
        u = np.asarray(ds.variables["u_eastward"][:, :, 0]).T
        v = np.asarray(ds.variables["v_northward"][:, :, 0]).T
    with Dataset(output_path) as ds:
        # FlowSieve writes output variables as (time, eta, xi); use the
        # requested time record and transpose back to the internal (xi, eta)
        # layout used by the diagnostics and plots.
        u_div = np.asarray(ds.variables["divFree_u_eastward"][0, :, :]).T
        u_curl = np.asarray(ds.variables["curlFree_u_eastward"][0, :, :]).T
        v_div = np.asarray(ds.variables["divFree_v_northward"][0, :, :]).T
        v_curl = np.asarray(ds.variables["curlFree_v_northward"][0, :, :]).T
    u_reconstructed = u_div + u_curl
    v_reconstructed = v_div + v_curl
    # The standalone C-grid system intentionally solves only constrained
    # interior faces.  Match that definition here; the outer u/v face rows
    # have no corresponding LSQR equations and are not a reconstruction
    # accuracy measure.
    if is_cgrid:
            # Global C-grid u rows exactly at the poles are not part of the
            # tangent-plane solve; retain all longitudes but exclude only
            # those two singular latitude rows from reconstruction metrics.
            u_error = (u_reconstructed - u)[:, 1:-1]
            v_error = v_reconstructed - v
            u_reference = u[:, 1:-1]
            v_reference = v
    else:
        u_error = u_reconstructed - u
        v_error = v_reconstructed - v
        u_reference = u
        v_reference = v
    difference = np.concatenate((u_error.ravel(), v_error.ravel()))
    original = np.concatenate((u_reference.ravel(), v_reference.ravel()))
    relative = float(np.linalg.norm(difference) / max(np.linalg.norm(original), 1.0e-30))
    difference_rms = float(np.sqrt(np.mean(difference ** 2)))
    difference_max = float(np.max(np.abs(difference)))
    u_rms = float(np.sqrt(np.mean(u_error ** 2)))
    v_rms = float(np.sqrt(np.mean(v_error ** 2)))
    u_max = float(np.max(np.abs(u_error)))
    v_max = float(np.max(np.abs(v_error)))
    dlon = lon[1] - lon[0]
    dlat = lat[1] - lat[0]
    if is_cgrid:
        # C-grid diagnostics are evaluated at rho-cell interiors for
        # divergence and at psi corners for curl.
        lat_rho = lat[1:-1]
        lat_psi = 0.5 * (lat[:-1] + lat[1:])

        def diagnostics(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            # Use the same conservative edge-flux/circulation operator as
            # the standalone verification path and operators.F90.
            return _diagnostics(x, y, lon, lat)
    else:
        dx = EARTH_RADIUS * np.cos(lat)[None, :] * dlon

        def diagnostics(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            divergence = (np.roll(x, -1, axis=0) - np.roll(x, 1, axis=0)) / (2.0 * dx)
            divergence += np.gradient(y, dlat, axis=1) / EARTH_RADIUS
            curl = (np.roll(y, -1, axis=0) - np.roll(y, 1, axis=0)) / (2.0 * dx)
            curl -= np.gradient(x * np.cos(lat)[None, :], dlat, axis=1) / (EARTH_RADIUS * np.cos(lat)[None, :])
            return divergence, curl
    div_original, curl_original = diagnostics(u, v)
    div_div, _ = diagnostics(u_div, v_div)
    _, curl_curl = diagnostics(u_curl, v_curl)
    metrics = {
        "production_reconstruction_relative_l2": relative,
        "production_velocity_difference_rms_m_s": difference_rms,
        "production_velocity_difference_max_m_s": difference_max,
        "production_u_difference_rms_m_s": u_rms,
        "production_u_difference_max_m_s": u_max,
        "production_v_difference_rms_m_s": v_rms,
        "production_v_difference_max_m_s": v_max,
        "production_divFree_divergence_l2": float(np.linalg.norm(div_div.ravel())),
        "production_curlFree_curl_l2": float(np.linalg.norm(curl_curl.ravel())),
    }
    if plot_dir is not None:
        import cmocean
        import matplotlib.pyplot as plt
        from matplotlib.colors import TwoSlopeNorm

        def symmetric_norm(field: np.ndarray) -> TwoSlopeNorm:
            """Use the smaller signed peak for a symmetric, zero-centered scale.

            The larger peak is intentionally clipped so that weak signed
            structure remains visible on the same symmetric scale.
            """
            finite = field[np.isfinite(field)]
            if finite.size == 0:
                limit = np.finfo(float).eps
            else:
                positive_limit = max(float(np.max(finite)), 0.0)
                negative_limit = max(float(-np.min(finite)), 0.0)
                limit = min(positive_limit, negative_limit)
                if limit <= np.finfo(float).eps:
                    limit = max(positive_limit, negative_limit, np.finfo(float).eps)
            return TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)

        def rms_norm(rms: float) -> TwoSlopeNorm:
            """Use plus/minus ten RMS as the colorbar limits for an error field."""
            limit = max(10.0 * float(rms), np.finfo(float).eps)
            return TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)

        plot_dir.mkdir(parents=True, exist_ok=True)
        if is_cgrid:
            u_lon, u_lat = lon, lat
            v_lon, v_lat = lon, lat[:-1]
            div_lon, div_lat = lon, lat[1:-1]
            curl_lon, curl_lat = lon, 0.5 * (lat[:-1] + lat[1:])
        else:
            u_lon = v_lon = lon
            u_lat = v_lat = lat
            div_lon = curl_lon = lon
            div_lat = curl_lat = lat
        figure, axes = plt.subplots(2, 3, figsize=(18, 10), constrained_layout=True)
        for row, values, component, xcoord, ycoord, rms, maximum in ((axes[0], (u, u_reconstructed, u_reconstructed-u), "u", u_lon, u_lat, u_rms, u_max),
                                                                      (axes[1], (v, v_reconstructed, v_reconstructed-v), "v", v_lon, v_lat, v_rms, v_max)):
            titles = (f"Original {component}", f"Reconstructed {component}",
                      f"Difference {component}\nRMS={rms:.3e}, max={maximum:.3e} m/s")
            component_norm = symmetric_norm(values[0])
            for panel_index, (axis, field, title) in enumerate(zip(row, values, titles)):
                # Use the original component's scale for both original and
                # reconstructed panels; differences retain their RMS scale.
                norm = rms_norm(rms) if panel_index == 2 else component_norm
                image = axis.pcolormesh(np.rad2deg(xcoord), np.rad2deg(ycoord), field.T, shading="auto", cmap=cmocean.cm.balance, norm=norm)
                figure.colorbar(image, ax=axis, extend="both")
                axis.set_title(title)
                axis.set_xlabel("longitude (degrees)")
                axis.set_ylabel("latitude (degrees)")
        figure.savefig(plot_dir / "production_velocity_reconstruction.png", dpi=150)
        plt.close(figure)
        figure, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
        diagnostic_panels = (
            (axes[0], (div_original, div_div),
             ("Original divergence", "divFree divergence"), div_lon, div_lat),
            (axes[1], (curl_original, curl_curl),
             ("Original curl", "curlFree curl"), curl_lon, curl_lat),
        )
        for row, fields, titles, xcoord, ycoord in diagnostic_panels:
            for axis, field, title in zip(row, fields, titles):
                norm = symmetric_norm(field)
                image = axis.pcolormesh(np.rad2deg(xcoord), np.rad2deg(ycoord), field.T, shading="auto", cmap=cmocean.cm.balance, norm=norm)
                figure.colorbar(image, ax=axis, extend="both")
                axis.set_title(title)
                axis.set_xlabel("longitude (degrees)")
                axis.set_ylabel("latitude (degrees)")
        figure.savefig(plot_dir / "production_decomposed_diagnostics.png", dpi=150)
        plt.close(figure)
    if relative > tolerance:
        raise AssertionError(f"production reconstruction exceeds tolerance: {relative}")
    return metrics


def _rho_speed(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Interpolate staggered velocity components to interior rho cells."""
    u_rho = 0.5 * (u[:-1, 1:-1] + u[1:, 1:-1])
    v_rho = 0.5 * (v[1:-1, :-1] + v[1:-1, 1:])
    return np.hypot(u_rho, v_rho)


def plot_summary(path: Path, plot_dir: Path) -> dict[str, float]:
    """Write the requested velocity and decomposed-field summary figures."""
    import cmocean
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    plot_dir.mkdir(parents=True, exist_ok=True)
    with Dataset(path) as ds:
        lon = np.asarray(ds.variables["lon_rho"][:])
        lat = np.asarray(ds.variables["lat_rho"][:])
        if lon.ndim == 2:
            lon = lon[:, 0]
        if lat.ndim == 2:
            lat = lat[0, :]
        u = _read_cgrid_field(ds.variables["u_eastward"])
        v = _read_cgrid_field(ds.variables["v_northward"])
        u_div_free = _read_cgrid_field(ds.variables["u_divFree"])
        u_curl_free = _read_cgrid_field(ds.variables["u_curlFree"])
        v_div_free = _read_cgrid_field(ds.variables["v_divFree"])
        v_curl_free = _read_cgrid_field(ds.variables["v_curlFree"])

    u_reconstructed = u_div_free + u_curl_free
    v_reconstructed = v_div_free + v_curl_free
    u_difference = u_reconstructed - u
    v_difference = v_reconstructed - v
    u_difference_interior = u_difference[:, 1:-1]
    v_difference_interior = v_difference[1:-1, :]
    difference_l2 = float(np.sqrt(
        np.sum(u_difference_interior**2) + np.sum(v_difference_interior**2)
    ))
    original_l2 = float(np.sqrt(
        np.sum(u[:, 1:-1]**2) + np.sum(v[1:-1, :]**2)
    ))
    difference_relative_l2 = difference_l2 / max(original_l2, 1.0e-30)
    difference_rms = float(np.sqrt(np.mean(np.concatenate((
        u_difference_interior.ravel(), v_difference_interior.ravel()
    )) ** 2)))
    difference_max = float(max(
        np.max(np.abs(u_difference_interior)),
        np.max(np.abs(v_difference_interior)),
    ))

    u_l2 = float(np.linalg.norm(u_difference_interior.ravel()))
    u_relative_l2 = u_l2 / max(float(np.linalg.norm(u[:, 1:-1].ravel())), 1.0e-30)
    u_max = float(np.max(np.abs(u_difference_interior)))
    u_rms = float(np.sqrt(np.mean(u_difference_interior ** 2)))
    v_l2 = float(np.linalg.norm(v_difference_interior.ravel()))
    v_relative_l2 = v_l2 / max(float(np.linalg.norm(v[1:-1, :].ravel())), 1.0e-30)
    v_max = float(np.max(np.abs(v_difference_interior)))
    v_rms = float(np.sqrt(np.mean(v_difference_interior ** 2)))

    def symmetric_norm(field: np.ndarray) -> TwoSlopeNorm:
        """Use the lower signed peak for a symmetric diagnostic scale."""
        finite = field[np.isfinite(field)]
        if finite.size == 0:
            limit = np.finfo(float).eps
        else:
            positive_limit = max(float(np.max(finite)), 0.0)
            negative_limit = max(float(-np.min(finite)), 0.0)
            limit = min(positive_limit, negative_limit)
            if limit <= np.finfo(float).eps:
                limit = max(positive_limit, negative_limit, np.finfo(float).eps)
        return TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)

    def rms_norm(rms: float) -> TwoSlopeNorm:
        """Use plus/minus ten RMS as the colorbar limits for an error field."""
        limit = max(10.0 * float(rms), np.finfo(float).eps)
        return TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)

    # The standalone solve does not constrain u on the two polar boundary
    # rows or v on the two longitudinal boundary columns.  Exclude those
    # unconstrained values from the velocity plots so they cannot dominate
    # the color scale or be mistaken for physical reconstruction values.
    u_lon, u_lat = 0.5 * (lon[:-1] + lon[1:]), lat[1:-1]
    v_lon, v_lat = lon[1:-1], 0.5 * (lat[:-1] + lat[1:])
    figure, axes = plt.subplots(2, 3, figsize=(18, 10), constrained_layout=True)
    panels = (
        (axes[0], (u, u_reconstructed, u_difference), "u", u_lon, u_lat, u_l2, u_relative_l2, u_rms, u_max),
        (axes[1], (v, v_reconstructed, v_difference), "v", v_lon, v_lat, v_l2, v_relative_l2, v_rms, v_max),
    )
    for row, values, component, x, y, l2, relative_l2, rms, maximum in panels:
        titles = (
            f"Original {component}",
            f"Reconstructed {component}",
            f"{component} difference\nRMS={rms:.3e}, max={maximum:.3e} m/s",
        )
        component_norm = symmetric_norm(values[0])
        for panel_index, (axis, field, title) in enumerate(zip(row, values, titles)):
            # Keep reconstructed u/v directly comparable with their original
            # component by reusing the original field's color limits.
            norm = rms_norm(rms) if panel_index == 2 else component_norm
            image = axis.pcolormesh(
                np.rad2deg(x), np.rad2deg(y),
                field[:, 1:-1].T if component == "u" else field[1:-1, :].T,
                shading="auto", cmap=cmocean.cm.balance, norm=norm,
            )
            figure.colorbar(
                image, ax=axis, label=f"{component} (m s$^{{-1}}$)",
                extend="both",
            )
            axis.set_title(title)
            axis.set_xlabel("longitude (degrees)")
            axis.set_ylabel("latitude (degrees)")
    figure.savefig(plot_dir / "velocity_reconstruction.png", dpi=150)
    plt.close(figure)

    div_original, curl_original = _diagnostics(u, v, lon, lat)
    div_div_free, _ = _diagnostics(u_div_free, v_div_free, lon, lat)
    _, curl_curl_free = _diagnostics(u_curl_free, v_curl_free, lon, lat)
    divergence_l2 = float(np.linalg.norm(div_div_free.ravel()))
    curl_l2 = float(np.linalg.norm(curl_curl_free.ravel()))

    div_lon, div_lat = lon[1:-1], lat[1:-1]
    curl_lon, curl_lat = 0.5 * (lon[:-1] + lon[1:]), 0.5 * (lat[:-1] + lat[1:])
    figure, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    diagnostic_panels = (
        (axes[0], (div_original, div_div_free),
         ("Original divergence", "divFree divergence"), div_lon, div_lat),
        (axes[1], (curl_original, curl_curl_free),
         ("Original curl", "curlFree curl"), curl_lon, curl_lat),
    )
    for row, fields, titles, xcoord, ycoord in diagnostic_panels:
        for axis, field, title in zip(row, fields, titles):
            image = axis.pcolormesh(
                np.rad2deg(xcoord), np.rad2deg(ycoord), field.T,
                shading="auto", cmap=cmocean.cm.balance, norm=symmetric_norm(field)
            )
            figure.colorbar(image, ax=axis, label="diagnostic (s$^{-1}$)", extend="both")
            axis.set_xlabel("longitude (degrees)")
            axis.set_ylabel("latitude (degrees)")
            axis.set_title(title)
    figure.savefig(plot_dir / "decomposed_field_diagnostics.png", dpi=150)
    plt.close(figure)

    return {
        "velocity_difference_l2": difference_l2,
        "velocity_difference_relative_l2": difference_relative_l2,
        "velocity_difference_rms_m_s": difference_rms,
        "velocity_difference_max_m_s": difference_max,
        "u_difference_rms_m_s": u_rms,
        "u_difference_max_m_s": u_max,
        "v_difference_rms_m_s": v_rms,
        "v_difference_max_m_s": v_max,
        "divFree_component_divergence_l2": divergence_l2,
        "curlFree_component_curl_l2": curl_l2,
    }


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
        metrics = verify_fixture(args.verify, args.tolerance)
        for name, value in metrics.items():
            print(f"{name}={value:.6e}")
        if args.plot_dir:
            plot_metrics = plot_summary(args.verify, args.plot_dir)
            for name, value in plot_metrics.items():
                print(f"{name}={value:.6e}")
            print(f"plots written to {args.plot_dir}")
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
