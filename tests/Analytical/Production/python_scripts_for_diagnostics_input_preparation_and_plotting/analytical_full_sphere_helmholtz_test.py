#!/usr/bin/env python3
"""Generate and verify full-sphere A- and C-grid Helmholtz fixtures.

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
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "common/python_scripts"))
from diagnostic_plots import case_heading, component_maps, derivative_maps, velocity_maps
from helmholtz_diagnostics import (
    RADIUS as EARTH_RADIUS, centered_derivatives, diagnose_velocity, face_derivatives,
    face_axis, print_summary_table, solver_faces, weighted_stats, _table_groups,
    _interpolate_faces_to_centers,
)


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


def _analytic_fields(coords: dict[str, np.ndarray], m: int, n: int):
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
    cos_lat = np.cos(coords["lat_rho"])
    cos_lat_safe = np.where(np.abs(cos_lat) > 1.0e-12, cos_lat, 1.0)
    cu = -(np.roll(phi_rho, -1, axis=0) - phi_rho) / (
        EARTH_RADIUS * cos_lat_safe[None, :] * dlon
    )
    cu[:, [0, -1]] = 0.0
    du = np.zeros_like(cu)
    du[:, 1:-1] = (psi_psi[:, 1:] - psi_psi[:, :-1]) / (EARTH_RADIUS * dlat)
    cv = -(phi_rho[:, 1:] - phi_rho[:, :-1]) / (EARTH_RADIUS * dlat)
    dv = -(
        psi_psi - np.roll(psi_psi, 1, axis=0)
    ) / (
        EARTH_RADIUS
        * np.cos(coords["lat_psi"])[None, :]
        * dlon
    )

    # Normalize the discrete C-grid velocity to a target peak component speed
    # of approximately 2 m/s.  This keeps the field physically sized while
    # preserving the exact discrete divergence/curl construction.
    u, v = cu + du, cv + dv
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
        "parts": (du, dv, cu, cv),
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


COMPONENTS = ("u_eastward", "v_northward")
PART_NAMES = tuple(part + "_" + name for part in ("divFree", "curlFree") for name in COMPONENTS)


def _write_production_field(var, field):
    """Write (x, y) data with the periodic seam and masked outer V rows."""
    if "xi_u" in var.dimensions:
        var[:, 1:, 0] = field.T
        var[:, 0, 0] = field[-1, :]
    elif "eta_v" in var.dimensions:
        var[1:-1, :, 0] = field.T
    else:
        var[:, :, 0] = field.T


def _save_reference(ds, parts, scale):
    """Store the manufactured split independently of the fitted potentials."""
    for name, field in zip(PART_NAMES, parts):
        dims = ds[name.split("_", 1)[1]].dimensions
        var = ds.createVariable("exact_" + name, "f8", dims)
        _write_production_field(var, field * scale)
        var.units = "m s-1"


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
            ds.createDimension("xi_u", nx + 1)
            ds.createDimension("eta_v", ny + 1)
            ds.createDimension("xi_v", nx)
            ds.createDimension("s_rho", 1)
            ds.createDimension("ocean_time", 1)
            for name, data in (("lon_rho", np.rad2deg(lon_rho).T), ("lat_rho", np.rad2deg(lat_rho).T)):
                var = ds.createVariable(name, "f8", ("eta", "xi"))
                var[:] = data
                var.units = "degrees"
            for name, values, dimension in (
                ("lon_u", face_axis(coords["lon_rho"]), "xi_u"),
                ("lat_u", coords["lat_u"], "eta_u"),
                ("lon_v", coords["lon_v"], "xi_v"),
                ("lat_v", face_axis(coords["lat_rho"], polar=True), "eta_v"),
            ):
                var = ds.createVariable(name, "f8", (dimension,))
                var[:] = np.rad2deg(values)
                var.units = "degrees"
            z_var = ds.createVariable("s_rho", "f8", ("s_rho",))
            z_var[:] = 0.0
            z_var.units = "1"
            time_var = ds.createVariable("ocean_time", "f8", ("ocean_time",))
            time_var[:] = 0.0
            time_var.units = "seconds since 2000-01-01 00:00:00"
            time_var.calendar = "standard"
            u_var = ds.createVariable("u_eastward", "f8", ("eta_u", "xi_u", "ocean_time"))
            v_var = ds.createVariable("v_northward", "f8", ("eta_v", "xi_v", "ocean_time"))
            _write_production_field(u_var, fields["u"])
            _write_production_field(v_var, fields["v"])
            u_var.units = v_var.units = "m s-1"
            u_var.long_name = "eastward velocity"
            v_var.long_name = "northward velocity"
            ds.grid_type = "C"
            ds.spherical_harmonic_degree = n
            ds.spherical_harmonic_order = m
            _save_reference(ds, fields["parts"], fields["velocity_scale"])
        return

    lon = np.linspace(0.0, 2.0 * np.pi, nx, endpoint=False)
    lat = np.linspace(-0.5 * np.pi, 0.5 * np.pi, ny)
    lon2d, lat2d = np.meshgrid(lon, lat, indexing="ij")
    legendre = _associated_legendre(n, m, np.sin(lat2d))
    phi = legendre * np.cos(m * lon2d)
    psi = legendre * np.sin(m * lon2d)
    dlon = lon[1] - lon[0]
    dlat = lat[1] - lat[0]
    # Mirror the two potentials at the first and last fitted rows just as
    # the centered operator does. The poles themselves are not fitted.
    phi[:, 0], phi[:, -1] = phi[:, 1], -phi[:, -2]
    psi[:, 0], psi[:, -1] = -psi[:, 1], psi[:, -2]
    dx = EARTH_RADIUS * np.cos(lat2d) * dlon
    dy = EARTH_RADIUS * dlat
    cu = -(np.roll(phi, -1, axis=0) - np.roll(phi, 1, axis=0)) / (2 * dx)
    cv = -(np.roll(phi, -1, axis=1) - np.roll(phi, 1, axis=1)) / (2 * dy)
    du = (np.roll(psi, -1, axis=1) - np.roll(psi, 1, axis=1)) / (2 * dy)
    dv = -(np.roll(psi, -1, axis=0) - np.roll(psi, 1, axis=0)) / (2 * dx)
    for field in (du, dv, cu, cv):
        field[:, [0, -1]] = 0.0
    u, v = cu + du, cv + dv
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
        ds.createDimension("ocean_time", 1)
        lon_var = ds.createVariable("lon_rho", "f8", ("eta", "xi"))
        lat_var = ds.createVariable("lat_rho", "f8", ("eta", "xi"))
        lon_var[:, :] = np.rad2deg(lon2d.T)
        lat_var[:, :] = np.rad2deg(lat2d.T)
        lon_var.units = "degrees_east"
        lat_var.units = "degrees_north"
        z_var = ds.createVariable("s_rho", "f8", ("s_rho",))
        z_var[:] = 0.0
        z_var.units = "1"
        time_var = ds.createVariable("ocean_time", "f8", ("ocean_time",))
        time_var[:] = 0.0
        time_var.units = "seconds since 2000-01-01 00:00:00"
        time_var.calendar = "standard"
        for name, data in (("u_eastward", u), ("v_northward", v)):
            var = ds.createVariable(name, "f8", ("eta", "xi", "ocean_time"))
            var[:, :, 0] = data.T
            var.units = "m s-1"
            var.long_name = name
        ds.spherical_harmonic_degree = n
        ds.spherical_harmonic_order = m
        ds.target_peak_velocity_m_s = 2.0
        ds.grid_type = "A"
        _save_reference(ds, (du, dv, cu, cv), scale)


def _diagnostics(u: np.ndarray, v: np.ndarray, lon: np.ndarray,
                 lat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute conservative flux divergence and circulation curl on a C-grid."""
    dlon = lon[1] - lon[0]
    periodic = u.shape[0] == len(lon)
    div, curl, _, _ = face_derivatives(u.T, v.T, lat, dlon, periodic=periodic)
    return div.T, curl.T


def _relative_l2(actual: np.ndarray, expected: np.ndarray) -> float:
    denominator = max(float(np.linalg.norm(expected.ravel())), 1.0e-30)
    return float(np.linalg.norm((actual - expected).ravel()) / denominator)


def _read_cgrid_field(variable) -> np.ndarray:
    """Read a 2-D C-grid field from either 2-D or single-time 3-D NetCDF."""
    values = np.ma.asarray(variable[:], dtype=float)
    dimensions = variable.dimensions
    if values.ndim == 3:
        if values.shape[-1] == 1:
            values = values[..., 0]
            dimensions = dimensions[:-1]
        else:
            values = values[0, ...]
            dimensions = dimensions[1:]
    if dimensions[0].startswith("xi") and dimensions[1].startswith("eta"):
        values = values.T
    ds = variable.group()
    # The independent standalone fixture uses compact nonperiodic faces.
    if "ocean_time" in ds.dimensions:
        shape = (ds["lat_rho"].shape[0], ds["lon_rho"].shape[-1])
        if dimensions[-1] in ("lon_u", "xi_u"):
            values = solver_faces(values, shape, "u", periodic=True, check_edges=True)
        elif dimensions[0] in ("lat_v", "eta_v"):
            values = solver_faces(values, shape, "v", periodic=True, check_edges=True)
    return values.filled(np.nan).T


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
        uy = vy = y[1:-1]
        dy = cy = y[2:-2]
        u_index = v_index = np.s_[:, 1:-1]

    def derivatives(a, b):
        if staggered:
            return _diagnostics(a, b, lon, lat)
        div, curl, _, _ = centered_derivatives(a.T, b.T, lat, lon[1]-lon[0], periodic=True)
        return div.T, curl.T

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
    metrics["_table_groups"] = _table_groups(
        (u[u_index], v[v_index]),
        (du[u_index], dv[v_index]),
        (cu[u_index], cv[v_index]), {
            "finite volume" if staggered else "conservative FD":
                (original_div, original_curl, div, rotational_curl,
                 potential_div, curl, None, None),
        })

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
        component_maps(plot_dir / f"{prefix}helmholtz_components.png", heading, [
            (ux, uy, du[u_index].T, cu[u_index].T),
            (vx, vy, dv[v_index].T, cv[v_index].T),
        ])
        derivative_maps(plot_dir / f"{prefix}decomposed_field_diagnostics.png", heading, [
            (dx, dy, original_div.T, div.T, div_rms),
            (cx, cy, original_curl.T, curl.T, curl_rms),
        ])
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
    """Verify the transfer, discrete split and reconstruction on the actual solve grid."""
    with Dataset(input_path) as src, Dataset(output_path) as dst:
        x, y = (np.asarray(src[k][:]) for k in ("lon_rho", "lat_rho"))
        if x.ndim == 2:
            x = x[0, :]
        if y.ndim == 2:
            y = y[:, 0]
        u, v = (_read_cgrid_field(src[name]) for name in COMPONENTS)
        layout = "C" if v.shape[1] == len(y) - 1 else "A"
        if layout != dst.input_grid:
            raise ValueError("Input grid disagrees with the solver")
        staggered = dst.output_grid == "C"
        if staggered:
            for name, axis in (("lon_u", x), ("lat_v", y)):
                expected_axis = face_axis(axis, polar=name == "lat_v")
                np.testing.assert_allclose(dst[name][:], expected_axis, atol=1e-10, rtol=0)
            uf, vf = (_read_cgrid_field(dst["input_" + name]) for name in COMPONENTS)
            if layout == "C":
                np.testing.assert_array_equal(uf, u)
                np.testing.assert_array_equal(vf, v)
            elif dst.velocity_interpolation_order == 2:
                np.testing.assert_allclose(uf, (u + np.roll(u, -1, axis=0)) / 2, atol=1e-14)
                np.testing.assert_allclose(vf, (v[:, 1:] + v[:, :-1]) / 2, atol=1e-14)
            u, v = uf, vf
        elif layout == "C":
            # Compare C -> A against independently centered native face data.
            # The polar rows use the nearest V face and are excluded from the fit.
            uc, vc = _interpolate_faces_to_centers(u.T, v.T, periodic=True)
            vc[[0, -1]] = v[:, [0, -1]].T
            u, v = uc.T, vc.T
        parts = tuple(_read_cgrid_field(dst[k]) for k in PART_NAMES)
        title = f"Analytical · {len(x)} × {len(y)}"
        if "spherical_harmonic_order" in src.ncattrs():
            title += f" · m={src.spherical_harmonic_order}, n={src.spherical_harmonic_degree}"
        heading = case_heading(title, dst)
        # Keep the original unweighted production regression in addition to
        # the area-weighted results shared with ERA5 and ROMS.
        legacy = _check_split(np.deg2rad(x), np.deg2rad(y), u, v, parts, dst.output_grid, None, tolerance)
        legacy.pop("peak_velocity_component_m_s")
        du, dv, cu, cv = parts
        metrics = diagnose_velocity(x, y, (u.T, v.T), (du.T, dv.T), (cu.T, cv.T),
                                    staggered=staggered, periodic=True, heading=heading, plot_dir=plot_dir)
        if not metrics["reconstruction_relative_l2"] <= tolerance:
            raise AssertionError("Area-weighted reconstruction exceeded tolerance")
        # Interpolating the A-grid split does not preserve its discrete
        # divergence and curl, so it is not a reference split for A → C.
        if layout == dst.output_grid and "exact_" + PART_NAMES[0] in src.variables:
            for name, actual in zip(PART_NAMES, parts):
                expected = _read_cgrid_field(src["exact_" + name])
                if actual.shape[1] == len(y):
                    error = (actual - expected)[:, 1:-1]
                    rows = y[1:-1]
                else:
                    error = actual - expected
                    rows = (y[:-1] + y[1:]) / 2
                rms, peak = weighted_stats(error, np.cos(np.deg2rad(rows)))
                legacy[name + "_reference_rms_m_s"] = rms
                legacy[name + "_reference_max_m_s"] = peak
                if not peak <= tolerance * metrics["peak_velocity_component_m_s"]:
                    raise AssertionError(f"{name} differs from the manufactured split by {peak} m/s")
    # Keep the historical production_* regression fields while also exposing
    # the shared area-weighted metrics used by the notebook-style summary.
    legacy.update(metrics)
    return legacy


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
        print_summary_table("Analytical standalone", [("standalone", metrics)])
    if args.production_output:
        if not args.production_input:
            parser.error("--production-input is required with --production-output")
        metrics = verify_production_fixture(args.production_input, args.production_output, args.plot_dir, args.tolerance)
        with Dataset(args.production_output) as ds:
            mode = f"{ds.input_grid} → {ds.output_grid}"
        print_summary_table("Analytical production", [(mode, metrics)])
    if not args.output and not args.verify and not args.production_input:
        parser.error("provide --output, --production-input, and/or --verify")


if __name__ == "__main__":
    main()
