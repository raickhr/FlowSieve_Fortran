"""Diagnostics and plots for the production ERA5 u10/v10 test."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

# These entry points also run by absolute path from isolated case directories.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from diagnostic_plots import ERA5_LIMITS, case_heading
from helmholtz_diagnostics import diagnose_velocity


def _read_field(variable, time_index: int = 0) -> np.ndarray:
    """Return one center or face field in (latitude, longitude) order."""
    values = np.ma.asarray(variable[:], dtype=float).filled(np.nan)
    if values.ndim == 3:
        values = values[time_index, :, :]
    if values.ndim != 2:
        raise ValueError(f"expected a 2-D or time-varying 2-D field, got {values.shape}")
    return values


def main() -> None:
    """Compare the first ERA5 record to the saved decomposition and optionally plot it."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plot-dir", type=Path, help="Omit to print metrics only, without regenerating plots.")
    args = parser.parse_args()

    with Dataset(args.input) as ds:
        lon = np.asarray(ds["longitude"][:], dtype=float)
        lat = np.asarray(ds["latitude"][:], dtype=float)
        u = _read_field(ds.variables["u10"])
        v = _read_field(ds.variables["v10"])

    with Dataset(args.output) as ds:
        heading = case_heading("ERA5 · 10 m wind", ds)
        limits = ERA5_LIMITS[ds.output_grid]
        staggered = ds.output_grid == "C"
        if staggered:
            uf, vf = (_read_field(ds["input_" + name]) for name in ("u10", "v10"))
            if ds.input_grid == "C":
                np.testing.assert_array_equal(uf, u)
                np.testing.assert_array_equal(vf, v)
            elif ds.velocity_interpolation_order == 2:
                np.testing.assert_allclose(uf, (u + np.roll(u, -1, axis=1)) / 2)
                np.testing.assert_allclose(vf, (v[1:, :] + v[:-1, :]) / 2)
            u, v = uf, vf
        elif ds.discretization != "centered_a":
            raise ValueError("Expected conservative centered A-grid output")
        u_div = _read_field(ds.variables["divFree_u10"])
        u_curl = _read_field(ds.variables["curlFree_u10"])
        v_div = _read_field(ds.variables["divFree_v10"])
        v_curl = _read_field(ds.variables["curlFree_v10"])

    if not all(np.isfinite(a).all() for a in (u, v, u_div, u_curl, v_div, v_curl)):
        raise ValueError("Unexpected nonfinite wind in the global ERA5 test")

    diagnose_velocity(lon, lat, (u, v), (u_div, v_div), (u_curl, v_curl),
                      staggered=staggered, periodic=True, heading=heading, plot_dir=args.plot_dir,
                      limits=limits)


if __name__ == "__main__":
    main()
