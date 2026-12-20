"""Generate or verify a small ERA5-layout solve with a known Helmholtz split.

Use separate generation/verification invocations so Conda never launches MPI.
The manufactured fields vanish near the polar closures, but include periodic
checkerboard content that a centered derivative or midpoint average loses.
"""
import argparse
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

from native_a_diagnostics import compatible_errors


def fixture():
    """Apply the biased operators as sums of centered and fourth differences."""
    nx, ny = 96, 49
    lon = np.arange(nx) * 360 / nx
    lat = np.linspace(-90, 90, ny)
    x, y = np.deg2rad(lon), np.deg2rad(lat[:, None])
    window = np.maximum(np.cos(2*y), 0)**5
    alternating = (-1.)**np.arange(nx)
    phi = 1.e6 * window * (np.cos(3*x) + 0.05 * alternating)
    psi = 1.e6 * window * (np.sin(5*x) - 0.03 * alternating)
    dx = 6370000 * np.cos(y) * (2*np.pi / nx)
    dy = 6370000 * np.pi / (ny-1)

    def derivative(a, axis, sign):
        left2, left, right, right2 = (np.roll(a, k, axis) for k in (2, 1, -1, -2))
        centered = (left2 - 8*left + 8*right - right2) / 12
        fourth = (left2 - 4*left + 6*a - 4*right + right2) / 12
        return centered - sign * fourth

    return lon, lat, {
        "curlFree_u10": -derivative(phi, 1, 1) / dx,
        "curlFree_v10": -derivative(phi, 0, 1) / dy,
        "divFree_u10": derivative(psi, 0, -1) / dy,
        "divFree_v10": -derivative(psi, 1, -1) / dx,
    }


def generate(path):
    """Write one descending-latitude record without replacing existing data."""
    lon, lat, fields = fixture()
    path.parent.mkdir(parents=True, exist_ok=True)
    with Dataset(path, "w", clobber=False) as ds:
        for name, values, units in (("longitude", lon, "degrees_east"),
                                    ("latitude", lat[::-1], "degrees_north"),
                                    ("valid_time", [0], "seconds since 1970-01-01")):
            ds.createDimension(name, len(values))
            var = ds.createVariable(name, "f8", (name,))
            var[:] = values
            var.units = units
            var.long_name = name
        ds["valid_time"].calendar = "standard"
        for name in ("u10", "v10"):
            var = ds.createVariable(name, "f8", ("valid_time", "latitude", "longitude"))
            var[0] = (fields["curlFree_"+name] + fields["divFree_"+name])[::-1]
            var.units = "m s-1"
            var.long_name = name


def verify(path):
    """Check each recovered part independently, not just their sum."""
    lon, lat, expected = fixture()
    with Dataset(path) as ds:
        if ds.discretization != "native_a":
            raise ValueError("Expected native_a output")
        result = {k: ds[k][0, ::-1, :].filled(np.nan) for k in expected}
    for key, ref in expected.items():
        err = np.max(np.abs(result[key][1:-1] - ref[1:-1]))
        print(key, "max absolute error (m/s)", err)
        np.testing.assert_array_less(err, 1.e-6)
    div, curl = compatible_errors(result["divFree_u10"], result["divFree_v10"],
                                  result["curlFree_u10"], result["curlFree_v10"],
                                  np.deg2rad(lat), 2*np.pi/len(lon), 6370000, True)
    for a in (div, curl):
        np.testing.assert_array_less(np.nanmax(np.abs(a)), 1.e-15)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["generate", "verify"])
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    (generate if args.action == "generate" else verify)(args.path)
